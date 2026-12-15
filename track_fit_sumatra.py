"""Optional Sumatra tracking: edit fit_msd.py, then python track_fit_sumatra.py.

Run from the repository root. The ordinary fitting script remains independent.
"""
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
import hashlib
import io
import json
import os
import platform
import shutil
import sys
import time
import traceback
import uuid

import fit_msd

TRACKING_DIR = Path("sumatra-tracking")
REASON = "Fit the saved MSD with explicit settings and retain its decision"
ROOT = Path(__file__).resolve().parent


def _stop(message):
    print(f"error: {message}", file=sys.stderr)
    raise SystemExit(2)


def main():
    # Imported only by this optional example, never by the analysis/fitting scripts.
    try:
        from sumatra.projects import Project, load_project
        from sumatra.versioncontrol import get_working_copy
        from sumatra.programs import PythonExecutable
        from sumatra.launch import SerialLaunchMode
        from sumatra.datastore import FileSystemDataStore
        from sumatra.recordstore import ShelveRecordStore
        from sumatra.parameters import JSONParameterSet
    except ImportError:
        _stop("Install requirements-provenance.txt to run this optional example")
    if Path.cwd().resolve() != ROOT:
        _stop("Run this example from the repository root")
    curve, output = Path(fit_msd.CURVE).resolve(), Path(fit_msd.OUTPUT_FILE).resolve()
    if not curve.is_file():
        _stop("Run analyze_msd.py first, or set CURVE in fit_msd.py to an existing CSV")
    # Sumatra records only this small input CSV, not the large raw trajectory.
    inputs = FileSystemDataStore(str(curve.parent))
    input_keys = inputs.generate_keys(curve.name)
    tracking = TRACKING_DIR.resolve()
    tracking.mkdir(parents=True, exist_ok=True)
    if (tracking / ".smt/project").exists():
        project = load_project(str(tracking))
    else:
        repository = get_working_copy(str(ROOT)).repository
        os.chdir(tracking)
        try:
            project = Project("MSD Origins fitting",
                default_executable=PythonExecutable(sys.executable, version=platform.python_version()),
                default_repository=repository, default_main_file=str(ROOT / "fit_msd.py"),
                default_launch_mode=SerialLaunchMode(working_directory=str(ROOT)),
                data_store=FileSystemDataStore(str(tracking / "runs")), input_datastore=inputs,
                record_store=ShelveRecordStore(str(tracking / "records")), on_changed="store-diff")
        finally:
            os.chdir(ROOT)
    # Keep modified and untracked tutorial sources as small, inspectable snapshots.
    sources = [Path(fit_msd.__file__), Path(fit_msd.fitting.__file__),
               Path(fit_msd.memory.__file__), Path(__file__)]
    settings = {key: value for key, value in vars(fit_msd).items() if key.isupper()}
    settings["source_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    parameters = JSONParameterSet(json.dumps(settings, default=str))
    record = project.new_record(parameters=parameters, input_data=input_keys,
                                main_file=str(ROOT / "fit_msd.py"), reason=REASON,
                                label="fit-" + uuid.uuid4().hex[:12])
    run_dir = tracking / "runs" / record.label
    record.datastore.root = str(run_dir)
    record.input_datastore = inputs
    for source in sources:
        shutil.copy2(source, run_dir / source.name)
    (run_dir / "settings.json").write_text(json.dumps(settings, default=str, indent=2) + "\n")
    record.tags = {"fitting", "running"}
    project.save_record(record)
    console = io.StringIO()
    started, status, failure = time.perf_counter(), 1, None
    already_existed = output.exists()
    try:
        with redirect_stdout(console), redirect_stderr(console):
            status = fit_msd.main()
        return status
    except BaseException as error:
        status = error.code if isinstance(error, SystemExit) and isinstance(error.code, int) else 1
        failure = f"{type(error).__name__}: {error}"
        if not isinstance(error, SystemExit):
            console.write(traceback.format_exc())
        raise
    finally:
        record.duration = time.perf_counter() - started
        outcome = {"exit_status": status, "failure": failure}
        decision = "failed"
        if not already_existed and output.is_file():
            shutil.copy2(output, run_dir / "fit.json")
            result = json.loads(output.read_text())["fit"]
            outcome.update({key: result.get(key) for key in
                            ("D_cm2_per_s", "fit_start_ps", "fit_stop_ps", "regime_reason")})
            if failure is None:
                if status == 0 and result["D_cm2_per_s"] is not None:
                    decision = "reported_D"
                elif status == 1 and result["D_cm2_per_s"] is None:
                    decision = "withheld_D"
        record.outcome = json.dumps({"decision": decision, **outcome})
        record.tags = {"fitting", decision}
        record.stdout_stderr = console.getvalue()
        (run_dir / "console.txt").write_text(record.stdout_stderr)
        record.output_data = record.datastore.generate_keys(
            *[p.name for p in sorted(run_dir.iterdir()) if p.is_file()])
        project.save_record(record)
        (run_dir / "record.json").write_text(project.record_store.export_records([record]) + "\n")
        (tracking / "records.json").write_text(project.record_store.export(project.name) + "\n")
        project.save()
        project.record_store.shelf.close()
        print(console.getvalue(), end="")
        print(f"Sumatra record: {record.label}; {decision}; saved in {run_dir}")


if __name__ == "__main__":
    raise SystemExit(main())
