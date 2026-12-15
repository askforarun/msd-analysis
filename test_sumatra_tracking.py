"""Optional Sumatra integration checks; install requirements-provenance.txt."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import pytest

pytest.importorskip("sumatra")
import fit_msd
import track_fit_sumatra as tracking

ROOT = Path(__file__).resolve().parent


@pytest.fixture
def setup_run(tmp_path, monkeypatch):
    monkeypatch.chdir(ROOT)
    curve = tmp_path / "msd.csv"
    t = np.arange(1025, dtype=float)
    with curve.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["lag_ps", "msd_angstrom2"])
        writer.writerows(zip(t, 6*t))
    for name, value in {"CURVE": curve, "OUTPUT_FILE": tmp_path/"result.json", "FIT_METHOD": "auto",
                        "MIN_START_PS": None, "SLOPE_TOLERANCE": .1, "MEMORY_LIMIT_GIB": None}.items():
        monkeypatch.setattr(fit_msd, name, value)
    monkeypatch.setattr(tracking, "TRACKING_DIR", tmp_path/"tracking")
    return curve


def last_record():
    return json.loads((tracking.TRACKING_DIR/"records.json").read_text())[-1]


@pytest.mark.parametrize("power,status,decision", [(1.,0,"reported_D"),(.5,1,"withheld_D")])
def test_tracks_real_fit_decisions_and_sources(setup_run,power,status,decision):
    t=np.arange(1025,dtype=float)
    with setup_run.open("w",newline="") as stream:
        writer=csv.writer(stream);writer.writerow(["lag_ps","msd_angstrom2"]);writer.writerows(zip(t,6*t**power))
    before=setup_run.read_bytes()
    head=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
    assert tracking.main()==status
    record=last_record();outcome=json.loads(record["outcome"])
    assert outcome["decision"]==decision
    assert outcome["exit_status"]==status
    assert decision in record["tags"]
    assert record["version"]==head
    assert subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()==head
    run=tracking.TRACKING_DIR/"runs"/record["label"]
    assert (run/"fit.json").read_bytes()==fit_msd.OUTPUT_FILE.read_bytes()
    assert setup_run.read_bytes()==before
    parameters=json.loads(record["parameters"]["content"])
    for name,digest in parameters["source_sha256"].items():
        assert hashlib.sha256((run/name).read_bytes()).hexdigest()==digest
    fit=json.loads((run/"fit.json").read_text())["fit"]
    assert fit["D_cm2_per_s"]==(pytest.approx(1e-4) if status==0 else None)
    assert record["input_data"] and record["output_data"]


def test_input_error_is_not_scientific_withholding(setup_run):
    setup_run.write_text("lag_ps,msd_angstrom2\n0,0\n1,nan\n")
    with pytest.raises(SystemExit) as error:tracking.main()
    assert error.value.code==2
    record=last_record();outcome=json.loads(record["outcome"])
    assert outcome["decision"]=="failed"
    assert outcome["exit_status"]==2
    assert not fit_msd.OUTPUT_FILE.exists()
    assert "Traceback" not in record["stdout_stderr"]


def test_existing_output_is_preserved_and_not_attached(setup_run):
    old='{"fit":{"D_cm2_per_s":null}}'
    fit_msd.OUTPUT_FILE.write_text(old)
    with pytest.raises(SystemExit) as error:tracking.main()
    assert error.value.code==2
    record=last_record()
    assert json.loads(record["outcome"])["decision"]=="failed"
    assert fit_msd.OUTPUT_FILE.read_text()==old
    assert not (tracking.TRACKING_DIR/"runs"/record["label"]/"fit.json").exists()


def test_unexpected_error_is_recorded_and_propagated(setup_run,monkeypatch):
    def fail():raise RuntimeError("unexpected fitting failure")
    monkeypatch.setattr(fit_msd,"main",fail)
    with pytest.raises(RuntimeError,match="unexpected fitting failure"):tracking.main()
    record=last_record()
    assert json.loads(record["outcome"])["decision"]=="failed"
    assert "unexpected fitting failure" in record["stdout_stderr"]


def test_missing_input_does_not_create_tracking_store(setup_run):
    setup_run.unlink()
    with pytest.raises(SystemExit) as error:tracking.main()
    assert error.value.code==2
    assert not tracking.TRACKING_DIR.exists()
