"""Edit the settings below, then run: python analyze_msd.py

Run from the repository folder. Coordinates and MSD use angstrom; time uses ps.
"""
from pathlib import Path
from datetime import datetime, timezone
import csv
import json
import math
import platform
import sys

import MDAnalysis as mda
from MDAnalysis.transformations.nojump import NoJump
import numpy as np

import msd_blocks as calculation
import msd_memory as memory

# ---- Edit these settings for your simulation ----
TOPOLOGY = "examples/ethanol_water_1ns/topology.gro"
TRAJECTORY = "examples/ethanol_water_1ns/trajectory.xtc"
SELECTION = "name C2"
AXES = "xyz"
ORIGIN_MODE = "fixed"           # "fixed" or "all"
MAX_LAG_PS = None              # None: half the frames; otherwise a lag in ps
UNWRAP = True                 # False only if coordinates are already continuous
MEMORY_LIMIT_GIB = None        # optional additional-RAM cap
OUTPUT_DIR = Path("msd-results")


def _stop(message):
    print(f"error: {message}", file=sys.stderr)
    raise SystemExit(2)


def main():
    output = Path(OUTPUT_DIR)
    if output.exists():
        _stop("Choose a new OUTPUT_DIR; existing results are preserved")
    if AXES not in ("x", "y", "z", "xy", "xz", "yz", "xyz"):
        _stop("AXES must contain the analyzed Cartesian directions, for example 'xyz'")
    if ORIGIN_MODE not in ("fixed", "all"):
        _stop("ORIGIN_MODE must be 'fixed' or 'all'")
    for name, path in (("topology", TOPOLOGY), ("trajectory", TRAJECTORY)):
        if not Path(path).is_file():
            _stop(f"Missing {name} file: {path}")

    # Standard MDAnalysis loading and selection: change these to suit your files.
    u = mda.Universe(str(TOPOLOGY), str(TRAJECTORY))
    try:
        atoms = u.select_atoms(SELECTION)
    except (ValueError, mda.exceptions.SelectionError) as error:
        _stop(f"Invalid atom selection: {error}")
    if not len(atoms):
        _stop(f"Empty atom selection: {SELECTION}")
    n, dt = len(u.trajectory), float(u.trajectory.dt)
    try:
        _, last_lag, _, _ = calculation.analysis_plan(n, dt, max_lag_ps=MAX_LAG_PS)
        memory_check = memory.memory_preflight(memory.trajectory_memory_estimate(
            n, len(atoms), last_lag, reader_atoms=len(u.atoms)), MEMORY_LIMIT_GIB)
    except ValueError as error:
        _stop(str(error))
    print(memory.memory_message(memory_check), file=sys.stderr)
    if memory_check["fits_budget"] is False:
        _stop("Estimated RAM exceeds the memory budget; select fewer atoms or request more RAM")
    if last_lag > n // 2:
        print(f"warning: maximum lag exceeds half; {ORIGIN_MODE} mode retained; "
              f"{n-last_lag} origins per atom at the maximum lag", file=sys.stderr)

    started = datetime.now(timezone.utc).isoformat()
    first_time = float(u.trajectory[0].time)
    coordinates = np.empty((n, len(atoms), 3), dtype=np.float64)
    no_jump = NoJump() if UNWRAP else None
    try:
        for index, ts in enumerate(u.trajectory):
            expected_time = first_time + index * dt
            tolerance = min(dt / 10, max(dt * 2e-6, abs(expected_time) * 2 * np.finfo(np.float32).eps))
            if not math.isclose(ts.time, expected_time, rel_tol=0, abs_tol=tolerance):
                raise ValueError("FFT analysis requires uniformly spaced frames")
            if no_jump is not None:
                no_jump(ts)
            coordinates[index] = atoms.positions
            last_time = float(ts.time)
    except mda.exceptions.NoDataError as error:
        if "box" not in str(error).lower() and "dimensions" not in str(error).lower():
            raise
        _stop(str(error))
    except ValueError as error:
        if str(error) != "FFT analysis requires uniformly spaced frames":
            raise
        _stop(str(error))
    lags = np.arange(last_lag + 1) * dt
    origins = calculation.origin_counts(n, last_lag, ORIGIN_MODE)
    msd = calculation.origin_msd(coordinates, last_lag, AXES, ORIGIN_MODE)
    del coordinates

    settings = {"topology": str(TOPOLOGY), "trajectory": str(TRAJECTORY), "selection": SELECTION,
                "axes": AXES, "origin_mode": ORIGIN_MODE, "max_lag_ps": MAX_LAG_PS,
                "unwrap": UNWRAP,
                "memory_limit_gib": MEMORY_LIMIT_GIB}
    report = {"settings": settings, "frames": n, "selected_atoms": len(atoms), "dt_ps": dt,
              "lag_range_ps": [0., float(lags[-1])], "max_lag_frames": last_lag,
              "maximum_available_lag_ps": (n-1)*dt, "recommended_max_lag_ps": n//2*dt,
              "beyond_half_record": last_lag > n//2,
              "provenance": {"inputs": {name: {"path": str(Path(path).resolve()), "bytes": Path(path).stat().st_size}
                                           for name,path in (("topology",TOPOLOGY),("trajectory",TRAJECTORY))},
                             "raw_data_range": {"first_frame": 0, "last_frame": n-1,
                                                "first_time_ps": first_time, "last_time_ps": last_time,
                                                "frame_interval_ps": dt, "frame_stride": 1, "resampled": False},
                             "sources": {Path(path).name: calculation.file_identity(path)
                                         for path in (__file__,calculation.__file__,memory.__file__)},
                             "python": platform.python_version(), "numpy": np.__version__,
                             "mdanalysis": mda.__version__, "memory_preflight": memory_check,
                             "started_utc": started, "finished_utc": datetime.now(timezone.utc).isoformat()}}
    # Write only after the trajectory was read and the MSD was calculated successfully.
    output.mkdir(parents=True)
    with (output / "msd.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("lag_ps", "origins_per_atom", "msd_angstrom2"))
        writer.writerows(zip(lags, origins, msd))
    report["provenance"]["outputs"] = {p.name: calculation.file_identity(p) for p in
        (output/"msd.csv",) if p.exists()}
    (output/"summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(f"Selected {len(atoms)} atoms from {n} saved frames")
    print(f"Saved {len(lags)} MSD values to {output}; {ORIGIN_MODE} origins, maximum lag {lags[-1]:.6g} ps")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
