"""Edit the settings below, then run: python fit_msd.py

This script fits an existing MSD CSV. No topology, trajectory or MDAnalysis is needed.
"""
from pathlib import Path
import csv
import hashlib
import json
import platform
import sys

import numpy as np
import msd_fitting as fitting
import msd_memory as memory

# ---- Edit these settings for your saved MSD curve ----
CURVE = Path("msd-results/msd.csv")
LAG_COLUMN = "lag_ps"           # time in ps
MSD_COLUMN = "msd_angstrom2"    # MSD in angstrom squared
AXES = "xyz"                   # must match the directions used for the MSD
FIT_METHOD = "auto"            # "auto" or "manual"
FIT_RANGE_PS = (20, 100)        # used only for manual fitting
MIN_START_PS = None
SLOPE_TOLERANCE = 0.1
MEMORY_LIMIT_GIB = None
OUTPUT_FILE = Path("msd-fit.json")


def _stop(message):
    print(f"error: {message}", file=sys.stderr)
    raise SystemExit(2)


def main():
    curve, output = Path(CURVE), Path(OUTPUT_FILE)
    if output.exists():
        _stop("Choose a new OUTPUT_FILE; existing results are preserved")
    if FIT_METHOD not in ("manual", "auto"):
        _stop("FIT_METHOD must be 'manual' or 'auto'")
    if AXES not in ("x", "y", "z", "xy", "xz", "yz", "xyz"):
        _stop("AXES must match the directions used to calculate the MSD")
    if not np.isfinite(SLOPE_TOLERANCE) or not 0 < SLOPE_TOLERANCE < 1:
        _stop("SLOPE_TOLERANCE must be finite and between zero and one")
    if FIT_METHOD == "manual":
        if (len(FIT_RANGE_PS) != 2 or not all(np.isfinite(v) for v in FIT_RANGE_PS)
                or not 0 < FIT_RANGE_PS[0] < FIT_RANGE_PS[1]):
            _stop("FIT_RANGE_PS must contain two positive increasing times")
    if MIN_START_PS is not None and (not np.isfinite(MIN_START_PS) or MIN_START_PS < 0):
        _stop("MIN_START_PS must be finite and nonnegative, or None")
    try:
        with curve.open(newline="") as stream:
            reader = csv.DictReader(stream)
            if not reader.fieldnames or any(k not in reader.fieldnames for k in (LAG_COLUMN,MSD_COLUMN)):
                _stop(f"CSV needs columns {LAG_COLUMN!r} and {MSD_COLUMN!r}")
            count = sum(1 for _ in reader)
        if count < 2:
            _stop("MSD CSV needs at least two data rows")
    except (OSError, ValueError, csv.Error) as error:
        _stop(f"Cannot read MSD curve: {error}")
    try:
        memory_check = memory.memory_preflight(memory.fitting_memory_estimate(count), MEMORY_LIMIT_GIB)
    except ValueError as error:
        _stop(str(error))
    print(memory.memory_message(memory_check), file=sys.stderr)
    if memory_check["fits_budget"] is False:
        _stop("Estimated RAM exceeds the memory budget; request more RAM")
    lags, msd = np.empty(count), np.empty(count)
    try:
        with curve.open(newline="") as stream:
            loaded = 0
            for loaded,row in enumerate(csv.DictReader(stream),start=1):
                if loaded > count:
                    raise ValueError("CSV changed between counting and loading; retry")
                lags[loaded-1],msd[loaded-1] = float(row[LAG_COLUMN]),float(row[MSD_COLUMN])
            if loaded != count:
                raise ValueError("CSV changed between counting and loading; retry")
    except (OSError,ValueError,TypeError,KeyError,csv.Error) as error:
        _stop(f"Cannot read MSD curve: {error}")
    if not np.all(np.isfinite(lags)):
        _stop("CSV lag values must all be finite")
    if not np.all(np.isfinite(msd)):
        _stop("CSV MSD values must all be finite")
    if np.any(lags < 0):
        _stop("CSV lag values must be nonnegative")
    if np.any(np.diff(lags) <= 0):
        _stop("CSV lag values must be strictly increasing")
    if FIT_METHOD == "auto":
        fit = fitting.automatic_diffusion_fit(lags,msd,AXES,SLOPE_TOLERANCE,min_start_ps=MIN_START_PS)
    else:
        fit = fitting.checked_diffusion_fit(lags,msd,AXES,FIT_RANGE_PS,SLOPE_TOLERANCE)
    sources = {}
    for path in (__file__,fitting.__file__,memory.__file__):
        path=Path(path).resolve()
        sources[path.name]={"path":str(path),"sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
    report={"fit":fit,"axes":AXES,"lag_units":"ps","msd_units":"angstrom2",
            "provenance":{"input":{"path":str(curve.resolve()),"bytes":curve.stat().st_size},
                          "sources":sources,"python":platform.python_version(),"numpy":np.__version__,
                          "lag_column":LAG_COLUMN,"msd_column":MSD_COLUMN,
                          "lag_range_ps":[float(lags[0]),float(lags[-1])],"fit_method":FIT_METHOD,
                          "requested_fit_ps":list(FIT_RANGE_PS) if FIT_METHOD=="manual" else None,
                          "min_start_ps":MIN_START_PS,"slope_tolerance":SLOPE_TOLERANCE,
                          "memory_preflight":memory_check}}
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    if fit["D_cm2_per_s"] is None:
        print(f"{fit['regime_reason']}; D withheld; diagnostics saved to {output}",file=sys.stderr)
        return 1
    print(f"Apparent D={fit['D_cm2_per_s']:.6g} cm²/s over {fit['fit_start_ps']:.6g}–{fit['fit_stop_ps']:.6g} ps")
    if FIT_METHOD=="auto" and fit["start_is_earliest_testable"]:
        print("Selected start is the earliest testable segment, limited by sampling or MIN_START_PS.",file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
