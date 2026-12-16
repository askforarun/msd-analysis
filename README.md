# MSD Origins

Companion Python code for **MSD Origins: Practical Recommendations for MSD Averaging and Diffusion Fitting**.

The tutorial explains which starting frames enter a mean-squared displacement (MSD), how the maximum lag affects averaging, and how a documented slope screen selects an apparent diffusion coefficient. Read [the paper](preprint/main.pdf) for the explanation and [settings and outputs](docs/REFERENCE.md) for every option.

## Run the Python code

From the repository folder:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-tutorial.txt
python tools/check_environment.py
```

Edit the settings at the top of [analyze_msd.py](analyze_msd.py), then run:

```bash
python analyze_msd.py
```

The default settings use the included ethanol trajectory. Loading and selection are ordinary MDAnalysis Python code:

```python
u = mda.Universe(str(TOPOLOGY), str(TRAJECTORY))
atoms = u.select_atoms(SELECTION)
```

Change `TOPOLOGY`, `TRAJECTORY` and `SELECTION` for your system. For water, an oxygen-site selection might be `name O`; check the actual names and selected atom count. The code follows selected sites, not molecular centers of mass. Use continuous coordinates: `UNWRAP=True` applies NoJump and needs valid box dimensions; use `False` only for already continuous coordinates. Fluctuating cells require additional care, as discussed in the paper.

Set `ORIGIN_MODE` to `"fixed"` or `"all"`. `MAX_LAG_PS=None` recommends half the frames; an explicit lag can extend to the recorded span. Every saved frame is used, without resampling. Times must be equally spaced. The memory estimate checks additional RAM before allocating coordinates and FFT workspace; it is a safeguard, not a guaranteed bound. Optional `MEMORY_LIMIT_GIB` can tighten the budget. The scripts keep arrays in RAM and do not create scratch arrays on disk.

## Fit diffusion

After saving the MSD, edit `fit_msd.py`:

```python
FIT_METHOD = "auto"             # find both ends of a qualifying interval
SLOPE_TOLERANCE = 0.1
MIN_START_PS = None              # optional automatic lower bound
```

Or use `FIT_METHOD="manual"` and `FIT_RANGE_PS=(20, 100)`. Automatic selection checks consecutive halved-lag segments, then the full interval; it selects the longest qualifying run, breaking ties with the later start. R² does not select or accept a fit. Changing the maximum lag can change the automatic interval and coefficient.

The global and three local log–log slopes must lie within `1 ± SLOPE_TOLERANCE`, with at least nine positive points and a positive linear slope. A failed screen saves diagnostics and withholds D; passing is not proof of diffusion. D is an apparent coefficient over the reported interval, fitted with a free intercept.

Run the existing standalone fitter:

```bash
python fit_msd.py
```

This script needs NumPy, not MDAnalysis. Its input columns default to `lag_ps` and `msd_angstrom2`; `AXES` must match the original calculation. The trajectory script only calculates MSD; it does not import or run the fitter. Both scripts preserve existing results: choose a fresh output path.

## What the tutorial shows

Fixed mode uses `N-L` starts at every reported lag; all-origin mode uses `N-k` at lag `k`. At the chosen maximum, `k=L`, both average exactly the same observations. This equality holds for any valid maximum, including half the record. Equal counts do not mean equal uncertainty: overlapping displacements remain correlated.

## Results and provenance

`analyze_msd.py` writes `msd.csv` and `summary.json`. `fit_msd.py` writes its own fit JSON, including the selected interval, tolerance and decision. Raw units, origin counts, frame/time and lag ranges, requested and actual fit intervals, tolerance, selection and coordinate settings are retained. Inputs are recorded by path and size without an extra full-file hash; small source files and outputs are hashed. Keep the scripts with your results because their edited settings define the run. Another Python script or agent can plot these CSV/JSON files.

Both scripts return status 0 on success and 2 for expected input/resource errors; the standalone fitter returns 1 when D is withheld. A status alone is insufficient: inspect a fresh report and its reason. Unexpected errors retain their traceback.

## Reproduce the examples

```bash
python preprint/run_tutorial.py
python tools/check_tutorial_results.py
python preprint/check_automatic_windows.py
```

To redraw the water figure from its saved curve, run `python preprint/plot_water_case.py`; it writes a fresh `water-case-figure/`.

The three commands above use the included saved MSD curves, producing fresh `reader-results/` and `automatic-reader.json`. Edit their output settings if those paths exist. Water's raw trajectory is not publicly archived; its saved curves are included. The ethanol trajectory and preparation inputs are included. One trajectory per system does not provide replicate-based uncertainty.

See [settings and outputs](docs/REFERENCE.md). Original code is MIT licensed; third-party materials retain their terms. This is companion Python code, without a package installation, command-line option parser or separate agent interface.

## Tests

```bash
python -m pip install -r requirements-test.txt
python -m pytest test_msd_blocks.py test_full_record.py test_origin_sets.py test_half_lag.py test_msd_memory.py test_python_workflow.py
```

## Optional execution tracking

[Sumatra tracking](docs/PROVENANCE.md) records a saved-curve fitting run with its Git revision, tracked changes, settings, input/output checksums, console output and source snapshots. The ordinary scripts remain independent of Sumatra. After creating an MSD CSV and editing `fit_msd.py`, install the optional dependency and run:

```bash
python -m pip install -r requirements-provenance.txt
python track_fit_sumatra.py
```

Read `sumatra-tracking/records.json` alongside the fit JSON. A `withheld_D` record preserves the scientific rejection; an input or execution error is labeled `failed`. The optional integration tests are `python -m pytest test_sumatra_tracking.py`.
