# Optional execution tracking with Sumatra

The main analysis and fitting scripts save their own scientific records. Sumatra adds an established execution history for the standalone fitting step; it is optional and does not change the calculations.

## Run the example

Use a Git checkout where `fit_msd.py` is tracked. From the repository root:

1. Run `python analyze_msd.py` to obtain the MSD, or keep an existing CSV.
2. Edit `fit_msd.py`: set `CURVE`, matching units/axes, fitting settings and a fresh `OUTPUT_FILE`.
3. Install the additional dependency with `python -m pip install -r requirements-provenance.txt`.
4. Run `python track_fit_sumatra.py` instead of running the fitter directly.

The example uses Sumatra 0.8.1 and was checked with Python 3.12.16. It uses a local record store without the web interface. Edit `TRACKING_DIR` and `REASON` in the tracking script when needed.

## Inspect the records

`sumatra-tracking/records.json` exports the execution history. Each directory under `sumatra-tracking/runs/` contains the individual `record.json`, fitting settings, console output, source snapshots and a copy of a newly produced fit report. Keep the original input CSV too: Sumatra records its location and checksum, not a separate copy.

The record includes the Python executable/version, Git revision, tracked working-copy differences, parameters, duration, dependency/platform information and input/output checksums. Small snapshots preserve the fitter, its numerical/memory helpers and the tracking script, including an untracked tracking script. The example does not commit, switch revisions or upload data. Large topology and trajectory files are not read or hashed by this fitting-only tracker.

The scientific fit report records the actual lag interval, tolerance, candidate/segment diagnostics, coefficient or withholding reason. Preserve it with the MSD and trajectory summary: execution tracking alone does not describe the origin convention or validate diffusion.

- `reported_D`: a fresh report contains a coefficient; exit 0.
- `withheld_D`: a fresh report contains null D and its reason; exit 1.
- `failed`: invalid input or execution failure. Expected fitter input/resource errors preserve exit 2; unexpected exceptions propagate. Existing output files are preserved and are not attached as newly produced results.

To repeat the calculation, use the recorded source and settings with the identified input curve in the documented Python environment. Recording a run does not guarantee adequate sampling, physical validity or matching dependencies on another machine.

This applies established provenance practice: A. P. Davison, *Computing in Science & Engineering* **14**(4), 48–56 (2012), [doi:10.1109/MCSE.2012.41](https://doi.org/10.1109/MCSE.2012.41). See the [official Python integration guide](https://sumatra.readthedocs.io/en/latest/using_the_api.html).
