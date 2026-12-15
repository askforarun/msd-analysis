# Python settings and saved results

Run scripts from the repository root. Edit settings in the script itself; no package installation or command-line arguments are needed. The numerical helper modules keep the calculations separate from file reading and plotting.

## Trajectory analysis: analyze_msd.py

| Setting | Meaning |
| --- | --- |
| `TOPOLOGY`, `TRAJECTORY` | Files loaded by `MDAnalysis.Universe`; adapt this ordinary Python loading code for your reader |
| `SELECTION` | MDAnalysis atom selection; verify names and selected count |
| `AXES` | `x`, `y`, `z`, `xy`, `xz`, `yz` or `xyz`; determines d in D=slope/(2d) |
| `ORIGIN_MODE` | `fixed` (default) or `all` |
| `MAX_LAG_PS` | None: `floor(N/2)*dt`; explicit positive whole frame interval, at most `(N-1)*dt` |
| `UNWRAP` | True applies sequential NoJump; False requires already continuous coordinates |
| `MEMORY_LIMIT_GIB` | Optional cap on estimated additional RAM; detected limits still apply |
| `OUTPUT_DIR` | A fresh directory; existing results are preserved |

Coordinates are converted by MDAnalysis to Å and times to ps. Every frame is used at its saved spacing; uneven timestamps are rejected. No smoothing, interpolation or frame thinning is performed. The selection follows individual sites, not molecular centers of mass. NoJump requires valid boxes and sufficiently frequent coordinates; the tutorial examples have fixed-volume cells.

For N frames and maximum frame lag L, fixed mode averages the first N-L starts at every k=0..L. All mode uses N-k starts. Their observations coincide at k=L. Requests beyond half warn without switching modes. At the full span fixed mode has only one start at every lag; all mode has one only at the final lag. Neither the half recommendation nor the slope screen establishes adequate sampling.

## Saved-curve fitting: fit_msd.py

Edit `CURVE`, `LAG_COLUMN`, `MSD_COLUMN`, `AXES`, `FIT_METHOD` (auto/manual), `FIT_RANGE_PS` (manual interval), `MIN_START_PS` (optional automatic lower bound), `SLOPE_TOLERANCE` (default 0.1), `MEMORY_LIMIT_GIB`, and `OUTPUT_FILE`. Input units must be ps and Å²; this reader does not convert arbitrary CSV units. Choose a single MSD column corresponding to the intended origin rule. The script depends on NumPy and the standard library, and performs all fitting independently of trajectory analysis.

## Screening and automatic selection

A requested interval must contain at least nine positive lag/MSD points. The global log–log slope and three overlapping half-window slopes must satisfy `abs(alpha-1) <= tolerance`. A finite positive linear slope is also required. Ordinary linear regression includes a free intercept; D in Å²/ps is slope/(2d), multiplied by 1e-4 for cm²/s. R² and RMSE are descriptive diagnostics, not acceptance criteria or diffusion error bars.

`halved_lag_segment_runs_v1` constructs boundaries down from the maximum lag, choosing the saved lag closest to half the previous boundary (earlier on a tie). It stops before a nonpositive boundary or a segment with fewer than five inclusive points. Optional `MIN_START_PS` discards segments starting below it. Candidates are all runs of at least three consecutive segments. Every segment slope and the full-run screen must pass. Most segments wins; later start breaks ties. No passing run means D is withheld.

Changing the maximum lag can change segment boundaries, the selected interval and D; in fixed mode it also changes short-lag observations. `start_is_earliest_testable=true` means the selected start is the earliest eligible segment, limited by sampling or the optional lower bound rather than found from the curve. False means an earlier eligible segment existed for an accepted fit; it is also false if no fit was selected. The scripts print a note for an accepted earliest start. Passing-window ranges and feasible endpoint perturbations describe sensitivity, not confidence intervals. A sizable MSD intercept can cause failure of the log–log screen despite a steady linear slope.

Manual endpoint rounding accepts a saved final lag within `min(dt/10, max(1e-8, dt*1e-3, abs(last_lag)*2e-6))`; genuinely out-of-range bounds are withheld with the bounds reason. No extrapolation is performed.

## Outputs

- `msd.csv`: `lag_ps`, `origins_per_atom`, `msd_angstrom2` at every retained lag.
- `summary.json`: settings, frame/atom counts, lag limits, and provenance; no fitting is performed in this step.
- `fit_msd.py` saves a separate JSON report with `fit` and saved-curve provenance. A withheld fit has `D_cm2_per_s=null` and a reason.

Fits retain the actual interval, ordinary regression diagnostics, global/local exponents, tolerance, decision and sensitivity checks. Automatic fits also retain every segment, candidates, selection rule and earliest-start flag. Provenance records input paths and sizes without hashing large inputs; source and output hashes, software versions, frame/time range, sampling and settings remain available. Input path and size do not uniquely identify contents. Retain your edited scripts alongside outputs.

Status 0 means completion, 1 means a saved fit was withheld, and 2 means an expected input/resource error. An unexpected error can also exit nonzero; always check that a fresh report exists and read its decision. Input and trajectory validation occurs before an output directory is created.

## Memory safeguard

The scripts estimate additional peak RAM before their large arrays. Trajectory estimates include float64 coordinates (24 bytes per selected atom per frame), copies, complex FFT arrays, padded workspace, reader overhead, lag arrays and 25% headroom. Saved CSV fitting counts rows before numeric loading, avoiding retained row dictionaries. The scripts create no disk-backed scratch arrays; output CSV/JSON still needs disk space.

The budget is 80% of remaining detected host/cgroup/RLIMIT_AS availability, optionally tightened by `MEMORY_LIMIT_GIB`. Cgroup availability discounts reclaimable inactive file cache: `limit - max(0, used - inactive_file)`, using v2 `inactive_file` or v1 `total_inactive_file`. Missing or invalid counters fall back to `limit-used`; ancestor limits are respected. Estimates are not guaranteed bounds, and memory availability can change. If no limit is detected, an explicit cap is needed to enforce a budget.

## Relation to other tools

MDAnalysis EinsteinMSD 2.11.0 uses all available origins and has no dedicated maximum-lag parameter. Cropping its curve leaves N-k origins within the retained range. This code offers fixed or all origins and an explicit maximum. PyLAT already uses fixed origins and automatic slope screening; these ideas are not new. Different displacement observations can produce different finite-record results without showing one convention is more accurate. The paper provides sources and the equality proof.
