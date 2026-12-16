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

### Time-origin conventions by implementation

Counts below are per selected particle for an analyzed record of N frames. k is the current frame lag; L is the chosen maximum.

| Implementation | Starts averaged at each lag | Lag/origin controls |
| --- | --- | --- |
| MSD Origins, fixed | First N-L starts, reused at every k | MAX_LAG_PS sets L; half-record default |
| MSD Origins, all | All N-k valid starts | Same explicit maximum; counts still vary |
| MDAnalysis EinsteinMSD 2.11.0 | All N-k valid starts | No dedicated maximum-lag argument; output cropping does not change counts |
| GROMACS gmx msd 2026.4 | Valid starts spaced by -trestart; count decreases with lag | -maxtau caps lag; -trestart sets origin spacing (default 10 ps), not a fixed count |
| PyLAT inspected master source | Same num_init consecutive starts after skip, at every lag | num_init defaults to floor((N-skip)/2); lag extent follows these choices |
| pymatgen DiffusionAnalyzer inspected main source | constant: first avg_nsteps starts; max: all N-k starts at each evaluated lag | Constant mode extent depends on avg_nsteps; max mode uses a min_obs-dependent lag grid |
| MDTransport inspected FFT source | All N-k valid starts at positive lag k | Inspected MSD path evaluates k=1..N-1; fitting ranges are separate |

A maximum-lag cap alone does not create fixed-origin averaging. GROMACS uses every-frame origins only when the restart spacing matches the analyzed frame spacing. These conventions do not rank accuracy, and coordinate, particle-selection and fitting choices must also match for numerical comparisons.

Sources: [MDAnalysis 2.11.0](https://docs.mdanalysis.org/2.11.0/documentation_pages/analysis/msd.html), [GROMACS 2026.4](https://manual.gromacs.org/documentation/2026.4/onlinehelp/gmx-msd.html), [PyLAT MSD.py](https://github.com/MaginnGroup/PyLAT/blob/master/src/MSD.py), and [pymatgen DiffusionAnalyzer](https://github.com/materialyzeai/pymatgen-analysis-diffusion/blob/main/src/pymatgen/analysis/diffusion/analyzer.py).

MDTransport's `process_msd_fft_array()` returns displacement sums and `n_steps - deltas` counts; the calling routines divide by the accumulated counts. This is all-available-origin averaging for the analyzed record. The inspected source is pinned to [7979b767, util_msd.py](https://github.com/ShahResearchGroup/MDTransport/blob/7979b767b608442892865d2747d5b3e4d98ead94/mdtransport/util_msd.py). Its [fitting source](https://github.com/ShahResearchGroup/MDTransport/blob/7979b767b608442892865d2747d5b3e4d98ead94/mdtransport/util_diffusion.py) warns when the mean slope deviation reaches 0.075 and continues with the selected interval. See Verma, Thorat and Shah, *JCIM* **66**, 9989–10003 (2026), [doi:10.1021/acs.jcim.6c00558](https://doi.org/10.1021/acs.jcim.6c00558). These statements concern the inspected source, not every historical version or every property calculation.

For GROMACS 2026.4, 1001 frames saved every 1 ps and `-maxtau 500` give 99, 91 and 51 origins at lags 20, 100 and 500 ps with the default `-trestart 10`; `-trestart 1` instead gives 981, 901 and 501. Thus a half-span cap does not equalize counts. For restart spacing s frame intervals, the positive-lag count is floor((N-1-k)/s)+1. The implementation computes squared displacements directly and averages the contributions in each lag bin; it does not use FFT. These statements were checked in [the tagged 2026.4 source](https://github.com/gromacs/gromacs/blob/v2026.4/src/gromacs/trajectoryanalysis/modules/msd.cpp), particularly `calcAverageDisplacement`, `analyzeFrame` and `averageMsds`.

### Runnable GROMACS comparison on water

The water comparison uses the local PDB/DCD record (520 O sites, 10,000 frames). The raw water record is not publicly archived. From the repository root, `python examples/tip3p_1ns/gromacs_comparison/prepare_water.py` creates a fresh `gromacs-water/` directory with oxygen-only PDB/TRR files, retaining every saved frame without resampling or unwrapping. Then:

```bash
gmx msd \
  -s gromacs-water/water-oxygen.pdb \
  -f gromacs-water/water-oxygen.trr \
  -sel 'name O' -rmpbc no \
  -trestart 0.1 -maxtau 500 \
  -beginfit 20 -endfit 500 \
  -o gromacs-water/water-gromacs-all.xvg
```

| GROMACS option | Role | MSD Origins counterpart |
| --- | --- | --- |
| `-s`, `-f` | Structure and GROMACS-readable trajectory | `TOPOLOGY`, `TRAJECTORY`: original PDB/DCD |
| `-sel 'name O'` | Same 520 oxygen sites | `SELECTION="name O"`, `AXES="xyz"` |
| `-trestart 0.1` | One origin per saved frame | `ORIGIN_MODE="all"`; fixed mode is a different average |
| `-maxtau 500` | Maximum lag of 500 ps | `MAX_LAG_PS=500` |
| `-beginfit 20 -endfit 500` | Manual linear fit | `FIT_METHOD="manual"`, `FIT_RANGE_PS=(20,500)` in fit_msd.py, plus the slope screen |
| `-rmpbc no` | No whole-molecule reconstruction; default PBC displacement handling remains on | Selected-site NoJump processing on the original fixed-volume record |
| `-o` | XVG output | `OUTPUT_DIR`, which stores CSV/JSON |
| `-b`, `-e`, `-dt` (omitted) | Would restrict or thin input frames | All frames retained in this comparison |

GROMACS MSD values are nm² and must be multiplied by 100 to compare with Å². Its diffusion legend is in units of 10⁻⁵ cm²/s. The successful runtime check used mixed-precision GROMACS 2026.1; source behavior was inspected separately in 2026.4. An installed 2023.2 binary failed on the original 0.1 ps spacing; no frame thinning was introduced to work around that failure. The ordinary scripts and numerical routines are unchanged. Saved raw output and comparison evidence are in `examples/tip3p_1ns/gromacs_comparison/`.

Water results: GROMACS D=4.5311e-5 cm²/s; the MSD Origins all-origin manual fit passes with D=4.531117585e-5 cm²/s. The maximum relative MSD difference is 0.0392%, at the lag cap. A direct check reproduces GROMACS's endpoint after applying its floating-point time-cap filter (4,379 retained starts versus 5,000 nominal). The committed comparison directory documents this specific timestamp effect and contains the actual XVG, JSON and a public saved-output checker.
