# Stop at Half? Choosing lag times and fit windows in MSD analysis

How much of a mean-squared displacement curve can you trust? This MDAnalysis
tutorial shows, with real water trajectories, how noise grows with lag even when
the averaged curve looks smooth, and how to choose and report a fit window.

![Ten random groups of 52 waters fan out with increasing lag while the 520-water average stays smooth; the scatter grows steadily, with no jump at half the record](examples/tip3p_1ns/beyond_half_results/beyond_half.png)

Start with [the reader walkthrough](docs/TUTORIAL.rst): install the pinned Python
3.12 environment, reproduce the saved molecular curves, inspect a manual fit,
then try automatic selection. Saved-curve exercises do not need trajectories.
The [PDF tutorial](preprint/main.pdf) explains the estimators and the worked example.

```bash
git clone https://github.com/askforarun/msd-analysis.git
cd msd-analysis
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-tutorial.txt
python -m pip install --no-deps -e .
python tools/check_environment.py
python preprint/run_tutorial.py --output reader-results
python tools/check_tutorial_results.py reader-results
python examples/tip3p_1ns/beyond_half.py \
  --from-saved examples/tip3p_1ns/beyond_half_results --output reader-results-beyond-half
```

Expected: all eight bulk-water assessments pass. These are repeated
windows/estimators on one trajectory, not eight independent simulations. Begin with the supplied 20–100 ps fit; the
automatic selector uses different minimum-span requirements.

Version **0.1.0rc1** is a tutorial release candidate. Original code is MIT licensed.
Source and saved curves are hosted in this repository; full trajectories remain
in a separately prepared local bundle. A public data archive/DOI and dataset
redistribution terms are pending; see [release preparation](release/RELEASE_NOTES.txt).
Third-party force-field material retains its own terms.

## Comparison with PyLAT and MDAnalysis

| Feature | PyLAT | MDAnalysis EinsteinMSD 2.11.0 | This workflow |
|---|---|---|---|
| Time origins | Fixed set across reported lags | All available origins at each lag | Fixed set within each block |
| Evaluation | Direct displacement loops | Direct or FFT | FFT |
| Particles | Molecular centers of mass | Selected atoms | Selected atoms |
| Maximum lag | Coupled to origin-count setting | No dedicated maximum-lag argument | Explicit option, capped at half the block |
| Fit selection | Backward log–log secant scan; fit extends to final lag | Interval selected outside EinsteinMSD | Supplied interval or constrained candidate search; global/local slope screen |
| Reporting | Diffusivity returned by fitting routine | MSD results; fitting illustrated separately | Fit diagnostics, candidate decisions, sensitivity and input/source provenance |

Sources: inspected [PyLAT MSD](https://github.com/MaginnGroup/PyLAT/blob/master/src/MSD.py)
and [diffusivity routines](https://github.com/MaginnGroup/PyLAT/blob/master/src/calcDiffusivity.py),
and [EinsteinMSD 2.11.0 documentation](https://docs.mdanalysis.org/2.11.0/documentation_pages/analysis/msd.html).
This compares those routines, not the entire packages. Fixed-origin sampling,
FFT MSD and slope-based screening have established precedents. Our contribution
is their integration into an inspectable teaching workflow; we do not claim
superior accuracy, reduced noise or a benchmarked speed advantage.

## Command-line analysis


A standalone command-line tool using MDAnalysis for trajectory reading and unwrapping, with an FFT-based fixed-origin MSD estimator.
Each complete block is analyzed with all its frames. The output includes lags through half the
block by default and reports the exact number of time origins per atom at each lag. A partial
final block is omitted and recorded in the summary.

```bash
python -m pip install .
msd-blocks topology.pdb trajectory.dcd --selection 'name O' \
  --block-ps 1000 --max-lag-ps 500 --output tip3p-msd
```

The maximum lag is at most half the block, by the defined fixed-origin sampling convention. For a 1,000 ps block
sampled every 0.1 ps, `--max-lag-ps 500` reports lags through 500 ps and uses the same
first 5,000 frames as time origins at every lag. Later frames contribute as endpoints.
`--max-lag-ps 1000` is rejected for that block. MDAnalysis's `EinsteinMSD` uses all
available origins at each lag, so the curves can differ.

Use `--axes xyz` for bulk or `--axes xy`, `x`, or `y` for the corresponding directional MSD.
By default, MDAnalysis NoJump unwraps the trajectory sequentially. Use `--already-unwrapped` for
coordinates already in the unwrapped convention. Analyze independent replicas separately.

The CSV contains MSD in Å² and lag time in ps. Inspect the curves before choosing a fit window.
Passing `--fit-ps FIRST LAST` applies one explicit window to every block and adds the block
diffusion estimates, their mean across blocks, and fit-quality diagnostics to the
JSON summary. Nonoverlapping block estimates measure within-run variability. Independent replica means are the units for between-run uncertainty.

With `--fit-ps`, `diffusion_fits.csv` and the JSON `block_fits` entries report, for
every block, D in Å²/ps and cm²/s, R², residual RMSE in Å², slope, intercept, actual
first/last fitted lag times, and the number of fitted points. The CLI prints D,
R², and RMSE as each block completes. Fits use ordinary least squares with a free
intercept. Residual RMSE is `sqrt(mean((MSD - fitted_MSD)**2))`.

Before reporting D, the CLI screens the requested interval for a log–log slope
near one: the global slope and slopes in three overlapping half-window segments
must all lie within `1 ± 0.1`. Each interval needs at least nine fitted points,
giving at least five in each local segment. Configure the tolerance with
`--diffusive-slope-tolerance` (a number between zero and one).

If any block fails, its D fields are `null` in JSON (blank in CSV), while the MSD,
regime-check slopes and reasons, and any computable linear-fit diagnostics are
retained. The process exits nonzero after saving all blocks. The overall mean is
withheld rather than silently averaging only accepted blocks. A block's failure
means no diffusive regime was identified **in the requested window**; the code
does not search other intervals in manual mode.

This is a configurable descriptive screen, not proof of normal diffusion or an
uncertainty estimate. Short windows, finite-record fluctuations and transient
MSD offsets can affect the decision. Inspect the curve and assess window/block
sensitivity. R² alone is not used to certify diffusion; correlations between MSD
points remain relevant to uncertainty. Without `--fit-ps` or `--auto-fit`, MSD export proceeds
without fitting or regime screening.

The Python `fit_diffusion` and `fit_diffusion_diagnostics` functions retain their
unchecked linear-fit behavior for compatibility. Use `checked_diffusion_fit` for
the same screened result as the CLI, or `assess_diffusive_regime` for the screen alone.


GROMACS coordinates can be analyzed with the same command. Use a matching topology and
trajectory, such as `topology.gro trajectory.xtc`, and select the water oxygens by the names
in that topology, for example `--selection 'resname SOL and name OW'`. For bulk self-diffusion
use a fixed-volume trajectory. A changing NPT cell needs a separate unwrapping analysis.

## TIP3P example

![Log–log oxygen MSD for the first 1 ns of bulk TIP3P, with a measured slope of 0.993 from 20 to 100 ps](examples/tip3p_1ns/msd_loglog.png)

The first 1 ns block of the 300 K pilot gives a log–log slope of **0.993** over the
shaded **20–100 ps** test window, close to the unit slope expected for diffusive motion.
The curve includes lags through **500 ps**. The separate linear fit to the untransformed
3D MSD over the same window gives `D = 4.6155e-5 cm²/s` for this block.

See the [example data](examples/tip3p_1ns/) to reproduce the MSD, then generate the figure
with Matplotlib:

```bash
python examples/tip3p_1ns/plot_msd.py tip3p-msd/msd.csv examples/tip3p_1ns/msd_loglog.png
```


### What happens beyond half?

The 520-water average looks smooth past half the record. Dividing the waters at
random into ten groups of 52 shows the scatter it hides (median of 1000 divisions):

| Lag (ps) | Origins per oxygen | Scatter between groups |
|---|---|---|
| 20 | 9,800 | 1.3% |
| 100 | 9,000 | 3.0% |
| 500 (half) | 5,000 | 8.1% |
| 900 | 1,000 | 11.3% |

Noise grows on both sides of half, so half is a practical stopping point rather
than a physical boundary. The groups share one trajectory: their scatter is a
teaching diagnostic, not an uncertainty for D. See the
[example notes](examples/tip3p_1ns/README.md#what-happens-beyond-half).


## MSD analysis tutorial

The [tutorial manuscript](preprint/main.tex) teaches one sequence for bulk
water: calculate MSD, inspect origin counts, assess global
and local log–log slopes, and report or withhold D. It includes commands,
a measured example and interpretation exercises. MDAnalysis provides the MSD
estimator; the accompanying workflow makes sampling and regime checks explicit.

Reproduce the tutorial figure, table and eight fit assessments from the saved
bulk-water curves:

```bash
python preprint/run_tutorial.py --output preprint/tutorial_results_new
```

Use a fresh output directory. The current
[comparison figure](preprint/tutorial_results/tutorial_diagnostics.png) shows
eight passing assessments under the configured criterion. The manuscript also
requests a 0.5–5 ps fit with a stricter tolerance, which withholds D. This reanalysis needs the saved CSV, not the
large input trajectory.

### Automatic fitting and provenance

Use `--auto-fit --auto-min-start-ps FIRST` instead of `--fit-ps FIRST LAST` to search independently within
each block. FIRST must be a positive, physically motivated minimum lag chosen
to exclude short-time motion; there is no universal default. The deterministic search uses up to 25 logarithmically spaced positive-lag targets mapped to saved-lag
indices as candidate endpoints. Defaults require at least 20 points, a last/first
lag ratio of 3, and duration of at least 25% of the available positive-lag range.
Configure these with `--auto-min-points`, `--auto-min-lag-ratio`, and
`--auto-min-span-fraction`. These defaults are operational choices, not universal
physical thresholds; specify them before interpreting results and check sensitivity.

Every candidate undergoes the same global and local slope screen. Among passing
candidates, the longest duration wins, with earliest start breaking ties. R² is
reported, not optimized. The search does not examine every possible interval.
No passing candidate means D is withheld and the CLI exits nonzero after saving
results. This means no qualifying window on the configured grid, not absence of
diffusion. `automatic_selection` records the rule, limits, all candidate diagnostics
and rejection reasons, and the selected candidate ID. Different blocks can select
different windows; inspect these before interpreting their mean.

Every successful analysis export includes provenance in `summary.json`: SHA-256
identities and sizes of topology, trajectory, analysis source and CSV outputs;
Python, NumPy and MDAnalysis versions; command arguments, parsed options and UTC
timestamps. Existing summary fields report effective lag range, discarded frames
and unwrapping choice. Hashes identify inputs; they do not validate equilibration,
periodic-boundary treatment or physical sampling. Fit residuals are descriptive;
this implementation does not estimate diffusion-coefficient uncertainty.

Automatic results label D as an apparent coefficient over the selected interval.
`analysis_status: inconclusive` means no qualifying candidate, not a diagnosis of
subdiffusion. `qualifying_window_D_range_cm2_per_s` reports variation across passing
windows. `boundary_sensitivity` shifts each endpoint by +/-10% of window duration,
reports feasible fits (including failed screens), and records the largest relative
change. Neither range is a confidence interval; no arbitrary stability threshold
is imposed. Boundary perturbations are diagnostics and can extend below the
search's minimum start lag.

For independent replicas of the same system on identical lag grids, use the Python
`analyze_independent_replicas(lags, replica_msds, min_start_ps=20,
bootstrap_samples=200, seed=0)` API. The example minimum start of 20 ps must be
justified for the system. It selects on the equally weighted replica-mean MSD,
then fits every replica over that common window. The whole-replica bootstrap
repeats window selection and records sampled replica IDs, selected intervals and
failures. Every original replica is screened over the common window; failed D
values remain null, and replicas are never silently dropped. The bootstrap reports
the failure fraction and 2.5th/97.5th percentiles conditional on successful selection.
These are not a demonstrated 95% confidence interval.

`max_bootstrap_failure_fraction=0.05` is an explicit reporting policy, not a
physical threshold. Choose it before interpreting results. The reported conditional
percentiles are withheld if that fraction is exceeded, the mean has no window,
any original replica fails, or fewer than two bootstrap selections succeed. Raw
conditional percentiles and all failures remain available for inspection. This
replaces the previous rule that withheld the range after any failed draw, whose
behavior depended excessively on bootstrap count. Few replicas limit reliability.
The CLI processes blocks of one trajectory; it does not infer replica independence
or supply replica-based uncertainty.

PyLAT already implements fixed-origin center-of-mass MSD and automatic near-unit
log-log slope screening. We acknowledge that precedent; our workflow does not
claim those ideas as novel. See [PyLAT MSD](https://github.com/MaginnGroup/PyLAT/blob/master/src/MSD.py)
and [diffusivity analysis](https://github.com/MaginnGroup/PyLAT/blob/master/src/calcDiffusivity.py).
Displacement relative to molecular or box size can aid interpretation but is not
a universal rejection criterion for confined or heterogeneous systems.

### Review checks and numerical limits

`longest_candidate` surfaces the widest searched interval and its full diagnostics
beside the selected fit. `longer_window_rejected` flags selection of a shorter
interval after a longer one failed; inspect this before interpreting transient
motion as long-time diffusion. The inclusive log-slope boundary uses an absolute
roundoff allowance of `1e-12`, recorded as `slope_boundary_atol`; this does not
materially widen the physical screening band. Near-unit power laws inside the
band can pass, and linear MSDs with non-negligible intercepts can fail.

The CLI stores block coordinates in float64 (twice the previous buffer memory),
then recenters each particle before the FFT calculation. MDAnalysis readers and
unwrapping may already supply float32 positions. Increasing buffer precision
cannot restore information lost upstream; large absolute unwrapped coordinates
require particular care. Tests compare high-offset float64 coordinates and their
float32-rounded equivalents against direct displacement references.

The molecular examples are single trajectories; neither a few replica bootstrap
samples nor window sensitivity establishes statistical coverage. The regression
cases test implementation behavior, not molecular validation or benchmark claims.

A linear MSD with a substantial intercept can fail the proportional-scaling
log-log screen even when free-intercept OLS recovers its slope. At a 20 ps
minimum start and 500 ps maximum lag, the default 25% span requires 120 ps;
the worked 20–100 ps interval is therefore a supplied-window exercise, not
a candidate in that default automatic search.
