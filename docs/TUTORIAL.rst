Reader walkthrough: stop at half?
=================================

Purpose and prerequisites
-------------------------
Learn to distinguish lag time from simulation time, see how noise grows with lag
even when the averaged curve looks smooth, explain which origins enter
an MSD, inspect a supplied fitting window, and report an apparent D or an
inconclusive outcome with its provenance. Know basic Python arrays, periodic
boundaries and molecular trajectories. Allow roughly 30–60 minutes for the
saved-curve route; this is an estimate, not a learner-tested duration.

Start in the repository/release root. Use Python 3.12, a terminal and a writable
output directory. The commands below use a POSIX shell (Linux/macOS). The worked
environment was measured on Linux; other platforms have not been validated.

1. Install and verify
---------------------
::

    python3.12 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements-tutorial.txt
    python -m pip install --no-deps -e .
    python tools/check_environment.py --strict
    msd-blocks --help

The checker reports Python/package versions and the analysis module's installed
path. If Python 3.12 is missing, install that interpreter using your institution's
supported method first. The package supports a wider dependency range, but the
worked numerical results were tested with the pinned file. Do not substitute
an old globally installed CLI for the active environment's command.

2. Reproduce the saved molecular example
----------------------------------------
This route needs neither raw trajectories, GROMACS, Slurm nor a GPU. The release
contains this CSV:

* examples/tip3p_1ns/sampling_results/msd_comparison.csv

::

    python preprint/run_tutorial.py --output reader-results
    python tools/check_tutorial_results.py reader-results

Expected console: bulk_water: 8 of 8 windows pass.
There are four supplied windows for each of two origin conventions, not eight
independent trajectories. Outputs:

* tutorial_diagnostics.pdf/.png: MSDs, slope diagnostics and origin counts.
* tutorial_fits.csv: each interval, D, slope, intercept, R², RMSE and screen reason.
* tutorial_summary.json: the same decisions plus source and implementation hashes.
* tutorial_table.tex: the four fixed-origin rows used in the manuscript.

Inspect the bulk-water fixed-origin 20–100 ps row: apparent D approximately
4.6155e-5 cm²/s, global exponent approximately 0.9928, R² approximately 0.999983.
The first retained lag can lie slightly beyond 20 ps because of timestamp
precision. No smoothing is applied. When a window fails the screen, D is withheld
(null in JSON, blank in CSV); a withheld coefficient is a usable result.

3. Explain the sampling before fitting
--------------------------------------
For N frames and maximum lag L, the fixed-origin curve uses K=N-L origins for
every lag, while the all-origin curve uses N-lag. Check this in the origin-count
columns. At lag L the origin sets coincide. Cropping an all-origin curve does
not change any retained displacement observation. Fixed counts do not imply
independent observations or a precision improvement. The script's direct
checks, rather than equality of unlike estimators, validate the FFT calculation.

4. See what happens beyond half
-------------------------------
The average over all 520 waters looks smooth past half the record. Redraw the
saved comparison between ten random groups of 52 waters (no trajectory needed)::

    python examples/tip3p_1ns/beyond_half.py \
      --from-saved examples/tip3p_1ns/beyond_half_results \
      --output reader-results-beyond-half

Expected median scatter between groups: 1.3% at 20 ps, 3.0% at 100 ps, 8.1% at
500 ps (half) and 11.3% at 900 ps. The median standard deviation of apparent D,
in 1e-5 cm²/s, is 0.17 for 20–100 ps, 0.46 for 100–500 ps and 0.88 for 500–900 ps.
The growth is gradual: half is a convention, not the point where noise begins.

One random division can be unusually quiet or noisy, so the medians use 1000
divisions and the figure draws the one closest to the median. Outputs:

* beyond_half.pdf/.png: group curves, scatter against lag, and D for each group.
* group_msd.csv: the ten drawn curves and the 520-water average, every 1 ps.
* regrouping_spread.csv: median and 5–95% scatter over 1000 random divisions.
* summary.json: reported values, checks, seed, versions and input hashes.

Groups share one trajectory. They are not replicas, and their scatter is not an
uncertainty for D. With the trajectory restored (next step), omit --from-saved
to recalculate the curves.

5. Optional: process the actual trajectory
------------------------------------------
The separate local data bundle restores these paths under the repository root:

* examples/tip3p_1ns/topology.pdb and trajectory.dcd

The trajectory is roughly 180 MiB before compression. Have at least
2 GiB RAM and 2 GiB free working storage for this example analysis; this is
planning guidance, not a measured upper bound for arbitrary systems. The CLI's
double-precision water-only buffer is about 125 MB;
FFT temporaries and full-frame readers add memory.

First compute without fitting:
::

    msd-blocks examples/tip3p_1ns/topology.pdb \
      examples/tip3p_1ns/trajectory.dcd --selection 'name O' \
      --block-ps 1000 --max-lag-ps 500 --output reader-msd

Then use a new output directory for the supplied window:
::

    msd-blocks examples/tip3p_1ns/topology.pdb \
      examples/tip3p_1ns/trajectory.dcd --selection 'name O' \
      --block-ps 1000 --max-lag-ps 500 --fit-ps 20 100 \
      --output reader-bulk-fit

Read msd.csv, diffusion_fits.csv and summary.json. D is apparent and conditional
on the interval. OLS fit diagnostics do not estimate D uncertainty. The same
slope screen is applied globally and in three overlapping half-windows.
A linear curve with a sizable intercept can fail proportional log-log scaling
even when a free-intercept fit recovers its slope.

Now request a fit that is withheld, using very short lags and a stricter tolerance:
::

    msd-blocks examples/tip3p_1ns/topology.pdb \
      examples/tip3p_1ns/trajectory.dcd --selection 'name O' \
      --block-ps 1000 --max-lag-ps 500 --fit-ps 0.5 5 \
      --diffusive-slope-tolerance 0.05 --output reader-withheld-fit

This deliberately exits nonzero after saving results. Confirm that MSD exists,
D and the overall mean are null, and the rejection reason is recorded, although
R² is approximately 0.99996. With the default tolerance of 0.1 the same window
passes, so always report the tolerance used.

For all-origin validation/comparison, run the commands in the manuscript with
fresh output directories. The scripts share sequentially unwrapped coordinates.

6. Only then try automatic selection
------------------------------------
::

    python preprint/check_automatic_windows.py --min-start-ps 20 \
      --output automatic-reader.json

This saved-curve command reports bulk water at approximately 20.1–500 ps with
apparent D approximately 4.524e-5 cm²/s.
It saves the decision and exits normally, even if no window qualifies. The trajectory CLI instead returns
nonzero after a rejected fit. For that CLI replace '--fit-ps 20 100' in the bulk
command with '--auto-fit --auto-min-start-ps 20' and use a fresh output path.

The minimum start is a physical input, not automatically inferred. The search
uses logarithmic endpoints and explicit minimum span/point/lag-ratio limits.
For eligible lags 20–500 ps the 25% duration rule requires 120 ps: the manual
20–100 ps exercise is not a candidate under these defaults. Inspect all candidates,
the longest rejected candidate, selected bounds, and boundary sensitivity.
Vary justified limits to assess sensitivity, not to force a passing result.
Window ranges and endpoint perturbations are not statistical uncertainty.

Independent replicas require matched observables and lag grids. Use the Python
replica-analysis API documented in README.md only after establishing independence.
It does not convert temporal blocks into replicas. Bootstrap percentiles are
conditional and accompanied by selection-failure fractions, not validated coverage.

Troubleshooting
---------------
* Existing output directory: choose a new name; the scripts preserve old results.
* Missing topology/trajectory: use the saved-curve route or restore the data bundle.
* Empty selection: inspect atom names in your topology; keep identities fixed.
* Missing box/unwrapping error: supply valid boxes or independently verified
  unwrapped coordinates. Do not bypass the error without checking coordinates.
* Irregular timestamps: inspect saved-frame spacing; fitting cannot repair it.
* Max lag exceeds half a block: reduce it or justify a longer block.
* No complete block: reduce block duration after considering sampling implications.
* No qualifying window: retain the MSD and inconclusive result; inspect stationarity,
  time coverage and the search constraints before deciding on further simulation.
* Memory limit: select the relevant particles or shorten blocks after considering
  the changed observable/lag coverage. Do not reduce data blindly until D passes.

Self-check and answers
-----------------------
1. Why does cropping leave retained values unchanged? It removes output rows,
   without recalculating their displacement averages.
2. Why agree at the common maximum lag? Both use exactly N-L eligible origins.
3. What distinguishes withheld D from bad output? Saved curves and diagnostic
   reasons remain available; the fit status explains the scientific abstention.
4. Is a high R² or small boundary sensitivity a confidence interval? Neither is.
5. Can a slope below one identify confinement or subdiffusion? Not by itself;
   assess structural/thermodynamic stationarity, longer records and replication.
6. Why does the 520-water curve not look noisy? Averaging cancels part of the
   scatter, and errors at neighbouring lags move together, so it stays smooth.

Reader completion record
-------------------------
Record interpreter and package versions; successful environment and output checks;
manual interpretation of one accepted and one withheld fit; explanation of origin
counts; and one justified sensitivity comparison. A person unfamiliar with the
project should complete this route without author help and record unclear steps.
The current automated walkthrough is not a substitute for that human usability test.
