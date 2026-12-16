# TIP3P example

The local files `topology.pdb` and `trajectory.dcd` contain the first 10,000 frames of the
520-water, 300 K TIP3P pilot (Slurm job 527682). The source is the OpenMM bulk NVT run
`04c2213ab00d97fd95edea88e753de28` in the polarizable_cellulose workspace. The frames are
spaced by 0.1 ps and the cubic box edge is about 2.49126 nm. Both data files are ignored by Git.

From the repository root:

Edit `analyze_msd.py` in the repository root:

```python
TOPOLOGY = "examples/tip3p_1ns/topology.pdb"
TRAJECTORY = "examples/tip3p_1ns/trajectory.dcd"
SELECTION = "name O"
OUTPUT_DIR = Path("tip3p-msd")
```

Run `python analyze_msd.py`. The raw water files are local and not publicly archived; readers can use the saved curves instead.

## MSD sampling comparison

This optional diagnostic shows the full lag range. `analyze_msd.py` defaults to half, but an explicit `MAX_LAG_PS` can extend to the full span. The fixed-origin half-range curve uses 5,000 starts at each lag; all-origin counts decrease from 9,999 at the first positive lag to 1 at the last.

Edit the filenames, selection and `OUTPUT_DIR` at the top of `compare_sampling.py`, then run `python examples/tip3p_1ns/compare_sampling.py`. Use a fresh output directory. Setting `PLOT_ONLY=True` redraws existing data. Dependencies are in the root requirements file.

The saved [comparison](sampling_results/sampling_comparison.png) shows almost
overlapping curves: the maximum absolute relative difference over 0–500 ps is
0.7915%, near 290 ps. The 520-water average shows no visibly noisy tail, but that
smoothness does not mean the long lags are precise: see
[What happens beyond half?](#what-happens-beyond-half)
No smoothing or diffusion fitting was applied. The [log–log view](sampling_results/sampling_loglog.png)
and [summary](sampling_results/summary.json) give additional context.

`msd_comparison.csv` retains every lag, both curves and origin counts.
`summary.json` records software versions, hashes of inputs and analysis sources,
and direct-displacement checks at representative lags. The all-origin/full and
all-origin/half curves coincide by construction in the shared range; the fixed
and all-origin curves coincide at the common 500 ps endpoint. This is a descriptive
single-record comparison, not a measurement of noise reduction or accuracy.

## What happens beyond half?

See [half_lag_comparison.py](../half_lag_comparison.py), which compares this water record
with [ethanol in water](../ethanol_water_1ns/README.md) up to the longest possible lag.
Water noise (standard error between molecules) is 1.0% at 100 ps, 2.7% at 500 ps and 3.7%
at 900 ps. This is one run, so it does not show that half, or any other lag, is a safe cutoff.

## GROMACS comparison

The [GROMACS comparison](gromacs_comparison/README.md) retains the actual water XVG, matching MSD Origins results, runnable flags and a saved-output checker. It uses all available origins, every saved frame and a 500 ps lag cap; the local PDB/DCD can be converted without resampling using the supplied Python script.
