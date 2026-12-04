# TIP3P example

The local files `topology.pdb` and `trajectory.dcd` contain the first 10,000 frames of the
520-water, 300 K TIP3P pilot (Slurm job 527682). The source is the OpenMM bulk NVT run
`04c2213ab00d97fd95edea88e753de28` in the polarizable_cellulose workspace. The frames are
spaced by 0.1 ps and the cubic box edge is about 2.49126 nm. Both data files are ignored by Git.

From the repository root:

```bash
python msd_blocks.py examples/tip3p_1ns/topology.pdb examples/tip3p_1ns/trajectory.dcd \
  --selection 'name O' --block-ps 1000 --max-lag-ps 500 --output tip3p-msd
```


## MSD sampling comparison

Compare MDAnalysis all-origin MSD with the production half-range fixed-origin
MSD on exactly the same sequentially unwrapped oxygen coordinates:

```bash
python examples/tip3p_1ns/compare_sampling.py \
  --output examples/tip3p_1ns/sampling_results
```

Install the package dependencies (including tidynamics) and Matplotlib first.
Choose a fresh output directory; existing results are preserved. To regenerate
only the figures, pass `--plot-only` with the existing output directory.

The saved [comparison](sampling_results/sampling_comparison.png) shows almost
overlapping curves: the maximum absolute relative difference over 0–500 ps is
0.7915%, near 290 ps. There is no pronounced noisy tail in this bulk-water record.
No smoothing or diffusion fitting was applied. The [log–log view](sampling_results/sampling_loglog.png)
and [summary](sampling_results/summary.json) give additional context.

`msd_comparison.csv` retains every lag, both curves and origin counts.
`summary.json` records software versions, hashes of inputs and analysis sources,
and direct-displacement checks at representative lags. The all-origin/full and
all-origin/half curves coincide by construction in the shared range; the fixed
and all-origin curves coincide at the common 500 ps endpoint. This is a descriptive
single-record comparison, not a measurement of noise reduction or accuracy.
