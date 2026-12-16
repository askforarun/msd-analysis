# GROMACS comparison on the local water record

This directory retains the actual GROMACS 2026.1 mixed-precision output for 520 water oxygen sites, 10,000 saved frames, about 0.1 ps spacing and a 500 ps lag cap. The manuscript's general GROMACS source inspection uses version 2026.4; the executable run here is explicitly 2026.1. No ethanol output is included in this comparison.

- `water-gromacs-all.xvg`: unmodified GROMACS output, including its command and diffusion legend. MSD units are nm²; multiply by 100 for Å². The diffusion legend uses units of 10⁻⁵ cm²/s. Its reported +/- value is GROMACS's split-interval diagnostic, not an independent-replica confidence interval.
- `comparison.json`: settings, actual MSD Origins fitting interval, coefficients, curve differences, source hashes and raw XVG checksum.
- `gromacs.log`, `gromacs-version.txt`: execution and build records.
- `conversion.json`: frame/site counts and time range of the DCD-to-TRR format conversion.
- `endpoint-check.json`: independent direct-displacement check of the observations retained at the lag cap.
- `prepare_water.py`: ordinary MDAnalysis format conversion; no resampling or unwrapping is applied during conversion.
- `check_results.py`: checks this XVG against the existing, public saved water all-origin curve. This does not require the private raw trajectory.

## Reproduce from the raw water record

The raw PDB/DCD files remain local and are not publicly archived. With those files available, the following commands run from the repository root. `gromacs-water/` must be a fresh directory.

```bash
python examples/tip3p_1ns/gromacs_comparison/prepare_water.py
gmx --version
gmx msd \
  -s gromacs-water/water-oxygen.pdb \
  -f gromacs-water/water-oxygen.trr \
  -sel 'name O' -rmpbc no \
  -trestart 0.1 -maxtau 500 \
  -beginfit 20 -endfit 500 \
  -o gromacs-water/water-gromacs-all.xvg
```

The format-conversion script was run independently and its PDB/TRR files were byte-identical to those used for this GROMACS run. GROMACS's periodic displacement processing remains on, while whole-molecule reconstruction is disabled for this oxygen-site analysis. An older installed 2023.2 executable failed on sub-ps timestamps; that failed output is not used here.

For MSD Origins, the original water PDB/DCD filenames, `SELECTION="name O"`, `AXES="xyz"`, `ORIGIN_MODE="all"` and `MAX_LAG_PS=500` define the corresponding analysis. The manual standalone fit uses `(20,500)` ps and tolerance 0.1. Fixed origins are a different average and are not used for this comparison.

The current shared-job budget refused the full 520-site allocation. The numerical check therefore called the unchanged `origin_msd` function in ten batches of 52 sites, with the memory guard enabled before each batch, and averaged the batch MSDs with particle-count weights. These batches are computational partitions, not independent replicas. The resulting curve agrees with the previously saved all-origin water curve within 8e-9 Å². No numerical routine or guard was modified.

## Results and endpoint precision

GROMACS reports **D = 4.5311 × 10⁻⁵ cm²/s**. MSD Origins reports **D = 4.531117585 × 10⁻⁵ cm²/s**, passing the slope screen for the actual retained interval of approximately **20.1–500 ps**. The nominal requested interval was 20–500 ps; finite-precision lag timestamps exclude the saved value just below 20 ps in MSD Origins. The exported GROMACS curve gives 4.531130009 × 10⁻⁵ cm²/s when refitted over its exported 20–500 ps points.

The maximum relative curve difference is **0.0392%**, occurring at the lag cap; this is a numerical implementation comparison from one trajectory and provides no uncertainty estimate. In this run, GROMACS's floating-point comparison against `-maxtau 500` retains **4,379** of the nominal **5,000** starts at the endpoint. This is specific to the converted record's timestamps and the inspected comparison logic, not a statement about all GROMACS runs. The direct endpoint check uses the first saved TRR time t0 and each float32 endpoint time t[j], accepting an origin i=j−5000 when `t[j] - (t0 + 0.1*i) <= 500`. It yields 1373.127972 Å², consistent with the rounded XVG value of 1373.13 Å². The full 5,000-origin direct average is 1372.592741 Å².

The public saved-output check is:

```bash
python examples/tip3p_1ns/gromacs_comparison/check_results.py
```

Agreement of the finite-record calculations is not proof of diffusion or a ranking of origin conventions. All reported values concern this single water record.
