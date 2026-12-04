# Cellulose with 10 wt% water for MSD illustration

New hydrated system: **32 finite cellulose DP8 chains and 260 waters**, totaling
6,252 atoms. Water mass / total cellulose-plus-water mass is **10.0152%**, the
nearest whole-water loading to the requested 10%. This is not a reused hydrated
trajectory. The dry chain coordinates, connectivity and CHARMM36 parameters come
from `hbond_acf_mdanalysis/cellulose/build/system/`.

The requested `hbond_acf_standalone` checkout contains hydrogen-bond code and an
index excerpt, but no cellulose coordinate trajectory. The separate dry-cellulose
setup provided the actual local structure and archived 21-step protocol.

## Preparation

`prepare.py` copies the dry system and force-field includes, creates a solvent
pool with `gmx solvate`, and uniformly samples 260 complete water molecules using
seed 20261203. This avoids taking only the first spatially ordered solvent entries.
Seed-water geometry is projected to the CHARMM TIP3P SETTLE distances before
writing the hydrated GRO file. The model is CHARMM-modified TIP3P with rigid water;
cellulose retains the reference unconstrained 1 fs dynamics.

The initial cellulose coordinates are aligned finite I-beta chains with padding.
They are a starting configuration, not an equilibrated amorphous reference. Water
redistribution, density and structural relaxation must be examined before the
production record is accepted as a cellulose-matrix example.

## Protocol

1. Energy minimization to a maximum force below 1000 kJ/mol/nm.
2. The complete **21-step temperature/pressure schedule**, with the same durations,
   thermostat settings and velocity-generation schedule as the dry reference.
   Original archive: `protocol_reference/`; executable CHARMM-adapted MDPs: `mdp/`.
   These stages total 1,560 ps and include 800 K heating and compression up to
   50,000 bar. This fixed-connectivity model does not represent chemical reactions.
3. An additional **1 ns NPT at 300 K and 1 bar**.
4. **200 ps NVT relaxation at 300 K**, using the final NPT box.
5. A separate **1 ns NVT production at 300 K**, continuing the relaxation checkpoint
   without generating new velocities. Full-system XTC frames every **0.1 ps**, with
   no full-precision position, velocity or force trajectory output. XTC precision
   is 0.001 nm. About 10,001 frames including the initial frame are expected.

The final reference temperature is 300 K, matching the bulk-water MSD example.
The added NPT and NVT relaxation stages precede production; their sufficiency is
to be assessed from density, energy and structural relaxation. A completed protocol
alone is not proof of equilibration.

## Run and resume

From this directory:

```bash
sbatch submit.slurm
```

The job requests **8 CPU cores, 8 GB RAM and 24 hours**. The CPU GROMACS binary is
selected explicitly in `run.sh` and can be overridden with `GMX_BIN`. Checkpoints
are written every five minutes. Re-running the same command resumes existing
checkpoints. Completion checks verify final step numbers, rather than relying only
on the presence of a final GRO file. `output/status.json` identifies the current
stage. No preprocessing warning overrides are used.

Do not change input files after starting a run. Create a separate directory for a
changed protocol. Production is one continuous record, not independent replicas.

## Validation and resources

Preparation checks completed before submission:

- Topology/coordinate atom counts and water mass fraction checked.
- Minimization converged in 91 steps to a maximum force of 915.49 kJ/mol/nm.
- A separate 1 ps 800 K NVT stability probe completed without a fatal error.
- All 25 workflow MDPs preprocessed without warning overrides. Continuation MDPs
  were syntax-checked with the smoke checkpoint; the actual workflow uses each
  preceding 300 K checkpoint.
- A capacity-only allocation/FFT probe for 10,001 frames and 260 water oxygens
  peaked at **312.3 MiB RSS**. This is not a scientific synthetic-trajectory test.

For 1 ns at 0.1 ps spacing, water-only float32 coordinates need **31.2 MB**. Raw
full-system float32 coordinates would need **750.3 MB**. Production XTC storage
projects to **230 MB** from the smoke trajectory; the actual production compression
can differ. Reserve **2 GiB** for the workflow, including equilibration files,
checkpoints, topology and analysis. The 8 GB job request provides headroom.
`resource_probe.json` and `protocol_provenance.json` retain measured values,
parameters and input hashes. Filesystem free space is not a personal-quota check.

## MSD analysis

After production completes and stationarity has been assessed, use an environment
with the repository dependencies, including tidynamics, plus Matplotlib:

```bash
bash analyze.sh
```

This compares full-range all-origin and half-range fixed-origin MSDs on the same
sequentially unwrapped coordinates, selecting all water oxygens with
`resname SOL and name OW`. It reports origin counts and shared-range differences.
No smoothing or diffusion coefficient fitting is applied. The analysis keeps a
fixed water identity selection and does not condition on residence near cellulose.
Outputs are descriptive; a noisy tail is not assumed in advance.

## Current submission

Simulation job **528613** runs the complete workflow. Analysis job **528614**
waits on `afterok:528613` and then produces `sampling_results/` with MSD comparison
figures and numerical outputs. Local `.analysis_deps/` supplies tidynamics 1.1.2
for the cluster analysis environment. Check status with:

```bash
squeue -j 528613,528614
cat output/status.json
```

If the simulation needs resubmission, the old analysis dependency must also be
updated or its job resubmitted after the new simulation job. The plots are
descriptive; equilibration and stationarity still require inspection.


## Completed MSD assessment

Both jobs completed successfully. The 1 ns production trajectory contains
10,001 frames and 260 selected water oxygens. Full-range and half-range curves
are in [sampling_results](sampling_results/sampling_comparison.png).
The maximum shared-range origin-convention difference is **4.1993%** near 226.3 ps.

The [regime assessment](regime_results/regime_assessment.png) applies the current
global/local slope criterion (1 ± 0.1) to windows 20–100, 100–250, 250–500 and
20–500 ps for both estimators. All eight tested windows fail; D is withheld.
Fixed-origin global slopes are 0.7105, 0.6829, 0.8421 and 0.7341, respectively.
The 250–500 ps linear fit has R² = 0.99986 despite failing the diffusion screen.
This illustrates why high R² alone is insufficient to certify diffusion.

The actual trajectory CLI was also tested at `--fit-ps 20 100`: it returned the
expected nonzero status, retained the MSD/diagnostics, and wrote null D values.
Those outputs are retained under `regime_results/cli_fit_20_100/`. The one-block
CLI uses 10,000 frames and discards the extra endpoint frame, whereas the sampling
comparison uses all 10,001. Input file hashes were verified.

Reproduce the eight window checks with a fresh output directory:

```bash
python assess_msd_regime.py --output regime_results_new
```

These are descriptive, single-record results. A failed window is not proof of
an anomalous-diffusion mechanism, and equilibration/stationarity still need review.
No claim is made about every possible fitting interval or longer trajectories.
