# Ethanol in water: an MSD with few molecules

20 ethanol molecules in 2,000 TIP3P waters, 300 K, 1 ns. With only 20 molecules to average,
the MSD can be noisy before half the record. It is the contrast to the
[bulk-water example](../tip3p_1ns/README.md).

| File | Contents |
|---|---|
| `topology.gro`, `trajectory.xtc` | Run 1: ethanol atoms only, 10,001 frames every 0.1 ps |
| `sampling_results/` | Saved all-origin and fixed-origin MSD of run 1 |
| `replica_check.csv` | MSD of all three runs, every 1 ps |
| `inputs/`, `mdp/`, `run.sh` | Everything needed to repeat the simulations |

Follow one atom per molecule, the CH2 carbon:

Edit `analyze_msd.py` in the repository root:

```python
TOPOLOGY = "examples/ethanol_water_1ns/topology.gro"
TRAJECTORY = "examples/ethanol_water_1ns/trajectory.xtc"
SELECTION = "name C2"
OUTPUT_DIR = Path("ethanol-msd")
```

Run `python analyze_msd.py`. Then edit `fit_msd.py` to read `ethanol-msd/msd.csv`. Set `FIT_METHOD="manual"` and `FIT_RANGE_PS=(20,500)`; running `python fit_msd.py` withholds D.

The record has 10,001 frames and the tool uses all of them. With the maximum lag at half
(5,000 frames), it uses the same 5,001 origins at every lag. An all-origin average uses a count that falls with lag, from 10,000 at the
first positive lag to 1 at the last.

## How it was made

Ethanol uses OPLS-AA and water uses TIP3P, both from the `oplsaa.ff` files shipped with
GROMACS 2026.1. Steps: minimization, 100 ps NVT, 1 ns NPT at 1 bar, 200 ps NVT, then 1 ns NVT
production. Three runs started from different random positions and velocities. This system was
chosen because few molecules should give a noisy average; its size and run length were fixed before
seeing any results. The tutorial uses run 1 because it is
the first; the other two show how much 1 ns runs of 20 molecules can differ:

| Lag | Run 1 | Run 2 | Run 3 |
|---|---|---|---|
| 100 ps | 184 Å² | 186 Å² | 172 Å² |
| 500 ps | 1223 Å² | 1020 Å² | 833 Å² |
| 900 ps | 2141 Å² | 1774 Å² | 1643 Å² |
| D, fitted 20–500 ps (10⁻⁵ cm²/s) | 4.05 | 3.37 | 2.80 |
| Slope check, 20–500 ps | fails | passes | passes |

These fits use all origins.

To repeat one run: `GMX_BIN=/path/to/gmx bash run.sh 1`. Results will not match exactly.
The fitted D is for teaching; it has no finite-size correction or uncertainty.
