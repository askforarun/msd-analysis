"""Plot the water case study. Run from the repository with Python."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from msd_fitting import automatic_diffusion_fit

CURVE = ROOT / "examples/tip3p_1ns/sampling_results/msd_comparison.csv"
OUTPUT_DIR = ROOT / "water-case-figure"


def main():
    if OUTPUT_DIR.exists():
        raise SystemExit("Choose a fresh OUTPUT_DIR")
    data = np.genfromtxt(CURVE, delimiter=",", names=True)
    keep = np.isfinite(data["fixed_half_msd_angstrom2"])
    lag, msd = data["lag_ps"][keep], data["fixed_half_msd_angstrom2"][keep]
    fit = automatic_diffusion_fit(lag, msd, "xyz", slope_tolerance=0.1)
    if fit["D_cm2_per_s"] is None:
        raise SystemExit("Water fit withheld: " + fit["regime_reason"])
    window = (lag >= fit["fit_start_ps"]) & (lag <= fit["fit_stop_ps"])
    slope, intercept = np.polyfit(lag[window], msd[window], 1)
    assert np.isclose(slope / 6 * 1e-4, fit["D_cm2_per_s"], rtol=1e-12)
    fig, ax = plt.subplots(figsize=(6.2, 3.3), layout="constrained")
    ax.plot(lag, msd, color="#176b9b", lw=2, label="MSD (fixed origins)")
    ax.plot(lag[window], intercept+slope*lag[window], color="#b95d15", lw=1.4,
            ls="--", label="Linear fit, 0.4–500 ps")
    ax.set(xlabel="Lag time (ps)", ylabel="MSD (Å²)", xlim=(0, 500), ylim=(0, None))
    ax.legend(frameon=False, loc="upper left")
    ax.grid(alpha=.15)
    OUTPUT_DIR.mkdir(parents=True)
    fig.savefig(OUTPUT_DIR / "water_msd.pdf")
    fig.savefig(OUTPUT_DIR / "water_msd.png", dpi=200)
    plt.close(fig)
    print(f"Water: {len(lag)} lags; D={fit['D_cm2_per_s']:.10g} cm²/s")


if __name__ == "__main__":
    main()
