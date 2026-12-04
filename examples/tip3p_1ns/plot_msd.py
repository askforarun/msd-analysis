"""Plot the TIP3P pilot's first block and its log–log slope."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("msd_csv", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    data = np.genfromtxt(args.msd_csv, delimiter=",", names=True)
    mask = (data["block"] == 1) & (data["lag_ps"] > 0) & (data["msd_angstrom2"] > 0)
    lag = data["lag_ps"][mask]
    msd = data["msd_angstrom2"][mask]
    fit = (lag >= 20) & (lag <= 100)
    alpha, intercept = np.polyfit(np.log(lag[fit]), np.log(msd[fit]), 1)
    reference = np.exp(intercept) * 50 ** (alpha - 1) * lag

    fig, ax = plt.subplots(figsize=(6.4, 4.1), layout="constrained")
    ax.axvspan(20, 100, color="#e28a2b", alpha=0.12, label="20–100 ps test window")
    ax.loglog(lag, reference, "--", color="#6b7280", lw=1.2, label="Slope 1 reference")
    ax.loglog(lag, msd, color="#006d77", lw=1.7, label="TIP3P oxygen MSD")
    ax.loglog(lag[fit], np.exp(intercept) * lag[fit] ** alpha, color="#b95016", lw=2,
              label=f"Log–log fit: slope {alpha:.3f}")
    ax.set(xlabel="Lag time (ps)", ylabel="3D MSD (Å²)", title="Bulk TIP3P at 300 K · first 1 ns")
    ax.legend(frameon=False)
    fig.savefig(args.figure, dpi=180)
    plt.close(fig)
    print(f"Log–log slope (20–100 ps): {alpha:.6f}")


if __name__ == "__main__":
    main()
