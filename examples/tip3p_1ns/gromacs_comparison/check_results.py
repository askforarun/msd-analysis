"""Check committed GROMACS water output against the saved MSD Origins curve."""
from pathlib import Path
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from msd_fitting import checked_diffusion_fit


def main():
    with (HERE / "water-gromacs-all.xvg").open() as stream:
        gmx = np.loadtxt([line for line in stream if line.strip() and not line.startswith(("#", "@"))])
    saved = np.genfromtxt(
        ROOT / "examples/tip3p_1ns/sampling_results/msd_comparison.csv",
        delimiter=",", names=True,
    )[:len(gmx)]
    assert len(gmx) == 5001
    np.testing.assert_allclose(gmx[:, 0], saved["lag_ps"], rtol=2e-6, atol=1e-6)
    reference = saved["all_half_msd_angstrom2"]
    difference = np.abs(100 * gmx[:, 1] - reference)
    fit = checked_diffusion_fit(saved["lag_ps"], reference, "xyz", (20, 500), 0.1)
    positive = reference > 0
    measured = {
        "max_absolute_msd_difference_angstrom2": float(difference.max()),
        "max_relative_msd_difference_positive_lags": float((difference[positive] / reference[positive]).max()),
        "D_cm2_per_s": fit["D_cm2_per_s"],
    }
    expected = json.loads((HERE / "comparison.json").read_text())
    for name in ("max_absolute_msd_difference_angstrom2", "max_relative_msd_difference_positive_lags"):
        np.testing.assert_allclose(measured[name], expected[name], rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(measured["D_cm2_per_s"], expected["msd_origins_fit"]["D_cm2_per_s"], rtol=1e-9)
    assert fit["regime_status"] == "passes_diffusive_screen"
    print(json.dumps(measured, indent=2))
    print("GROMACS water comparison checks passed")


if __name__ == "__main__":
    main()
