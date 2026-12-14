"""Show how bulk-water MSD curves scatter at long lags, including beyond half the record.

Waters are split at random into equal groups. Each group gives one all-origin
MSD curve. The scatter between groups shows noise that the average over all
waters hides. Groups share one trajectory: they are not independent replicas,
and their scatter is not an uncertainty for the diffusion coefficient.

With the trajectory:    python beyond_half.py --output NEW_DIRECTORY
From saved curves only: python beyond_half.py --from-saved SAVED --output NEW_DIRECTORY
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import shutil
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GROUPS = 10
SEED = 0
REGROUPINGS = 1000          # one random split can be unusually quiet or noisy
SAVE_EVERY_PS = 1.0
WINDOWS = [(20, 100), (100, 500), (500, 900)]
TABLE_LAGS = [20, 100, 250, 500, 700, 900]
CURVES = "group_msd.csv"
SPREAD = "regrouping_spread.csv"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def all_origin_msd_per_particle(coords):
    """Return MSD[lag, particle], using every available origin at each lag."""
    n, particles, _ = coords.shape
    out = np.empty((n, particles))
    lag = np.arange(n)
    length = 1 << (2 * n - 1).bit_length()
    for i in range(particles):
        x = coords[:, i].astype(np.float64)
        x -= x[0].copy()
        prefix = np.concatenate(([0.0], np.cumsum(np.sum(x * x, axis=1))))
        transform = np.fft.rfft(x, n=length, axis=0)
        correlation = np.fft.irfft(np.sum(np.abs(transform) ** 2, axis=1), n=length)[:n]
        out[:, i] = (prefix[n - lag] + prefix[n] - prefix[lag] - 2 * correlation) / (n - lag)
    out[0] = 0
    return out


def random_groups(particles, groups, rng):
    return np.array_split(rng.permutation(particles), groups)


def group_means(per_particle, groups):
    return np.stack([per_particle[:, g].mean(axis=1) for g in groups], axis=1)


def relative_spread(curves):
    """Sample standard deviation between groups, as a percentage of their mean."""
    return 100 * curves.std(axis=1, ddof=1) / curves.mean(axis=1)


def apparent_diffusion(lags, curves, window):
    """Free-intercept 3D fit for each group; result in 1e-5 cm^2/s."""
    keep = (lags >= window[0] - 1e-3) & (lags <= window[1] + 1e-3)
    return np.polyfit(lags[keep], curves[keep], 1)[0] / 6 * 10


def load_unwrapped(topology, trajectory, selection):
    import MDAnalysis as mda
    from MDAnalysis.transformations.nojump import NoJump
    u = mda.Universe(str(topology), str(trajectory))
    atoms = u.select_atoms(selection)
    if not len(atoms):
        raise ValueError("Empty selection")
    coords = np.empty((len(u.trajectory), len(atoms), 3), dtype=np.float32)
    unwrap = NoJump()
    for i, ts in enumerate(u.trajectory):
        unwrap(ts)
        coords[i] = atoms.positions
    return coords, float(u.trajectory.dt), mda.__version__


def analyse(args, output):
    """Calculate the curves from coordinates, check them, and save both CSV files."""
    coords, dt, mda_version = load_unwrapped(args.topology, args.trajectory, args.selection)
    n, particles, _ = coords.shape
    if particles % GROUPS:
        raise ValueError(f"{particles} particles cannot form {GROUPS} equal groups")
    per_particle = all_origin_msd_per_particle(coords)

    # Check 1: direct displacement sums, for every particle, on both sides of half.
    direct = []
    for k in sorted({1, n // 100, n // 10, n // 2, 7 * n // 10, 9 * n // 10}):
        step = coords[k:].astype(float) - coords[:n - k].astype(float)
        reference = np.mean(np.sum(step * step, axis=2), axis=0)
        np.testing.assert_allclose(per_particle[k], reference, rtol=1e-7, atol=1e-6)
        direct.append({"lag_frames": k, "largest_absolute_difference_angstrom2":
                       float(np.max(np.abs(per_particle[k] - reference)))})
    # Check 2: the average over particles is the MDAnalysis curve saved by compare_sampling.py.
    saved_path = HERE / "sampling_results" / "msd_comparison.csv"
    saved = np.genfromtxt(saved_path, delimiter=",", names=True)["all_full_msd_angstrom2"]
    np.testing.assert_allclose(per_particle.mean(axis=1), saved, rtol=1e-7, atol=1e-6)

    stride = max(1, round(SAVE_EVERY_PS / dt))
    rows = np.arange(0, n, stride)
    lags, thin = rows * dt, per_particle[rows]

    # Repeat the random grouping, so that no conclusion rests on one split.
    rng = np.random.default_rng(SEED)
    groupings = [random_groups(particles, GROUPS, rng) for _ in range(REGROUPINGS)]
    spreads = np.empty((REGROUPINGS, len(rows) - 1))
    fits = np.empty((REGROUPINGS, len(WINDOWS)))
    for r, groups in enumerate(groupings):
        curves = group_means(thin, groups)
        spreads[r] = relative_spread(curves[1:])
        fits[r] = [apparent_diffusion(lags, curves, w).std(ddof=1) for w in WINDOWS]
    low, middle, high = np.percentile(spreads, [5, 50, 95], axis=0)
    # Draw the most typical split: smallest departure from the median spread, in
    # log units, over the table lags and the three fit windows.
    at = [int(np.argmin(np.abs(lags[1:] - lag))) for lag in TABLE_LAGS]
    departure = np.hstack([np.log(spreads[:, at] / middle[at]), np.log(fits / np.median(fits, axis=0))])
    typical = int(np.argmin(np.sum(departure ** 2, axis=1)))
    chosen = group_means(thin, groupings[typical])
    with (output / CURVES).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["lag_ps", "origins_per_oxygen", "all_waters_msd_angstrom2"]
                        + [f"group_{g + 1}_msd_angstrom2" for g in range(GROUPS)])
        for k, row, lag in zip(rows, chosen, lags):
            writer.writerow([f"{lag:.6f}", n - k] + [f"{v:.6f}" for v in (row.mean(), *row)])

    with (output / SPREAD).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["lag_ps", "median_spread_percent", "p5_spread_percent", "p95_spread_percent"])
        writer.writerows([f"{v:.6f}" for v in row] for row in zip(lags[1:], middle, low, high))
    return {
        "selection": args.selection, "particles": particles, "frames": n, "dt_ps": dt,
        "estimator": "all available origins at each lag; per-particle FFT",
        "direct_checks": direct,
        "matches_saved_mdanalysis_curve": True,
        "regroupings": REGROUPINGS, "regrouping_seed": SEED, "drawn_grouping": typical,
        "drawn_grouping_rule": "closest to the median spread over the table lags and fit windows",
        "regrouped_D_spread_1e-5_cm2_per_s": {
            f"{a}-{b}": dict(zip(("p5", "median", "p95"),
                                 (float(v) for v in np.percentile(fits[:, i], [5, 50, 95]))))
            for i, (a, b) in enumerate(WINDOWS)},
        "mdanalysis_version": mda_version,
        "input_sha256": {Path(p).name: sha256(p) for p in (args.topology, args.trajectory)},
        "reference_curve_sha256": sha256(saved_path),
    }


def summarise(output):
    """Every reported number is recomputed from the saved curves."""
    data = np.genfromtxt(output / CURVES, delimiter=",", names=True)
    regrouped = np.genfromtxt(output / SPREAD, delimiter=",", names=True)
    lags = data["lag_ps"]
    curves = np.stack([data[f"group_{g + 1}_msd_angstrom2"] for g in range(GROUPS)], axis=1)
    spread = np.full(len(lags), np.nan)
    spread[1:] = relative_spread(curves[1:])
    table = []
    for lag in TABLE_LAGS:
        k = int(np.argmin(np.abs(lags - lag)))
        table.append({"lag_ps": lag, "origins_per_oxygen": int(data["origins_per_oxygen"][k]),
                      "median_spread_percent": float(regrouped["median_spread_percent"][k - 1]),
                      "p5_spread_percent": float(regrouped["p5_spread_percent"][k - 1]),
                      "p95_spread_percent": float(regrouped["p95_spread_percent"][k - 1]),
                      "drawn_grouping_spread_percent": float(spread[k])})
    fits = []
    for window in WINDOWS:
        d = apparent_diffusion(lags, curves, window)
        fits.append({"window_ps": list(window), "group_D_1e-5_cm2_per_s": d.tolist(),
                     "mean": float(d.mean()), "sd": float(d.std(ddof=1)),
                     "min": float(d.min()), "max": float(d.max())})
    return data, curves, spread, table, fits


def plot(output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    data, curves, spread, _, fits = summarise(output)
    regrouped = np.genfromtxt(output / SPREAD, delimiter=",", names=True)
    lags, average = data["lag_ps"], data["all_waters_msd_angstrom2"]
    half = (lags[-1] + SAVE_EVERY_PS) / 2
    shown = (lags > 0) & (lags <= 950)
    teal, orange, grey = "#007f73", "#bf6a19", "#9a9a9a"
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.4), layout="constrained")

    ax = axes[0, 0]
    ax.plot(lags[shown], curves[shown], color=grey, lw=1)
    ax.plot([], [], color=grey, lw=1, label="One group of 52 waters")
    ax.plot(lags[shown], average[shown], color=teal, lw=2.2, label="All 520 waters")
    ax.set(xlabel="Lag (ps)", ylabel="MSD (Å²)", title="a  The average looks smooth; the groups fan out")

    ax = axes[0, 1]
    late = shown & (lags >= 5)
    ax.plot(lags[late], curves[late] / lags[late, None] / 6 * 10, color=grey, lw=1)
    ax.plot(lags[late], average[late] / lags[late] / 6 * 10, color=teal, lw=2.2)
    ax.set(xlabel="Lag (ps)", ylabel="MSD / 6τ (10⁻⁵ cm²/s)", title="b  Same curves divided by 6 × lag (axis from 3 to 6)", ylim=(3, 6))

    ax = axes[1, 0]
    keep = regrouped["lag_ps"] <= 950
    ax.fill_between(regrouped["lag_ps"][keep], regrouped["p5_spread_percent"][keep],
                    regrouped["p95_spread_percent"][keep], color=orange, alpha=.18, lw=0,
                    label="5–95% of random groupings")
    ax.plot(regrouped["lag_ps"][keep], regrouped["median_spread_percent"][keep], color=orange, lw=2,
            label="Median grouping")
    ax.plot(lags[shown], spread[shown], color="#444444", lw=1, ls="--", label="Grouping drawn in a, b and d")
    ax.set(xlabel="Lag (ps)", ylabel="SD between groups (% of mean MSD)",
           title="c  Scatter grows steadily, with no jump at half", ylim=(0, 22))

    for ax in axes.flat[:3]:
        ax.axvline(half, color="black", lw=1, ls=":")
        ax.annotate("half", (half, 1), xycoords=("data", "axes fraction"), xytext=(4, -12),
                    textcoords="offset points", fontsize=9)
        ax.set_xlim(0, 950)
    axes[0, 0].legend(fontsize=8, loc="upper left", frameon=False)
    axes[1, 0].legend(fontsize=8, loc="upper left", frameon=False)

    ax = axes[1, 1]
    for i, fit in enumerate(fits):
        d = np.sort(fit["group_D_1e-5_cm2_per_s"])
        ax.scatter(i + np.linspace(-.14, .14, len(d)), d, s=34, color=grey, edgecolor="white", lw=.8,
                   label="One group" if i == 0 else None)
        ax.plot([i - .24, i + .24], [fit["mean"]] * 2, color=teal, lw=2.2, label="Mean of groups" if i == 0 else None)
        ax.annotate(f"SD {fit['sd']:.2f}", (i, d[-1]), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=9)
    ax.set(xticks=range(len(fits)), xticklabels=["{}–{}".format(*f["window_ps"]) for f in fits],
           xlabel="Fit window (ps)", ylabel="Apparent D (10⁻⁵ cm²/s)", xlim=(-.5, 2.5), ylim=(0, 7.8),
           title="d  D scatters more when fitted at longer lags")
    ax.legend(fontsize=8, loc="lower left", frameon=False)
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=.2)
        ax.set_title(ax.get_title(), loc="left", fontsize=11)
        if ax.get_title(loc="center"):
            ax.set_title("", loc="center")
    for suffix in ("pdf", "png"):
        fig.savefig(output / f"beyond_half.{suffix}", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--topology", type=Path, default=HERE / "topology.pdb")
    parser.add_argument("--trajectory", type=Path, default=HERE / "trajectory.dcd")
    parser.add_argument("--selection", default="name O")
    parser.add_argument("--from-saved", type=Path, help="Reuse saved curves; no trajectory needed")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a fresh output directory; existing results are preserved")
    if args.from_saved:
        record = json.loads((args.from_saved / "summary.json").read_text())["trajectory_analysis"]
        args.output.mkdir(parents=True)
        for name in (CURVES, SPREAD):
            if sha256(args.from_saved / name) != record["curve_sha256"][name]:
                raise ValueError(f"Saved curve does not match its recorded hash: {name}")
            shutil.copyfile(args.from_saved / name, args.output / name)
    else:
        args.output.mkdir(parents=True)
        record = analyse(args, args.output)
        record["curve_sha256"] = {name: sha256(args.output / name) for name in (CURVES, SPREAD)}
    *_, table, fits = summarise(args.output)
    summary = {
        "scope": "Scatter between random groups of waters in one trajectory. Not replicas; not an uncertainty of D.",
        "groups": GROUPS, "saved_lag_spacing_ps": SAVE_EVERY_PS,
        "spread_by_lag": table, "fits_by_window": fits, "trajectory_analysis": record,
        "script_sha256": sha256(__file__), "python_version": platform.python_version(),
        "numpy_version": np.__version__}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    plot(args.output)
    print("Lag (ps)  Origins  Spread between groups (%): median of random groupings, 5-95% range")
    for row in table:
        print(f"{row['lag_ps']:8d} {row['origins_per_oxygen']:8d} {row['median_spread_percent']:8.1f}   "
              f"({row['p5_spread_percent']:.1f}-{row['p95_spread_percent']:.1f})")
    print("Window (ps)  D mean ± SD of the drawn groups (1e-5 cm2/s)  Range  Median SD of all groupings")
    for fit in fits:
        key = "{}-{}".format(*fit["window_ps"])
        print(f"{key:>11}  {fit['mean']:.2f} ± {fit['sd']:.2f}   {fit['min']:.2f}-{fit['max']:.2f}   "
              f"{record['regrouped_D_spread_1e-5_cm2_per_s'][key]['median']:.2f}")


if __name__ == "__main__":
    main()
