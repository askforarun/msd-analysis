"""Compare all-origin and half-range fixed-origin water MSDs; no diffusion fitting."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import platform
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from importlib.metadata import version
from MDAnalysis.analysis.msd import EinsteinMSD
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.transformations.nojump import NoJump

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from msd_blocks import fixed_origin_msd


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def plot_results(output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    data = np.genfromtxt(output / "msd_comparison.csv", delimiter=",", names=True)
    summary = json.loads((output / "summary.json").read_text())
    t = data["lag_ps"]
    half = np.isfinite(data["fixed_half_msd_angstrom2"])
    pos = t > 0
    all_values = data["all_full_msd_angstrom2"]
    fixed = data["fixed_half_msd_angstrom2"]
    orange, green = "#bf6a19", "#007f73"
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    ax = axes[0, 0]
    ax.plot(t, all_values, color=orange, label="All origins: full lag range")
    ax.plot(t[half], fixed[half], color=green, label="Fixed origins: half lag range")
    ax.axvline(t[half][-1], ls=":", color="gray", lw=1)
    ax.set(xlabel="Lag (ps)", ylabel="MSD (Å²)", title="Full water record")
    ax.legend(fontsize=8)
    ax = axes[0, 1]
    ax.plot(t[half], all_values[half], color=orange, label="All origins: retained half range")
    ax.plot(t[half], fixed[half], color=green, label="Fixed origins: half range")
    ax.set(xlabel="Lag (ps)", ylabel="MSD (Å²)", title="Shared range, identical coordinates")
    ax.legend(fontsize=8)
    ax = axes[1, 0]
    ax.semilogy(t, data["all_origins_per_atom"], color=orange, label="All origins")
    ax.semilogy(t[half], data["fixed_origins_per_atom"][half], color=green, label="Fixed origins")
    ax.set(xlabel="Lag (ps)", ylabel="Origins per oxygen", title="Origin count falls at long lags")
    ax.legend(fontsize=8)
    ax = axes[1, 1]
    ax.plot(t[half & pos], data["fixed_minus_all_percent"][half & pos], color=green)
    ax.axhline(0, color="black", lw=1, ls="--")
    ax.set(xlabel="Lag (ps)", ylabel="100 × (fixed − all) / all", title="Difference on the shared range (%)")
    fig.suptitle(f'Water oxygen MSD: {summary["selected_atoms"]} oxygens, {summary["frames"]:,} frames; no smoothing or diffusion fitting')
    for ext in ("png", "pdf"):
        fig.savefig(output / f"sampling_comparison.{ext}", dpi=180)
    plt.close(fig)
    fig, (ax, counts) = plt.subplots(2, 1, figsize=(7, 6), layout="constrained", sharex=True,
                                  gridspec_kw={"height_ratios": [2, 1]})
    ax.loglog(t[pos], all_values[pos], color=orange, label="All origins: full range")
    ax.loglog(t[half & pos], fixed[half & pos], color=green, label="Fixed origins: half range")
    ax.axvline(t[half][-1], color="gray", ls=":", lw=1)
    ax.set(ylabel="MSD (Å²)", title="Water oxygen MSD: log–log view")
    ax.legend()
    counts.loglog(t[pos], data["all_origins_per_atom"][pos], color=orange)
    counts.loglog(t[half & pos], data["fixed_origins_per_atom"][half & pos], color=green)
    counts.set(xlabel="Lag (ps)", ylabel="Origins per oxygen")
    for ext in ("png", "pdf"):
        fig.savefig(output / f"sampling_loglog.{ext}", dpi=180)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    p.add_argument("--topology", type=Path, default=here / "topology.pdb")
    p.add_argument("--trajectory", type=Path, default=here / "trajectory.dcd")
    p.add_argument("--selection", default="name O")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--plot-only", action="store_true")
    args = p.parse_args()
    if args.plot_only:
        plot_results(args.output)
        return
    if args.output.exists():
        p.error("Choose a fresh output directory; existing results are preserved")
    u = mda.Universe(str(args.topology), str(args.trajectory))
    atoms = u.select_atoms(args.selection)
    n = len(u.trajectory)
    dt = float(u.trajectory.dt)
    if len(atoms) == 0 or n < 4 or not np.isfinite(dt) or dt <= 0:
        p.error("Need a nonempty selection, at least four frames and a positive frame interval")
    coords = np.empty((n, len(atoms), 3), dtype=np.float32)
    times = np.empty(n)
    box_lengths = np.empty((n, 3))
    unwrap = NoJump()
    for i, ts in enumerate(u.trajectory):
        times[i] = ts.time
        if ts.dimensions is None:
            raise ValueError("Periodic dimensions required for NoJump")
        box_lengths[i] = ts.dimensions[:3]
        unwrap(ts)
        coords[i] = atoms.positions
    expected = times[0] + np.arange(n) * dt
    if not np.allclose(times, expected, rtol=0, atol=max(dt*2e-6, np.max(np.abs(times))*2*np.finfo(np.float32).eps)):
        raise ValueError("Nonuniform saved frame times")
    if not np.isfinite(coords).all():
        raise ValueError("Nonfinite coordinates after unwrapping")
    print(f'Loaded and unwrapped {n} frames for {len(atoms)} oxygens; dt={dt:.10g} ps', flush=True)
    # Both estimators receive exactly the same unwrapped float32 coordinates.
    memory = mda.Universe.empty(len(atoms))
    memory.load_new(coords, format=MemoryReader, dt=dt)
    all_values = EinsteinMSD(memory, select="all", msd_type="xyz", fft=True).run().results.timeseries
    last_lag = n // 2
    fixed = fixed_origin_msd(coords, last_lag, "xyz")
    np.testing.assert_allclose(fixed[-1], all_values[last_lag], rtol=1e-10, atol=1e-7)
    # Verify representative real-water lags against direct displacement sums.
    checks = []
    for lag in sorted({1, n//100, n//10, last_lag, 9*n//10, n-1}):
        a = coords[lag:].astype(float) - coords[:n-lag].astype(float)
        direct_all = np.mean(np.sum(a*a, axis=2))
        np.testing.assert_allclose(all_values[lag], direct_all, rtol=1e-9, atol=1e-7)
        check = {"lag_frames": lag, "all_fft_minus_direct_angstrom2": float(all_values[lag] - direct_all)}
        if lag <= last_lag:
            a = coords[lag:lag+n-last_lag].astype(float) - coords[:n-last_lag].astype(float)
            direct_fixed = np.mean(np.sum(a*a, axis=2))
            np.testing.assert_allclose(fixed[lag], direct_fixed, rtol=1e-9, atol=1e-7)
            check["fixed_fft_minus_direct_angstrom2"] = float(fixed[lag] - direct_fixed)
        checks.append(check)
    lags = np.arange(n) * dt
    delta = fixed - all_values[:last_lag+1]
    relative = np.full(last_lag+1, np.nan)
    relative[1:] = 100*delta[1:] / all_values[1:last_lag+1]
    maximum = 1 + int(np.argmax(np.abs(relative[1:])))
    snapshots = []
    for requested in (1, 20, 100, 250, 500, 750, 900, 999.9):
        k = min(n-1, int(round(requested/dt)))
        row = {"requested_lag_ps": requested, "actual_lag_ps": float(lags[k]),
               "all_msd_angstrom2": float(all_values[k]), "all_origins_per_atom": n-k}
        if k <= last_lag:
            row.update(fixed_msd_angstrom2=float(fixed[k]), fixed_origins_per_atom=n-last_lag,
                       fixed_minus_all_percent=float(relative[k]))
        snapshots.append(row)
    summary = {"selection": args.selection, "selected_atoms": len(atoms), "frames": n,
               "dt_ps": dt, "elapsed_record_ps": float(times[-1]-times[0]),
               "max_fixed_lag_ps": float(last_lag*dt), "fixed_origins_per_atom": n-last_lag,
               "axes": "xyz", "unwrap": "sequential MDAnalysis NoJump; once for both estimators",
               "drift_removal": "none; matches production default", "diffusion_fit": "not performed",
               "smoothing": "none", "all_origin_backend": "MDAnalysis EinsteinMSD fft=True",
               "fixed_origin_backend": "production fixed_origin_msd",
               "box_edge_min_angstrom": box_lengths.min(axis=0).tolist(),
               "box_edge_max_angstrom": box_lengths.max(axis=0).tolist(),
               "direct_checks": checks, "shared_endpoint_difference_angstrom2": float(delta[-1]),
               "maximum_absolute_percent_difference_shared_range": float(abs(relative[maximum])),
               "lag_at_maximum_percent_difference_ps": float(lags[maximum]),
               "signed_percent_difference_at_maximum": float(relative[maximum]),
               "rms_percent_difference_shared_positive_lags": float(np.sqrt(np.mean(relative[1:]**2))),
               "selected_lags": snapshots,
               "python_version": platform.python_version(), "numpy_version": np.__version__,
               "mdanalysis_version": mda.__version__, "tidynamics_version": version("tidynamics"),
               "input_sha256": {str(p.resolve()): sha256(p) for p in (args.topology, args.trajectory)},
               "source_sha256": {p.name: sha256(p) for p in (Path(__file__), Path(fixed_origin_msd.__code__.co_filename))},
               "interpretation": "Single-record descriptive comparison; differences do not establish noise reduction or accuracy improvement."}
    args.output.mkdir(parents=True)
    with (args.output / "msd_comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["lag_ps", "all_full_msd_angstrom2", "all_half_msd_angstrom2", "fixed_half_msd_angstrom2",
                         "all_origins_per_atom", "fixed_origins_per_atom", "fixed_minus_all_percent"])
        writer.writerows((lags[k], all_values[k], all_values[k] if k <= last_lag else "",
                          fixed[k] if k <= last_lag else "", n-k, n-last_lag if k <= last_lag else "",
                          relative[k] if 0 < k <= last_lag else "") for k in range(n))
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    plot_results(args.output)
    print(json.dumps({key: summary[key] for key in ("maximum_absolute_percent_difference_shared_range",
          "lag_at_maximum_percent_difference_ps", "shared_endpoint_difference_angstrom2")}, indent=2), flush=True)


if __name__ == "__main__":
    main()
