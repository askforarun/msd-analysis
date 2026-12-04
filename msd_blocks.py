"""Compute blockwise MSDs using MDAnalysis and retain a user-selected lag range."""

import argparse
import csv
import json
import math
import hashlib
import platform
from datetime import datetime, timezone
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.transformations.nojump import NoJump


def frame_count(time_ps, dt_ps):
    """Convert a duration or lag to an exact number of frame intervals."""
    if not math.isfinite(time_ps) or time_ps < 0:
        raise ValueError("Times must be finite and nonnegative")
    frames = round(time_ps / dt_ps)
    if not math.isclose(frames * dt_ps, time_ps, rel_tol=2e-6, abs_tol=1e-8):
        raise ValueError(f"{time_ps:g} ps is not a multiple of the frame interval ({dt_ps:g} ps)")
    return frames


def fixed_origin_msd(coords, last_lag, axes):
    """Average squared displacements over origins that support every lag."""
    n_frames = len(coords)
    n_origins = n_frames - last_lag
    lag = np.arange(last_lag + 1)
    fft_length = 1 << (2 * n_frames - 2).bit_length()
    squared_displacements = np.zeros(len(lag))
    for axis in axes:
        positions = coords[:, :, "xyz".index(axis)].astype(np.float64)
        positions -= positions[0].copy()
        squared = np.sum(positions**2, axis=1)
        prefix = np.concatenate(([0.0], np.cumsum(squared)))
        start = np.fft.rfft(positions[:n_origins], n=fft_length, axis=0)
        end = np.fft.rfft(positions, n=fft_length, axis=0)
        correlation = np.fft.irfft(np.sum(start.conj() * end, axis=1), n=fft_length)
        squared_displacements += (prefix[n_origins] + prefix[lag + n_origins]
                                  - prefix[lag] - 2 * correlation[lag])
    squared_displacements[0] = 0
    return np.maximum(squared_displacements, 0) / (n_origins * coords.shape[1])


def block_msds(universe, selection, block_ps, max_lag_ps=None, axes="xyz", unwrap=True):
    """Yield MSD and time-origin counts for each complete, nonoverlapping block."""
    atoms = universe.select_atoms(selection)
    if not len(atoms):
        raise ValueError(f"Empty atom selection: {selection}")
    dt = float(universe.trajectory.dt)
    if not math.isfinite(dt) or dt <= 0:
        raise ValueError("The trajectory must define a positive frame interval")
    n = frame_count(block_ps, dt)
    last_lag = n // 2 if max_lag_ps is None else frame_count(max_lag_ps, dt)
    if not 1 <= last_lag <= n // 2:
        raise ValueError("Expected a positive maximum lag no longer than half the block")
    lead = np.arange(last_lag + 1)
    frame_times = lead * dt
    origins = np.full_like(lead, n - last_lag)
    blocks, discarded = divmod(len(universe.trajectory), n)
    if blocks == 0:
        raise ValueError("Trajectory has no complete block")
    no_jump = NoJump() if unwrap else None
    first_time = None
    coords = np.empty((n, len(atoms), 3), dtype=np.float64)
    for index, ts in enumerate(universe.trajectory[:blocks * n]):
        if first_time is None:
            first_time = ts.time
        expected_time = first_time + index * dt
        # XTC stores timestamps as float32 and rounding grows with absolute time.
        time_tolerance = min(dt / 10, max(dt * 2e-6, abs(expected_time) * 2 * np.finfo(np.float32).eps))
        if not math.isclose(ts.time, expected_time, rel_tol=0, abs_tol=time_tolerance):
            raise ValueError("FFT analysis requires uniformly spaced frames")
        if no_jump is not None:
            no_jump(ts)
        coords[index % n] = atoms.positions
        if index % n != n - 1:
            continue
        values = fixed_origin_msd(coords, last_lag, axes)
        yield index // n + 1, frame_times, origins, values, discarded


def layer_conditioned_msd(xy, membership, origins, lags):
    """Yield lag, origin count, survival count/fraction and two sets of xy MSDs.

    Coordinates must be unwrapped. Membership has shape (frames, particles).
    The first MSD uses all particles in the layer at each origin. The second
    uses only particles that remained in it at all sampled frames through lag.
    Empty survivor sets are represented by None.
    """
    initially_inside = membership[origins]
    n_initial = int(initially_inside.sum())
    if not n_initial:
        raise ValueError("No water was in the layer at the selected time origins")
    run = np.zeros_like(membership, dtype=np.int32)
    run[-1] = membership[-1]
    for frame in range(len(run) - 2, -1, -1):
        run[frame] = (run[frame + 1] + 1) * membership[frame]
    start_xy = xy[origins]
    duration = run[origins]
    for lag in lags:
        squared = (xy[origins + lag] - start_xy) ** 2
        msd = squared[initially_inside].mean(axis=0)
        survivors = duration > lag
        n = int(survivors.sum())
        retained = squared[survivors].mean(axis=0) if n else (None, None)
        yield lag, n_initial, n, n / n_initial, *msd, msd.sum(), *retained, sum(retained) if n else None


def fit_diffusion_diagnostics(lags, msd, axes, fit_range):
    """Fit MSD = intercept + 2*d*D*lag and return descriptive fit diagnostics.

    This is an unchecked linear fit; use checked_diffusion_fit for regime screening.
    R-squared and residual RMSE measure agreement with the fitted straight line.
    They do not account for correlations between MSD points or quantify uncertainty
    in D, and high R-squared alone does not establish normal diffusion.
    """
    lags = np.asarray(lags, dtype=float)
    msd = np.asarray(msd, dtype=float)
    if lags.ndim != 1 or msd.shape != lags.shape or len(lags) == 0:
        raise ValueError("Lags and MSD must be matching nonempty one-dimensional arrays")
    if not np.isfinite(lags).all() or not np.isfinite(msd).all() or np.any(np.diff(lags) <= 0):
        raise ValueError("Lags must increase strictly and lags/MSD must be finite")
    if not axes or any(axis not in "xyz" for axis in axes) or len(set(axes)) != len(axes):
        raise ValueError("Axes must contain distinct Cartesian directions")
    if len(fit_range) != 2 or not np.isfinite(fit_range).all():
        raise ValueError("Fit window must have two finite boundaries")
    selected = (lags >= fit_range[0]) & (lags <= fit_range[1])
    if not 0 < fit_range[0] < fit_range[1] <= lags[-1] or selected.sum() < 3:
        raise ValueError("Fit window must contain at least three positive retained lags")
    x, y = lags[selected], msd[selected]
    if np.ptp(y) == 0:
        raise ValueError("MSD fit slope is nonpositive or non-finite: constant MSD")
    slope, intercept = np.polyfit(x, y, 1)
    if not math.isfinite(slope) or slope <= 0 or not math.isfinite(intercept):
        raise ValueError("MSD fit slope is nonpositive or non-finite")
    residuals = y - (slope * x + intercept)
    sse = float(np.sum(residuals**2))
    sst = float(np.sum((y - y.mean())**2))
    diffusion = float(slope / (2 * len(axes)))
    return {"D_angstrom2_per_ps": diffusion, "D_cm2_per_s": diffusion * 1e-4,
            "slope_angstrom2_per_ps": float(slope), "intercept_angstrom2": float(intercept),
            "r_squared": float(1 - sse / sst), "rmse_angstrom2": float(np.sqrt(sse / len(x))),
            "fit_start_ps": float(x[0]), "fit_stop_ps": float(x[-1]), "n_fit_points": len(x)}


def fit_diffusion(lags, msd, axes, fit_range):
    """Return an unchecked slope-derived D in Å²/ps; CLI uses checked_diffusion_fit."""
    return fit_diffusion_diagnostics(lags, msd, axes, fit_range)["D_angstrom2_per_ps"]


def assess_diffusive_regime(lags, msd, fit_range, slope_tolerance=0.1):
    """Screen a requested window, without searching for or proving diffusion.

    Require at least nine positive MSD points and log-log slopes within
    1 +/- tolerance globally and in three overlapping half-window segments.
    This is a configurable descriptive criterion, not a statistical test.
    """
    if not np.isfinite(slope_tolerance) or not 0 < slope_tolerance < 1:
        raise ValueError("Diffusive slope tolerance must be finite and between 0 and 1")
    lags, msd = np.asarray(lags, dtype=float), np.asarray(msd, dtype=float)
    if lags.ndim != 1 or msd.shape != lags.shape or not np.isfinite(lags).all() or not np.isfinite(msd).all():
        raise ValueError("Regime check requires matching finite one-dimensional arrays")
    selected = (lags >= fit_range[0]) & (lags <= fit_range[1])
    x, y = lags[selected], msd[selected]
    result = {"regime_status": "not_identified_in_requested_window", "regime_reason": "",
              "loglog_slope": None, "local_loglog_slopes": [],
              "local_window_bounds_ps": [], "loglog_slope_tolerance": float(slope_tolerance),
              "slope_boundary_atol": 1e-12}
    if len(x) < 9:
        result["regime_reason"] = "Need at least nine fitted points to check sustained log-log behavior"
        return result
    if np.any(x <= 0) or np.any(y <= 0) or np.any(np.diff(x) <= 0):
        result["regime_reason"] = "Log-log screening requires increasing positive lags and positive MSD"
        return result
    width = (len(x) + 1) // 2
    starts = [0, (len(x) - width) // 2, len(x) - width]
    result["loglog_slope"] = float(np.polyfit(np.log(x), np.log(y), 1)[0])
    for start in starts:
        stop = start + width
        result["local_loglog_slopes"].append(float(np.polyfit(np.log(x[start:stop]), np.log(y[start:stop]), 1)[0]))
        result["local_window_bounds_ps"].append([float(x[start]), float(x[stop - 1])])
    slopes = [result["loglog_slope"], *result["local_loglog_slopes"]]
    if all(np.isfinite(value) and abs(value - 1) <= slope_tolerance + result["slope_boundary_atol"] for value in slopes):
        result["regime_status"] = "passes_diffusive_screen"
        result["regime_reason"] = "Global and all three local log-log slopes satisfy the configured criterion"
    else:
        result["regime_reason"] = "Global or local log-log slope lies outside 1 +/- configured tolerance"
    return result


def checked_diffusion_fit(lags, msd, axes, fit_range, slope_tolerance=0.1):
    """Return descriptive diagnostics but withhold D when the regime screen fails."""
    regime = assess_diffusive_regime(lags, msd, fit_range, slope_tolerance)
    try:
        fit = fit_diffusion_diagnostics(lags, msd, axes, fit_range)
    except ValueError as exc:
        # Keep a uniform report schema so failed blocks can still be exported.
        selected = (np.asarray(lags) >= fit_range[0]) & (np.asarray(lags) <= fit_range[1])
        times = np.asarray(lags)[selected]
        fit = {"D_angstrom2_per_ps": None, "D_cm2_per_s": None,
               "slope_angstrom2_per_ps": None, "intercept_angstrom2": None,
               "r_squared": None, "rmse_angstrom2": None,
               "fit_start_ps": float(times[0]) if len(times) else None,
               "fit_stop_ps": float(times[-1]) if len(times) else None, "n_fit_points": len(times)}
        regime["regime_status"] = "not_identified_in_requested_window"
        regime["regime_reason"] = str(exc)
    if regime["regime_status"] != "passes_diffusive_screen":
        fit["D_angstrom2_per_ps"] = fit["D_cm2_per_s"] = None
    return {**fit, **regime}


def automatic_diffusion_fit(lags, msd, axes="xyz", slope_tolerance=0.1,
                            min_points=20, min_lag_ratio=3.0, min_span_fraction=0.25, *, min_start_ps):
    """Screen a deterministic grid; select the widest passing interval, then earliest.

    All candidates span at least a configured fraction of the available positive-lag
    range and a lag ratio. This is a descriptive screen, not statistical inference.
    """
    x, y = np.asarray(lags, dtype=float), np.asarray(msd, dtype=float)
    if (x.ndim != 1 or y.shape != x.shape or len(x) < 2 or
            not np.isfinite(x).all() or not np.isfinite(y).all() or
            np.any(np.diff(x) <= 0) or x[0] < 0):
        raise ValueError("Automatic fitting requires finite matching arrays and increasing nonnegative lags")
    if not isinstance(min_points, (int, np.integer)) or min_points < 9:
        raise ValueError("min_points must be an integer of at least nine")
    if not np.isfinite(min_lag_ratio) or min_lag_ratio <= 1:
        raise ValueError("min_lag_ratio must exceed one")
    if not np.isfinite(min_span_fraction) or not 0 < min_span_fraction <= 1:
        raise ValueError("min_span_fraction must be in (0, 1]")
    if not np.isfinite(slope_tolerance) or not 0 < slope_tolerance < 1:
        raise ValueError("slope_tolerance must be in (0, 1)")
    if not np.isfinite(min_start_ps) or min_start_ps <= 0:
        raise ValueError("min_start_ps must be finite and positive, chosen to exclude short-time motion")
    positive = np.flatnonzero((x > 0) & (x >= min_start_ps))
    if len(positive):
        targets = np.geomspace(x[positive[0]], x[positive[-1]], min(25, len(positive)))
        grid = np.unique(np.searchsorted(x, targets).clip(positive[0], positive[-1]))
    else:
        grid = []
    candidates = []
    span = x[positive[-1]] - x[positive[0]] if len(positive) else 0
    for a in grid:
        for b in grid:
            if b - a + 1 < min_points or x[b] - x[a] < min_span_fraction * span or x[b] / x[a] < min_lag_ratio:
                continue
            fit = checked_diffusion_fit(x, y, axes, (x[a], x[b]), slope_tolerance)
            candidates.append({"candidate_id": len(candidates), **fit})
    accepted = [c for c in candidates if c["D_angstrom2_per_ps"] is not None]
    chosen = min(accepted, key=lambda c: (-(c["fit_stop_ps"] - c["fit_start_ps"]), c["fit_start_ps"])) if accepted else None
    result = dict(chosen) if chosen else checked_diffusion_fit(x, y, axes, (float(x[positive[0]]) if len(positive) else 1., float(x[-1])), slope_tolerance)
    if chosen is None:
        result["D_angstrom2_per_ps"] = result["D_cm2_per_s"] = None
        result["regime_status"] = "no_qualifying_automatic_window"
        result["regime_reason"] = "No candidate satisfied the configured span, point-count and slope criteria"
        for key in ("fit_start_ps", "fit_stop_ps", "slope_angstrom2_per_ps", "intercept_angstrom2",
                    "r_squared", "rmse_angstrom2", "loglog_slope"):
            result[key] = None
        result["n_fit_points"] = 0
        result["local_loglog_slopes"] = []
        result["local_window_bounds_ps"] = []
    result.pop("candidate_id", None)
    result["automatic_selection"] = {
        "algorithm": "log_grid_widest_passing_v2", "grid_points_max": 25,
        "min_start_ps": min_start_ps, "min_points": min_points, "min_lag_ratio": min_lag_ratio,
        "min_span_fraction": min_span_fraction,
        "ranking": "largest duration, then earliest start; R-squared is not a selection score",
        "selected_candidate_id": chosen["candidate_id"] if chosen else None,
        "candidate_count": len(candidates), "accepted_candidate_count": len(accepted),
        "candidates": candidates}
    result["interpretation"] = "apparent diffusion coefficient over the selected window; not certification of diffusion"
    result["analysis_status"] = "candidate_identified" if chosen else "inconclusive"
    result["qualifying_window_D_range_cm2_per_s"] = ([min(c["D_cm2_per_s"] for c in accepted),
                                                     max(c["D_cm2_per_s"] for c in accepted)] if accepted else None)
    longest = min(candidates, key=lambda c: (-(c["fit_stop_ps"] - c["fit_start_ps"]), c["fit_start_ps"])) if candidates else None
    result["longest_candidate"] = dict(longest) if longest else None
    result["longer_window_rejected"] = bool(chosen and longest and
        (longest["fit_stop_ps"] - longest["fit_start_ps"] > chosen["fit_stop_ps"] - chosen["fit_start_ps"]))
    result["boundary_sensitivity"] = window_sensitivity(x, y, axes, chosen, slope_tolerance) if chosen else None
    return result


def window_sensitivity(lags, msd, axes, selected, slope_tolerance=0.1):
    """Perturb both endpoints by +/-10% of duration; report all feasible fits.

    Sensitivity is descriptive and does not define an uncertainty interval.
    """
    lo, hi = selected["fit_start_ps"], selected["fit_stop_ps"]
    shift = 0.1 * (hi - lo)
    results = []
    for da in (-1, 0, 1):
        for db in (-1, 0, 1):
            a, b = lo + da * shift, hi + db * shift
            if a <= 0 or b > lags[-1] or a >= b or np.count_nonzero((lags >= a) & (lags <= b)) < 9:
                continue
            fit = checked_diffusion_fit(lags, msd, axes, (a, b), slope_tolerance)
            # Preserve apparent slope estimates even when the perturbed screen fails.
            raw = fit_diffusion_diagnostics(lags, msd, axes, (a, b)) if fit["slope_angstrom2_per_ps"] is not None else {}
            results.append({"start_shift": da, "stop_shift": db, **fit,
                            "unchecked_apparent_D_cm2_per_s": raw.get("D_cm2_per_s")})
    values = [r["unchecked_apparent_D_cm2_per_s"] for r in results if r["unchecked_apparent_D_cm2_per_s"] is not None]
    return {"endpoint_shift_fraction": 0.1, "results": results,
            "apparent_D_range_cm2_per_s": [min(values), max(values)] if values else None,
            "max_relative_change": max(abs(v / selected["D_cm2_per_s"] - 1) for v in values) if values else None,
            "note": "Feasible boundary perturbations; not a confidence interval or acceptance criterion"}


def analyze_independent_replicas(lags, replica_msds, *, min_start_ps, axes="xyz",
                                 bootstrap_samples=200, seed=0,
                                 max_bootstrap_failure_fraction=0.05, **search_options):
    """Select a common window and bootstrap independent replicas, repeating selection.

    Percentiles are conditional on successful bootstrap selections, not demonstrated
    coverage. The configurable failure fraction is a reporting policy, not physics.
    Caller must establish independence and matching systems/grids/particle content.
    """
    curves = np.asarray(replica_msds, dtype=float)
    if curves.ndim != 2 or len(curves) < 2 or curves.shape[1] != len(lags) or not np.isfinite(curves).all():
        raise ValueError("Need at least two independent, finite replica MSDs on the same lag grid")
    if not isinstance(bootstrap_samples, int) or bootstrap_samples < 2:
        raise ValueError("bootstrap_samples must be an integer >=2")
    if not np.isfinite(max_bootstrap_failure_fraction) or not 0 <= max_bootstrap_failure_fraction < 1:
        raise ValueError("max_bootstrap_failure_fraction must be in [0, 1)")
    tolerance = search_options.get("slope_tolerance", 0.1)
    selected = automatic_diffusion_fit(lags, curves.mean(axis=0), axes, min_start_ps=min_start_ps, **search_options)
    common = (selected["fit_start_ps"], selected["fit_stop_ps"])
    fits = [checked_diffusion_fit(lags, curve, axes, common, tolerance) for curve in curves] if selected["D_cm2_per_s"] is not None else []
    rejected = [i for i, fit in enumerate(fits) if fit["D_cm2_per_s"] is None]
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(bootstrap_samples):
        ids = rng.integers(0, len(curves), len(curves))
        fit = automatic_diffusion_fit(lags, curves[ids].mean(axis=0), axes, min_start_ps=min_start_ps, **search_options)
        draws.append({"replica_indices": ids.tolist(), "D_cm2_per_s": fit["D_cm2_per_s"],
                      "fit_start_ps": fit["fit_start_ps"], "fit_stop_ps": fit["fit_stop_ps"],
                      "status": fit["analysis_status"]})
    values = [d["D_cm2_per_s"] for d in draws if d["D_cm2_per_s"] is not None]
    failures = bootstrap_samples - len(values)
    fraction = failures / bootstrap_samples
    percentiles = np.percentile(values, [2.5, 97.5]).tolist() if len(values) >= 2 else None
    reportable = bool(fits) and not rejected and fraction <= max_bootstrap_failure_fraction and percentiles is not None
    reason = ("Conditional percentiles available; coverage not established" if reportable else
              "No mean window, replica screen failure, insufficient successful draws, or failure fraction above policy limit")
    return {"selection_on_replica_mean": selected, "replica_fits_common_window": fits,
            "rejected_replica_indices": rejected,
            "analysis_status": "candidate_identified" if reportable else "inconclusive",
            "bootstrap": {"seed": seed, "samples": bootstrap_samples, "replicas": len(curves),
                          "failed_selections": failures, "failure_fraction": fraction,
                          "max_failure_fraction": max_bootstrap_failure_fraction, "draws": draws,
                          "conditional_percentiles_2_5_97_5_cm2_per_s": percentiles,
                          "reported_conditional_percentiles_cm2_per_s": percentiles if reportable else None,
                          "reporting_reason": reason,
                          "note": "Percentiles condition on successful selections; not a validated 95% confidence interval. Failed replicas are never dropped. Few replicas limit reliability. Blocks are not independent replicas."}}


def file_identity(path):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology")
    parser.add_argument("trajectory")
    parser.add_argument("--selection", default="all")
    parser.add_argument("--block-ps", type=float, required=True)
    parser.add_argument("--max-lag-ps", type=float,
                        help="Maximum lag in ps, capped at half the block. Defaults to that cap.")
    parser.add_argument("--axes", choices=("x", "y", "z", "xy", "xz", "yz", "xyz"), default="xyz")
    parser.add_argument("--already-unwrapped", action="store_true")
    fit_mode = parser.add_mutually_exclusive_group()
    fit_mode.add_argument("--auto-fit", action="store_true", help="Search a documented candidate grid; abstain if no interval qualifies.")
    parser.add_argument("--auto-min-start-ps", type=float, help="Required in automatic mode: physically motivated lower fit lag.")
    parser.add_argument("--auto-min-points", type=int, default=20)
    parser.add_argument("--auto-min-lag-ratio", type=float, default=3.0)
    parser.add_argument("--auto-min-span-fraction", type=float, default=0.25)
    fit_mode.add_argument("--fit-ps", nargs=2, type=float, metavar=("FIRST", "LAST"),
                        help="Fit D in this interval; report R-squared, residual RMSE and fit parameters.")
    parser.add_argument("--diffusive-slope-tolerance", type=float, default=0.1,
                        help="Require global/local log-log slopes within 1 +/- this tolerance (default 0.1).")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not np.isfinite(args.diffusive_slope_tolerance) or not 0 < args.diffusive_slope_tolerance < 1:
        parser.error("--diffusive-slope-tolerance must be finite and between 0 and 1")
    if args.fit_ps and (not np.isfinite(args.fit_ps).all() or not 0 < args.fit_ps[0] < args.fit_ps[1]):
        parser.error("--fit-ps requires finite, increasing positive boundaries")

    if args.auto_min_points < 9 or not np.isfinite(args.auto_min_lag_ratio) or args.auto_min_lag_ratio <= 1 or not np.isfinite(args.auto_min_span_fraction) or not 0 < args.auto_min_span_fraction <= 1:
        parser.error("Automatic fit limits require >=9 points, lag ratio >1, and span fraction in (0,1]")
    if args.auto_fit and (args.auto_min_start_ps is None or not np.isfinite(args.auto_min_start_ps) or args.auto_min_start_ps <= 0):
        parser.error("--auto-fit requires a finite positive --auto-min-start-ps")
    provenance = {"schema_version": 1, "started_utc": datetime.now(timezone.utc).isoformat(),
                  "argv": sys.argv, "python": platform.python_version(), "numpy": np.__version__,
                  "mdanalysis": mda.__version__, "source": file_identity(__file__),
                  "inputs": {name: file_identity(getattr(args, name)) for name in ("topology", "trajectory")},
                  "options": {key: str(value) if isinstance(value, Path) else value for key, value in vars(args).items()}}
    universe = mda.Universe(args.topology, args.trajectory)
    estimates = []
    fits = []
    args.output.mkdir(parents=True)
    with (args.output / "msd.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("block", "lag_ps", "origins_per_atom", "msd_angstrom2"))
        for index, lags, origins, values, discarded in block_msds(
                universe, args.selection, args.block_ps, args.max_lag_ps, args.axes, not args.already_unwrapped):
            writer.writerows(zip([index] * len(lags), lags, origins, values))
            if args.fit_ps or args.auto_fit:
                diagnostics = (automatic_diffusion_fit(lags, values, args.axes, args.diffusive_slope_tolerance,
                               args.auto_min_points, args.auto_min_lag_ratio, args.auto_min_span_fraction, min_start_ps=args.auto_min_start_ps)
                               if args.auto_fit else checked_diffusion_fit(lags, values, args.axes, args.fit_ps,
                                                                          args.diffusive_slope_tolerance))
                fit = {"block": index, **diagnostics}
                fits.append(fit)
                estimates.append(fit["D_angstrom2_per_ps"])
                if fit["D_angstrom2_per_ps"] is None:
                    print(f"Block {index}: no diffusive regime identified in requested window; "
                          f"D withheld. {fit['regime_reason']}", file=sys.stderr)
                else:
                    print(f"Block {index}: apparent D={fit['D_angstrom2_per_ps']:.6g} Å²/ps "
                          f"({fit['D_cm2_per_s']:.6g} cm²/s); R²={fit['r_squared']:.6g}; "
                          f"residual RMSE={fit['rmse_angstrom2']:.6g} Å²; "
                          f"{fit['n_fit_points']} points over {fit['fit_start_ps']:.6g}–{fit['fit_stop_ps']:.6g} ps")
                if args.auto_fit and fit["longer_window_rejected"]:
                    longest = fit["longest_candidate"]
                    print(f"Block {index}: longer candidate {longest['fit_start_ps']:.6g}–"
                          f"{longest['fit_stop_ps']:.6g} ps failed: {longest['regime_reason']}", file=sys.stderr)
    summary = {"topology": args.topology, "trajectory": args.trajectory, "selection": args.selection,
               "mdanalysis_version": mda.__version__, "dt_ps": float(universe.trajectory.dt),
               "axes": args.axes, "unwrap": not args.already_unwrapped, "blocks": index,
               "block_ps": args.block_ps, "max_lag_ps": float(lags[-1]), "discarded_final_frames": discarded,
               "fit_ps": args.fit_ps, "block_D_angstrom2_per_ps": estimates, "block_fits": fits}
    if fits:
        rejected = sum(value is None for value in estimates)
        summary["diffusive_slope_tolerance"] = args.diffusive_slope_tolerance
        summary["rejected_fit_blocks"] = [fit["block"] for fit in fits if fit["D_angstrom2_per_ps"] is None]
        # Do not silently average only the accepted blocks of a heterogeneous record.
        summary["mean_D_cm2_per_s"] = float(np.mean(estimates) * 1e-4) if not rejected else None
        summary["fit_quality_note"] = ("The log-log screen is a configurable diagnostic, not proof of diffusion. "
                                       "A failed screen withholds D only for the requested window. "
                                       "R-squared and RMSE do not account for MSD covariance; D uncertainty is not estimated.")
        with (args.output / "diffusion_fits.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(fits[0]))
            writer.writeheader()
            writer.writerows({key: json.dumps(value) if isinstance(value, (list, dict)) else value
                              for key, value in fit.items()} for fit in fits)
        if not rejected:
            print(f"Mean D across {len(estimates)} blocks: {summary['mean_D_cm2_per_s']:.6g} cm²/s")
    provenance["finished_utc"] = datetime.now(timezone.utc).isoformat()
    provenance["outputs"] = {name: file_identity(args.output / name) for name in ("msd.csv", "diffusion_fits.csv") if (args.output / name).exists()}
    summary["provenance"] = provenance
    summary["auto_fit"] = args.auto_fit
    summary["coordinate_precision_note"] = ("Block buffer and FFT arithmetic use float64. Reader/unwrapping coordinates may already be float32; lost input precision cannot be restored.")
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    if fits and summary["rejected_fit_blocks"]:
        raise SystemExit("error: diffusive-regime screening failed for block(s) "
                         + ", ".join(map(str, summary["rejected_fit_blocks"]))
                         + "; MSD and diagnostics saved; rejected D values and the overall mean are withheld")



if __name__ == "__main__":
    main()
