"""Numerical fitting routines used by analyze_msd.py and fit_msd.py.

Only NumPy is required. User settings and file loading live in the two scripts.
"""
import math
import numpy as np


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
    # Reader timestamps can put a nominal endpoint (e.g. 500 ps) just below it.
    # Permit only sub-frame rounding; never extend the data or extrapolate a fit.
    dt = float(np.min(np.diff(lags))) if len(lags) > 1 else 0.0
    endpoint_tolerance = min(dt / 10, max(1e-8, dt * 1e-3, abs(lags[-1]) * 2e-6))
    if fit_range[1] > lags[-1] + endpoint_tolerance:
        raise ValueError(f"Fit window ends beyond the maximum lag ({lags[-1]:.9g} ps)")
    if not 0 < fit_range[0] < fit_range[1] or selected.sum() < 3:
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
    """Return an unchecked slope-derived D in Å²/ps; the scripts use checked_diffusion_fit."""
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


def automatic_diffusion_fit(lags, msd, axes="xyz", slope_tolerance=0.1, *, min_start_ps=None):
    """Screen consecutive halved-lag segments; prefer most segments, then later start.

    Segment boundaries are built from the maximum saved lag independently of the
    optional minimum. Every segment and full-run check must pass. Descriptive only.
    """
    x, y = np.asarray(lags, dtype=float), np.asarray(msd, dtype=float)
    if (x.ndim != 1 or y.shape != x.shape or len(x) < 2 or
            not np.isfinite(x).all() or not np.isfinite(y).all() or
            np.any(np.diff(x) <= 0) or x[0] < 0):
        raise ValueError("Automatic fitting requires finite matching arrays and increasing nonnegative lags")
    if not np.isfinite(slope_tolerance) or not 0 < slope_tolerance < 1:
        raise ValueError("slope_tolerance must be in (0, 1)")
    if min_start_ps is not None and (not np.isfinite(min_start_ps) or min_start_ps < 0):
        raise ValueError("min_start_ps must be finite and nonnegative, or None")

    # Build high-to-low, snapping half-lags to saved points. At a numerical tie,
    # choose the earlier point; the epsilon allowance only resolves float roundoff.
    segments = []
    j = len(x) - 1
    while j > 0:
        target = x[j] / 2
        upper = int(np.searchsorted(x[:j], target))
        if upper == 0:
            lower = 0
        elif upper == j:
            lower = j - 1
        else:
            left, right = target - x[upper - 1], x[upper] - target
            tie_atol = 8 * np.finfo(float).eps * max(abs(target), abs(x[upper]))
            lower = upper - 1 if left <= right + tie_atol else upper
        if x[lower] <= 0:
            stop_reason = "Next lower boundary is not positive"
            break
        if j - lower + 1 < 5:
            stop_reason = "Next segment would contain fewer than five points"
            break
        values = y[lower:j + 1]
        slope = (float(np.polyfit(np.log(x[lower:j + 1]), np.log(values), 1)[0])
                 if np.all(values > 0) else None)
        passes = bool(slope is not None and np.isfinite(slope) and
                      abs(slope - 1) <= slope_tolerance + 1e-12)
        eligible = min_start_ps is None or x[lower] >= min_start_ps
        segments.append({"start_index": lower, "stop_index": j,
                         "start_ps": float(x[lower]), "stop_ps": float(x[j]),
                         "n_points": j - lower + 1, "loglog_slope": slope,
                         "passes_slope_screen": passes, "eligible": bool(eligible),
                         "reason": ("Positive MSD required" if slope is None else
                                    "Slope within tolerance" if passes else "Slope outside tolerance")})
        j = lower
    else:
        stop_reason = "No earlier saved boundary"
    segments.reverse()
    for segment_id, segment in enumerate(segments):
        segment["segment_id"] = segment_id
    eligible = [s for s in segments if s["eligible"]]
    candidates = []
    for a in range(len(eligible)):
        for b in range(a + 2, len(eligible)):
            run = eligible[a:b + 1]
            fit = checked_diffusion_fit(x, y, axes, (run[0]["start_ps"], run[-1]["stop_ps"]), slope_tolerance)
            segment_pass = all(s["passes_slope_screen"] for s in run)
            if not segment_pass:
                failed = [s["segment_id"] for s in run if not s["passes_slope_screen"]]
                full_reason = fit["regime_reason"]
                fit["D_angstrom2_per_ps"] = fit["D_cm2_per_s"] = None
                fit["regime_status"] = "not_identified_in_requested_window"
                fit["regime_reason"] = f"Segment slope screen failed for segment(s) {failed}; full-run check: {full_reason}"
            candidates.append({"candidate_id": len(candidates), "segment_ids": [s["segment_id"] for s in run],
                               "n_segments": len(run), "segment_slopes_pass": segment_pass, **fit})
    accepted = [c for c in candidates if c["D_angstrom2_per_ps"] is not None]
    chosen = min(accepted, key=lambda c: (-c["n_segments"], -c["fit_start_ps"])) if accepted else None
    positive = np.flatnonzero((x > 0) & (x >= (min_start_ps or 0)))
    result = dict(chosen) if chosen else checked_diffusion_fit(
        x, y, axes, (float(x[positive[0]]) if len(positive) else 1., float(x[-1])), slope_tolerance)
    if chosen is None:
        result["D_angstrom2_per_ps"] = result["D_cm2_per_s"] = None
        result["regime_status"] = "no_qualifying_automatic_window"
        result["regime_reason"] = "No run of at least three eligible segments passed every segment and full-run screen"
        for key in ("fit_start_ps", "fit_stop_ps", "slope_angstrom2_per_ps", "intercept_angstrom2",
                    "r_squared", "rmse_angstrom2", "loglog_slope"):
            result[key] = None
        result["n_fit_points"] = 0
        result["local_loglog_slopes"] = []
        result["local_window_bounds_ps"] = []
    result.pop("candidate_id", None)
    earliest = bool(chosen and chosen["segment_ids"][0] == eligible[0]["segment_id"])
    selection_reason = ("Most consecutive passing segments; later start breaks ties; R-squared is not used"
                        if chosen else "No qualifying run; D withheld")
    result["start_is_earliest_testable"] = earliest
    result["automatic_selection"] = {
        "algorithm": "halved_lag_segment_runs_v1", "min_start_ps": min_start_ps,
        "min_segment_points": 5, "min_segments_per_candidate": 3,
        "slope_tolerance": float(slope_tolerance), "slope_boundary_atol": 1e-12,
        "boundary_tie_rule": "earlier saved lag; allowance 8*float64_epsilon*max(abs(target),abs(upper_lag))",
        "segment_build_stop_reason": stop_reason, "segments": segments,
        "ranking": "most segments, then later start; R-squared is not a selection score",
        "selection_reason": selection_reason, "start_is_earliest_testable": earliest,
        "earliest_testable_start_ps": eligible[0]["start_ps"] if eligible else None,
        "selected_candidate_id": chosen["candidate_id"] if chosen else None,
        "candidate_count": len(candidates), "accepted_candidate_count": len(accepted),
        "candidates": candidates}
    result["interpretation"] = "apparent diffusion coefficient over the selected window; not certification of diffusion"
    result["analysis_status"] = "candidate_identified" if chosen else "inconclusive"
    result["qualifying_window_D_range_cm2_per_s"] = ([min(c["D_cm2_per_s"] for c in accepted),
                                                     max(c["D_cm2_per_s"] for c in accepted)] if accepted else None)
    longest = min(candidates, key=lambda c: (-(c["fit_stop_ps"] - c["fit_start_ps"]), -c["fit_start_ps"])) if candidates else None
    result["longest_candidate"] = dict(longest) if longest else None
    result["longer_window_rejected"] = bool(chosen and longest and longest["D_cm2_per_s"] is None and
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


def analyze_independent_replicas(lags, replica_msds, *, min_start_ps=None, axes="xyz",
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


