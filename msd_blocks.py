"""Numerical MSD routines used by the editable analyze_msd.py tutorial script.

Every saved frame is used at the trajectory sampling interval; no resampling is performed.
"""

import math
import hashlib
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.transformations.nojump import NoJump


def frame_count(time_ps, dt_ps):
    """Convert a duration or lag to an exact number of frame intervals."""
    if not math.isfinite(time_ps) or time_ps < 0:
        raise ValueError("Times must be finite and nonnegative")
    frames = round(time_ps / dt_ps)
    # Timestamp-rounding allowance must never grow to a substantial frame fraction.
    tolerance = min(dt_ps / 10, max(1e-8, abs(time_ps) * 2e-6))
    if not math.isclose(frames * dt_ps, time_ps, rel_tol=0, abs_tol=tolerance):
        raise ValueError(f"{time_ps:g} ps is not a multiple of the frame interval ({dt_ps:g} ps)")
    return frames


ORIGIN_MODES = ("fixed", "all")


def origin_counts(n_frames, last_lag, origin_mode="fixed"):
    """Time origins per atom at lags 0..last_lag: K=N-L for fixed, N-lag for all."""
    if origin_mode not in ORIGIN_MODES:
        raise ValueError(f"Origin mode must be one of {', '.join(ORIGIN_MODES)}")
    lag = np.arange(last_lag + 1)
    return np.full_like(lag, n_frames - last_lag) if origin_mode == "fixed" else n_frames - lag


def origin_msd(coords, last_lag, axes, origin_mode="fixed"):
    """Average squared displacements over the first origin_counts(...) frames at each lag."""
    n_frames = len(coords)
    lag = np.arange(last_lag + 1)
    origins = origin_counts(n_frames, last_lag, origin_mode)
    fft_length = 1 << (2 * n_frames - 2).bit_length()
    squared_displacements = np.zeros(len(lag))
    for axis in axes:
        positions = coords[:, :, "xyz".index(axis)].astype(np.float64)
        positions -= positions[0].copy()
        squared = np.sum(positions**2, axis=1)
        prefix = np.concatenate(([0.0], np.cumsum(squared)))
        # Zero padding keeps starts whose endpoint would pass the last frame out of the sum.
        start = np.fft.rfft(positions[:origins[0]], n=fft_length, axis=0)
        end = np.fft.rfft(positions, n=fft_length, axis=0)
        correlation = np.fft.irfft(np.sum(start.conj() * end, axis=1), n=fft_length)
        squared_displacements += (prefix[origins] + prefix[lag + origins]
                                  - prefix[lag] - 2 * correlation[lag])
    squared_displacements[0] = 0
    return np.maximum(squared_displacements, 0) / (origins * coords.shape[1])


def fixed_origin_msd(coords, last_lag, axes):
    """Average squared displacements over the same N-L origins, which support every lag."""
    return origin_msd(coords, last_lag, axes, "fixed")


def analysis_plan(n_frames, dt, block_ps=None, max_lag_ps=None):
    """Return frames per block, maximum lag in frames, number of blocks and discarded frames.

    Without block_ps the whole record is one block and no frame is discarded.
    The default lag is floor(N/2); explicit requests can reach N-1 frames.
    """
    if not math.isfinite(dt) or dt <= 0:
        raise ValueError("The trajectory must define a positive frame interval")
    record = "trajectory" if block_ps is None else "block"
    n = n_frames if block_ps is None else frame_count(block_ps, dt)
    if n < 2:
        raise ValueError(f"The {record} must contain at least two frames")
    cap = n - 1
    last_lag = n // 2 if max_lag_ps is None else frame_count(max_lag_ps, dt)
    if not 1 <= last_lag <= cap:
        raise ValueError(f"Expected a positive maximum lag no longer than the recorded {record} span: "
                         f"at most {cap * dt:.9g} ps ({cap} of {n} frames)")
    blocks, discarded = divmod(n_frames, n)
    if blocks == 0:
        raise ValueError("Trajectory has no complete block")
    return n, last_lag, blocks, discarded


def block_msds(universe, selection, block_ps=None, max_lag_ps=None, axes="xyz", unwrap=True,
               origin_mode="fixed"):
    """Yield block number, lags, origin counts, MSD and discarded frames for each block.

    The whole trajectory is a single block unless block_ps is given. Blocks do not overlap,
    and an incomplete final block is discarded.
    """
    atoms = universe.select_atoms(selection)
    if not len(atoms):
        raise ValueError(f"Empty atom selection: {selection}")
    dt = float(universe.trajectory.dt)
    n, last_lag, blocks, discarded = analysis_plan(len(universe.trajectory), dt, block_ps, max_lag_ps)
    frame_times = np.arange(last_lag + 1) * dt
    origins = origin_counts(n, last_lag, origin_mode)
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
        values = origin_msd(coords, last_lag, axes, origin_mode)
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


def file_identity(path):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest.hexdigest()}


