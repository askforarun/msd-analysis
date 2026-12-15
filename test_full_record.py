"""Full-record default, configurable lag range and origin modes."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from msd_blocks import analysis_plan, block_msds, fixed_origin_msd, origin_counts, origin_msd

DT = 0.1


def walk(frames, atoms=4, seed=11):
    return np.random.default_rng(seed).normal(0, 0.3, (frames, atoms, 3)).cumsum(axis=0) + 50


def universe_of(x):
    universe = mda.Universe.empty(x.shape[1])
    universe.load_new(x.copy(), format=MemoryReader, dt=DT)
    return universe


def direct(x, lag, origins, axes=(0, 1, 2)):
    moved = x[lag:lag + origins][:, :, axes] - x[:origins][:, :, axes]
    return np.mean(np.sum(moved**2, axis=2))


@pytest.mark.parametrize("frames, last, fixed", [(1000, 500, 500), (40, 20, 20), (41, 20, 21), (2, 1, 1), (3, 1, 2)])
def test_default_uses_every_frame_and_half_the_record(frames, last, fixed):
    assert analysis_plan(frames, DT) == (frames, last, 1, 0)
    np.testing.assert_array_equal(origin_counts(frames, last), np.full(last + 1, fixed))
    every = origin_counts(frames, last, "all")
    assert (every[0], every[-1]) == (frames, frames - last)
    assert np.all(np.diff(every) == -1)
    assert every.min() >= frames / 2  # the safeguard: no lag has fewer than half the frames


@pytest.mark.parametrize("mode", ["fixed", "all"])
@pytest.mark.parametrize("frames", [40, 41])
@pytest.mark.parametrize("axes", ["xyz", "xy", "z"])
def test_both_modes_match_direct_displacements(mode, frames, axes):
    x = walk(frames).astype(np.float32).astype(float)  # MDAnalysis positions are float32
    columns = ["xyz".index(axis) for axis in axes]
    (block, lags, origins, values, discarded), = block_msds(universe_of(x), "all", axes=axes, unwrap=False,
                                                            origin_mode=mode)
    last = frames // 2
    assert (block, discarded, len(values)) == (1, 0, last + 1)
    np.testing.assert_allclose(lags, np.arange(last + 1) * DT)
    for lag in range(last + 1):
        expected = frames - last if mode == "fixed" else frames - lag
        assert origins[lag] == expected
        assert values[lag] == pytest.approx(direct(x, lag, expected, columns), abs=1e-9)


def test_last_frame_of_an_odd_record_is_used():
    x = walk(41)
    moved = x.copy()
    moved[-1] += 5
    for mode in ("fixed", "all"):
        before, after = (next(block_msds(universe_of(y), "all", unwrap=False, origin_mode=mode))[3] for y in (x, moved))
        assert after[-1] != pytest.approx(before[-1])


@pytest.mark.parametrize("last", [20, 7])
def test_modes_agree_only_where_their_origins_are_identical(last):
    x = walk(41)
    fixed, every = (origin_msd(x, last, "xyz", mode) for mode in ("fixed", "all"))
    assert fixed[last] == pytest.approx(every[last], rel=1e-12)
    assert np.max(np.abs(fixed[1:last] - every[1:last])) > 1e-6
    np.testing.assert_array_equal(fixed, fixed_origin_msd(x, last, "xyz"))


def test_shorter_and_full_span_lags_accepted_beyond_span_rejected():
    assert analysis_plan(41, DT, max_lag_ps=0.7) == (41, 7, 1, 0)
    assert origin_counts(41, 7)[0] == 34  # a shorter maximum lag leaves more fixed origins
    assert analysis_plan(41, DT, max_lag_ps=2.0)[1] == 20
    assert analysis_plan(41, DT, max_lag_ps=2.1)[1] == 21
    assert analysis_plan(41, DT, max_lag_ps=4.0)[1] == 40
    for bad in (4.1, 5.0, 0, -1, 0.75, float("nan")):
        with pytest.raises(ValueError):
            analysis_plan(41, DT, max_lag_ps=bad)
    assert analysis_plan(41, DT, block_ps=1, max_lag_ps=0.6)[1] == 6
    with pytest.raises(ValueError, match="recorded block span"):
        analysis_plan(41, DT, block_ps=1, max_lag_ps=1.0)
    with pytest.raises(ValueError, match="two frames"):
        analysis_plan(1, DT)
    with pytest.raises(ValueError, match="Origin mode"):
        origin_counts(10, 5, "some")


