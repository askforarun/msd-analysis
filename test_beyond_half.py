"""Checks for the beyond-half teaching example; no trajectory is needed."""
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pytest

FOLDER = Path(__file__).resolve().parent / "examples" / "tip3p_1ns"
SAVED = FOLDER / "beyond_half_results"
spec = importlib.util.spec_from_file_location("beyond_half", FOLDER / "beyond_half.py")
beyond_half = importlib.util.module_from_spec(spec)
spec.loader.exec_module(beyond_half)


def test_per_particle_fft_matches_direct_sums_at_every_lag():
    coords = np.random.default_rng(3).normal(size=(41, 4, 3)).cumsum(axis=0) + 50
    measured = beyond_half.all_origin_msd_per_particle(coords)
    for lag in range(len(coords)):
        step = coords[lag:] - coords[:len(coords) - lag]
        np.testing.assert_allclose(measured[lag], np.mean(np.sum(step**2, axis=2), axis=0), atol=1e-9)


def test_groups_use_every_particle_once():
    groups = beyond_half.random_groups(520, 10, np.random.default_rng(0))
    assert [len(g) for g in groups] == [52] * 10
    assert sorted(np.concatenate(groups)) == list(range(520))


def test_apparent_diffusion_units_and_offset():
    lags = np.arange(0., 200.)
    curves = np.stack([6 * 0.4 * lags + 3, 6 * 0.5 * lags], axis=1)  # D in Å²/ps
    np.testing.assert_allclose(beyond_half.apparent_diffusion(lags, curves, (20, 100)), [4., 5.])


def test_saved_summary_follows_from_saved_curves():
    saved = json.loads((SAVED / "summary.json").read_text())
    _, curves, _, table, fits = beyond_half.summarise(SAVED)
    assert curves.shape[1] == 10
    assert table == saved["spread_by_lag"]
    for fit, expected in zip(fits, saved["fits_by_window"]):
        assert fit["sd"] == pytest.approx(expected["sd"], rel=1e-9)
    assert saved["script_sha256"] == beyond_half.sha256(FOLDER / "beyond_half.py")


def test_saved_route_redraws_and_rejects_altered_curves(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["x", "--from-saved", str(SAVED), "--output", str(tmp_path / "ok")])
    beyond_half.main()
    assert (tmp_path / "ok" / "beyond_half.pdf").is_file()
    with (tmp_path / "ok" / "group_msd.csv").open("a") as stream:
        stream.write("\n")
    monkeypatch.setattr(sys, "argv", ["x", "--from-saved", str(tmp_path / "ok"), "--output", str(tmp_path / "bad")])
    with pytest.raises(ValueError, match="recorded hash"):
        beyond_half.main()
