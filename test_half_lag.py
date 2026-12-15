"""Checks for the water/ethanol half-lag example."""
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('half_lag', ROOT / 'examples/half_lag_comparison.py')
half_lag = importlib.util.module_from_spec(spec)
spec.loader.exec_module(half_lag)


def test_fft_matches_direct_sums_up_to_the_last_lag():
    x = np.random.default_rng(3).normal(size=(41, 4, 3)).cumsum(axis=0) + 50
    values = half_lag.msd_per_molecule(x)
    assert len(values) == 41
    for k in range(41):
        np.testing.assert_allclose(values[k], np.mean(np.sum((x[k:] - x[:41 - k])**2, axis=2), axis=0), atol=1e-9)


def test_saved_summary_follows_from_saved_curves():
    saved = json.loads((half_lag.SAVED / 'summary.json').read_text())
    fresh = half_lag.summarise(half_lag.SAVED)
    assert fresh['curve_sha256'] == saved['curve_sha256']
    for key in ('noise_by_lag', 'fits', 'ethanol_runs_fit_20_500ps'):
        for new, old in zip(fresh[key], saved[key], strict=True):
            for field, value in old.items():
                assert new[field] == (pytest.approx(value) if isinstance(value, (float, list)) else value)
    last = [row for row in saved['noise_by_lag'] if row['origins'] == 1]
    assert [row['system'] for row in last] == ['water', 'ethanol']


@pytest.mark.parametrize('name', ['water', 'ethanol'])
def test_curves_match_mdanalysis_reference(name):
    reference = ROOT / 'examples' / half_lag.SYSTEMS[name]['folder'] / 'sampling_results/msd_comparison.csv'
    msd = np.genfromtxt(reference, delimiter=',', names=True)['all_full_msd_angstrom2']
    np.testing.assert_allclose(half_lag.load(half_lag.SAVED, name)[:, 2], msd, atol=2e-6)


def test_drawn_ethanol_curve_is_run_one():
    runs = np.loadtxt(ROOT / 'examples/ethanol_water_1ns/replica_check.csv', delimiter=',', skiprows=1)
    np.testing.assert_allclose(half_lag.load(half_lag.SAVED, 'ethanol')[::10, 2], runs[:, 1], atol=1e-3)


def test_shipped_ethanol_trajectory_reproduces_saved_curve():
    fresh = half_lag.calculate(half_lag.SYSTEMS['ethanol'])
    np.testing.assert_allclose(fresh, half_lag.load(half_lag.SAVED, 'ethanol'), atol=1e-4)


def test_saved_route_redraws(tmp_path, monkeypatch):
    monkeypatch.setattr(half_lag, 'OUTPUT_DIR', tmp_path / 'new')
    half_lag.main()
    assert (tmp_path / 'new/half_lag_comparison.pdf').is_file()
