"""All-origin counts fall with lag, even when stopped at half; a fixed origin set equalises them."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

from msd_blocks import fixed_origin_msd

ROOT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('run_tutorial', ROOT / 'preprint/run_tutorial.py')
tutorial = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tutorial)
FILES = {'water': ROOT / 'examples/tip3p_1ns/sampling_results/msd_comparison.csv',
         'ethanol': ROOT / 'examples/ethanol_water_1ns/sampling_results/msd_comparison.csv'}


def direct(x, lag, origins):
    return np.mean(np.sum((x[lag:lag + origins] - x[:origins])**2, axis=2))


@pytest.mark.parametrize('frames', [40, 41])  # even and odd records
def test_direct_sums_with_explicit_origins(frames):
    x = np.random.default_rng(7).normal(size=(frames, 5, 3)).cumsum(axis=0)
    last = frames // 2
    k = frames - last
    fixed = fixed_origin_msd(x, last, 'xyz')
    assert len(fixed) == last + 1
    for lag in range(last + 1):
        assert fixed[lag] == pytest.approx(direct(x, lag, k), abs=1e-9)
    # The last fixed origin still reaches lag L; one more origin would run off the record.
    assert (k - 1) + last == frames - 1
    assert fixed[last] == pytest.approx(direct(x, last, frames - last), abs=1e-9)
    # At a shorter lag the all-origin average uses more displacements and generally differs.
    assert abs(fixed[3] - direct(x, 3, frames - 3)) > 1e-6


@pytest.mark.parametrize('name, frames, last, origins', [('water', 10000, 5000, 5000), ('ethanol', 10001, 5000, 5001)])
def test_saved_curves_have_the_stated_origin_sets(name, frames, last, origins):
    result = tutorial.origin_sets(np.genfromtxt(FILES[name], delimiter=',', names=True))
    assert (result['frames_N'], result['maximum_lag_frames_L'], result['fixed_origins_K']) == (frames, last, origins)
    assert result['cropped_minus_full_max_abs_angstrom2'] == 0
    assert abs(result['fixed_minus_all_at_L_angstrom2']) < 1e-7


@pytest.mark.parametrize('column', ['all_half_msd_angstrom2', 'fixed_origins_per_atom', 'all_origins_per_atom'])
def test_inconsistent_origin_sets_are_rejected(column):
    data = np.genfromtxt(FILES['ethanol'], delimiter=',', names=True)
    data[column][100] += 1
    with pytest.raises(ValueError):
        tutorial.origin_sets(data)
