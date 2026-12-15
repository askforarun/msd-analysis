import MDAnalysis as mda
import numpy as np
import pytest
from MDAnalysis.coordinates.memory import MemoryReader

from msd_blocks import block_msds
from msd_fitting import fit_diffusion


def test_max_lag_cannot_exceed_the_recorded_span():
    universe = mda.Universe.empty(2)
    universe.load_new(np.zeros((10, 2, 3)), format=MemoryReader, dt=0.1)
    with pytest.raises(ValueError, match="recorded block span"):
        next(block_msds(universe, "all", 1, 1, unwrap=False))


def test_fft_matches_direct_displacements_with_wrapping_and_blocks():
    coordinates = np.cumsum(np.random.default_rng(5).normal(0, 0.3, (25, 3, 3)), axis=0) + 1.9
    wrapped = (coordinates % 2).astype(np.float32)
    universe = mda.Universe.empty(3)
    universe.load_new(wrapped, format=MemoryReader, dt=0.1, dimensions=[2, 2, 2, 90, 90, 90])
    results = list(block_msds(universe, "all", 1.2, 0.6, axes="xy"))
    assert len(results) == 2
    for index, lags, origins, values, discarded in results:
        reference = coordinates[(index - 1) * 12:index * 12, :, :2]
        direct = [0] + [np.mean(np.sum((reference[k:k + 6] - reference[:6]) ** 2, axis=2)) for k in range(1, 7)]
        np.testing.assert_allclose(values, direct, atol=1e-6)
        np.testing.assert_array_equal(origins, np.full(7, 6))
        assert discarded == 1
        np.testing.assert_allclose(lags, np.arange(7) / 10)


def test_diffusion_fit_uses_number_of_axes():
    times = np.arange(11.0)
    assert np.isclose(fit_diffusion(times, 12 * times + 7, "xyz", (2, 8)), 2)


def test_gro_xtc_float32_clock_and_msd(tmp_path):
    coordinates = np.cumsum(np.random.default_rng(6).normal(0, 0.2, (100, 2, 3)), axis=0) + 9.9
    universe = mda.Universe.empty(2)
    universe.load_new((coordinates % 10).astype(np.float32), format=MemoryReader,
                      dt=0.1, dimensions=[10, 10, 10, 90, 90, 90])
    gro, xtc = tmp_path / "topology.gro", tmp_path / "trajectory.xtc"
    universe.atoms.write(str(gro))
    with mda.Writer(str(xtc), 2) as writer:
        for _ in universe.trajectory:
            writer.write(universe.atoms)
    gromacs = mda.Universe(str(gro), str(xtc))
    _, _, origins, msd, _ = next(block_msds(gromacs, "all", 10, 5))
    direct = np.mean(np.sum((coordinates[50:] - coordinates[:-50]) ** 2, axis=2))
    assert origins[-1] == 50
    np.testing.assert_allclose(msd[-1], direct, rtol=1e-5)


def test_diffusion_diagnostics_report_exact_line_and_units():
    from msd_fitting import fit_diffusion_diagnostics
    times = np.arange(11.)
    fit = fit_diffusion_diagnostics(times, 12 * times + 7, "xyz", (2, 8))
    assert fit["D_angstrom2_per_ps"] == pytest.approx(2)
    assert fit["D_cm2_per_s"] == pytest.approx(2e-4)
    assert fit["slope_angstrom2_per_ps"] == pytest.approx(12)
    assert fit["intercept_angstrom2"] == pytest.approx(7)
    assert fit["r_squared"] == pytest.approx(1)
    assert fit["rmse_angstrom2"] < 1e-12
    assert fit["n_fit_points"] == 7
    assert (fit["fit_start_ps"], fit["fit_stop_ps"]) == (2, 8)


def test_diffusion_diagnostics_match_hand_calculated_residuals():
    from msd_fitting import fit_diffusion_diagnostics
    times = np.arange(1., 6.)
    # Residuals sum to zero and are orthogonal to times, so the fitted line is 2*t+3.
    msd = 2 * times + 3 + np.array([1, -2, 2, -2, 1])
    fit = fit_diffusion_diagnostics(times, msd, "x", (1, 5))
    assert fit["D_angstrom2_per_ps"] == pytest.approx(1)
    assert fit["intercept_angstrom2"] == pytest.approx(3)
    assert fit["r_squared"] == pytest.approx(20 / 27)
    assert fit["rmse_angstrom2"] == pytest.approx(np.sqrt(14 / 5))


@pytest.mark.parametrize("msd,axes,window", [
    ([0, 1, np.nan, 3], "x", (1, 3)),
    ([1, 1, 1, 1], "x", (1, 3)),
    ([4, 3, 2, 1], "x", (1, 3)),
    ([0, 1, 2, 3], "xx", (1, 3)),
    ([0, 1, 2, 3], "", (1, 3)),
    ([0, 1, 2, 3], "x", (1, np.inf)),
    ([0, 1, 2, 3], "x", (2, 3)),
])
def test_diffusion_diagnostics_reject_invalid_fits(msd, axes, window):
    from msd_fitting import fit_diffusion_diagnostics
    with pytest.raises(ValueError):
        fit_diffusion_diagnostics(np.arange(4.), msd, axes, window)


@pytest.mark.parametrize("power,accepted", [(1., True), (.6, False), (2., False), (0., False)])
def test_regime_screen_distinguishes_power_laws(power, accepted):
    from msd_fitting import checked_diffusion_fit
    times = np.linspace(1, 100, 101)
    fit = checked_diffusion_fit(times, 6 * times ** power, "xyz", (1, 100))
    assert (fit["D_angstrom2_per_ps"] is not None) == accepted
    assert fit["loglog_slope"] == pytest.approx(power, abs=1e-12)
    if accepted:
        assert fit["D_angstrom2_per_ps"] == pytest.approx(1)
    else:
        assert fit["regime_status"] == "not_identified_in_requested_window"


def test_regime_screen_checks_local_behavior_and_minimum_points():
    from msd_fitting import assess_diffusive_regime
    times = np.linspace(1, 100, 101)
    # A global slope of exactly one can conceal a crossover in local slopes.
    log_t = np.log(times)
    trend = np.polyfit(log_t, log_t**2, 1)
    curved_residual = log_t**2 - np.polyval(trend, log_t)
    values = np.exp(log_t + .2 * curved_residual)
    report = assess_diffusive_regime(times, values, (1, 100))
    assert report["regime_status"] == "not_identified_in_requested_window"
    assert report["loglog_slope"] == pytest.approx(1)
    assert len(report["local_loglog_slopes"]) == 3
    assert any(abs(value - 1) > .1 for value in report["local_loglog_slopes"])
    short = assess_diffusive_regime(np.arange(1., 9.), np.arange(1., 9.), (1, 8))
    assert "nine" in short["regime_reason"]
    assert short["regime_status"] == "not_identified_in_requested_window"


def test_regime_tolerance_is_configurable_and_recorded():
    from msd_fitting import checked_diffusion_fit
    times = np.linspace(1, 100, 101)
    values = times ** .85
    assert checked_diffusion_fit(times, values, "x", (1, 100))["D_angstrom2_per_ps"] is None
    relaxed = checked_diffusion_fit(times, values, "x", (1, 100), .2)
    assert relaxed["D_angstrom2_per_ps"] is not None
    assert relaxed["loglog_slope_tolerance"] == .2


def test_automatic_most_segments_and_abstention():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(1025, dtype=float)
    good = automatic_diffusion_fit(t, 6*t)
    assert (good['fit_start_ps'], good['fit_stop_ps']) == (4, 1024)
    assert good['D_angstrom2_per_ps'] == pytest.approx(1)
    assert good['start_is_earliest_testable'] is True
    audit = good['automatic_selection']
    assert audit['algorithm'] == 'halved_lag_segment_runs_v1'
    assert audit['candidate_count'] > 1
    assert all(s['n_points'] >= 5 for s in audit['segments'])
    assert all(c['n_segments'] >= 3 for c in audit['candidates'])
    assert good['n_segments'] == len(audit['segments'])
    bad = automatic_diffusion_fit(t, t**0.5)
    assert bad['D_cm2_per_s'] is None
    assert bad['automatic_selection']['selected_candidate_id'] is None
    assert all(c['D_cm2_per_s'] is None for c in bad['automatic_selection']['candidates'])


def test_automatic_rejects_short_record_and_invalid_minimum():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(10, dtype=float)
    result = automatic_diffusion_fit(t, t)
    assert result['D_cm2_per_s'] is None
    assert result['automatic_selection']['candidate_count'] == 0
    assert result['start_is_earliest_testable'] is False
    for bound in (-1, float('nan'), float('inf')):
        with pytest.raises(ValueError, match='min_start_ps'):
            automatic_diffusion_fit(t, t, min_start_ps=bound)


def test_minimum_start_and_boundary_sensitivity():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(1001, dtype=float)
    fit = automatic_diffusion_fit(t, 6*t, min_start_ps=20)
    assert fit['fit_start_ps'] >= 20
    assert fit['boundary_sensitivity']['max_relative_change'] < 1e-12
    assert fit['qualifying_window_D_range_cm2_per_s'] == pytest.approx([1e-4, 1e-4])
    bad = automatic_diffusion_fit(t, t**0.6, min_start_ps=20)
    assert bad['analysis_status'] == 'inconclusive'
    assert bad['boundary_sensitivity'] is None


def test_common_replica_window_and_reproducible_bootstrap():
    from msd_fitting import analyze_independent_replicas
    t = np.arange(1001, dtype=float)
    curves = np.array([6*t, 12*t, 18*t])
    a = analyze_independent_replicas(t, curves, bootstrap_samples=4, seed=9)
    b = analyze_independent_replicas(t, curves, bootstrap_samples=4, seed=9)
    assert a == b
    assert len({(f['fit_start_ps'], f['fit_stop_ps']) for f in a['replica_fits_common_window']}) == 1
    assert a['bootstrap']['failed_selections'] == 0
    bad = analyze_independent_replicas(t, np.array([t**.6, t**.6]), bootstrap_samples=2)
    assert bad['bootstrap']['failed_selections'] == 2
    assert bad['bootstrap']['reported_conditional_percentiles_cm2_per_s'] is None


@pytest.mark.parametrize('power,accepted', [(0.9, True), (1.1, True), (0.8999, False), (1.1001, False)])
def test_closed_slope_boundary_roundoff(power, accepted):
    from msd_fitting import checked_diffusion_fit
    t = np.linspace(20, 100, 81)
    fit = checked_diffusion_fit(t, t**power, 'xyz', (20, 100))
    assert (fit['D_cm2_per_s'] is not None) == accepted
    assert fit['slope_boundary_atol'] == 1e-12


def test_offset_line_preserves_fit_but_withholds_screened_D():
    from msd_fitting import checked_diffusion_fit, fit_diffusion_diagnostics
    t = np.linspace(20, 100, 81)
    y = 3*t + 80
    raw = fit_diffusion_diagnostics(t, y, 'xyz', (20, 100))
    screened = checked_diffusion_fit(t, y, 'xyz', (20, 100))
    assert raw['D_angstrom2_per_ps'] == pytest.approx(.5)
    assert screened['r_squared'] == pytest.approx(1)
    assert screened['D_cm2_per_s'] is None
    assert screened['slope_angstrom2_per_ps'] == pytest.approx(3)


def test_plateau_surfaces_longest_rejected_candidate():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(501, dtype=float)
    y = 3*np.minimum(t, 180)
    fit = automatic_diffusion_fit(t, y, min_start_ps=None)
    assert fit['D_cm2_per_s'] is not None
    assert fit['longer_window_rejected']
    assert fit['longest_candidate']['fit_stop_ps'] == 500
    assert fit['longest_candidate']['D_cm2_per_s'] is None
    assert fit['fit_stop_ps'] < 500
    assert fit['boundary_sensitivity']['results']


@pytest.mark.parametrize('n,last,axes', [(9, 1, 'x'), (9, 4, 'xyz'), (10, 5, 'xy')])
def test_fft_edges_and_precision(n, last, axes):
    from msd_blocks import fixed_origin_msd
    rng = np.random.default_rng(20261204)
    coords = np.cumsum(rng.normal(size=(n, 4, 3)), axis=0)
    directions = ['xyz'.index(a) for a in axes]
    k = n-last
    expected = np.array([np.mean(np.sum((coords[lag:lag+k, :, directions] - coords[:k, :, directions])**2, axis=-1)) for lag in range(last+1)])
    assert np.allclose(fixed_origin_msd(coords, last, axes), expected, rtol=1e-12, atol=1e-12)
    # Translation in float64 preserves the displacement; float32 input loses bits.
    translated = coords + 1e7
    double = fixed_origin_msd(translated, last, axes)
    single = fixed_origin_msd(translated.astype(np.float32), last, axes)
    assert np.max(abs(double-expected)) < 1e-7
    assert np.max(abs(single-expected)) > 1e-3


def test_block_buffer_preserves_reader_double_precision():
    from types import SimpleNamespace
    from msd_blocks import block_msds
    coords = 1e7 + np.arange(10.)[:, None, None]*np.ones((1, 2, 3))*.01
    class Frames:
        dt = 1.
        def __len__(self): return len(coords)
        def __getitem__(self, key):
            def generate():
                for i in range(*key.indices(len(coords))):
                    atoms.positions = coords[i]
                    yield SimpleNamespace(time=float(i))
            return generate()
    atoms = SimpleNamespace(positions=None)
    class Atoms:
        def __len__(self): return 2
        @property
        def positions(self): return atoms.positions
    universe = SimpleNamespace(trajectory=Frames(), select_atoms=lambda _: Atoms())
    _, lags, _, values, _ = next(block_msds(universe, 'all', 10, unwrap=False))
    assert np.allclose(values, 3*(.01*lags)**2, atol=1e-9)


def test_replica_mean_cannot_hide_failed_replica():
    from msd_fitting import analyze_independent_replicas
    t = np.arange(201, dtype=float)
    curves = np.array([3*t]*30 + [3*t**.75])
    result = analyze_independent_replicas(t, curves, min_start_ps=20, bootstrap_samples=3, seed=20261204)
    assert result['selection_on_replica_mean']['D_cm2_per_s'] is not None
    assert result['rejected_replica_indices'] == [30]
    assert result['replica_fits_common_window'][30]['D_cm2_per_s'] is None
    assert result['bootstrap']['reported_conditional_percentiles_cm2_per_s'] is None


def test_bootstrap_failure_fraction_policy(monkeypatch):
    import msd_fitting
    t = np.arange(1001, dtype=float)
    original = msd_fitting.automatic_diffusion_fit
    base = original(t, 6*t, min_start_ps=20)
    calls = [0]
    def controlled(*args, **kwargs):
        calls[0] += 1
        if calls[0] == 2:
            return {**base, 'D_cm2_per_s': None, 'analysis_status': 'inconclusive'}
        return base
    monkeypatch.setattr(msd_fitting, 'automatic_diffusion_fit', controlled)
    for limit, reportable in ((.3, True), (.2, False)):
        calls[0] = 0
        result = msd_fitting.analyze_independent_replicas(t, np.array([6*t,6*t]), min_start_ps=20,
                     bootstrap_samples=4, max_bootstrap_failure_fraction=limit)
        report = result['bootstrap']
        assert report['failure_fraction'] == .25
        assert report['conditional_percentiles_2_5_97_5_cm2_per_s'] is not None
        assert (report['reported_conditional_percentiles_cm2_per_s'] is not None) == reportable


def test_gentle_crossover_can_pass_and_is_not_certified_diffusion():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(501, dtype=float)
    # A 5% reduction in slope is deliberately inside the descriptive screen.
    y = 3*t - .15*np.maximum(t-180, 0)
    fit = automatic_diffusion_fit(t, y, min_start_ps=20)
    assert fit['D_cm2_per_s'] is not None
    assert fit['fit_stop_ps'] == 500
    assert 'not certification' in fit['interpretation']
    assert fit['boundary_sensitivity']['max_relative_change'] > 0


def test_layer_conditioned_msd_distinguishes_reentry_from_continuous_survival():
    from msd_blocks import layer_conditioned_msd

    xy = np.array([[[0, 0], [0, 0]], [[1, 0], [0, 2]], [[2, 0], [0, 4]]])
    membership = np.array([[True, True], [False, True], [True, True]])
    rows = list(layer_conditioned_msd(xy, membership, np.array([0]), np.arange(3)))
    assert rows[-1] == (2, 2, 1, 0.5, 2.0, 8.0, 10.0, 0.0, 16.0, 16.0)
    assert rows[0][1:4] == (2, 2, 1.0)


def test_fit_accepts_rounded_endpoint_but_rejects_real_overrun():
    from msd_fitting import checked_diffusion_fit, fit_diffusion_diagnostics
    lags = np.arange(5001) * (499.99998 / 5000)
    msd = 2.7 * lags
    fit = checked_diffusion_fit(lags, msd, "xyz", (20, 500))
    assert fit["regime_status"] == "passes_diffusive_screen"
    assert fit["D_angstrom2_per_ps"] == pytest.approx(0.45)
    assert fit["fit_stop_ps"] == lags[-1]
    with pytest.raises(ValueError, match="beyond the maximum lag"):
        fit_diffusion_diagnostics(lags, msd, "xyz", (20, 500.01))
    rejected = checked_diffusion_fit(lags, msd, "xyz", (20, 500.01))
    assert rejected["D_cm2_per_s"] is None
    assert "beyond the maximum lag" in rejected["regime_reason"]


@pytest.mark.parametrize("nominal_stop", [500., 2500., 3000., 5000., 50000.])
def test_rounded_endpoint_tolerance_scales_to_long_records(nominal_stop):
    from msd_fitting import checked_diffusion_fit, fit_diffusion_diagnostics
    dt = 0.09999999629143953  # the worked water trajectory's stored spacing
    lags = np.arange(round(nominal_stop / 0.1) + 1) * dt
    fit = checked_diffusion_fit(lags, 2.7 * lags, "xyz", (20, nominal_stop))
    assert fit["D_angstrom2_per_ps"] == pytest.approx(0.45)
    assert fit["fit_stop_ps"] == lags[-1]
    with pytest.raises(ValueError, match="beyond the maximum lag"):
        fit_diffusion_diagnostics(lags, 2.7 * lags, "xyz", (20, nominal_stop + dt / 2))


def test_halved_search_excludes_ballistic_start_and_flags_found_boundary():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(4097, dtype=float)
    y = t*t / (1+t/10)
    fit = automatic_diffusion_fit(t, y)
    assert fit['D_cm2_per_s'] is not None
    assert fit['fit_start_ps'] > 10
    assert fit['start_is_earliest_testable'] is False
    assert all(s['passes_slope_screen'] for s in fit['automatic_selection']['segments']
               if s['segment_id'] in fit['segment_ids'])


def test_halved_optional_minimum_filters_segments_without_rebuilding():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(1025, dtype=float)
    base = automatic_diffusion_fit(t, t)
    bounded = automatic_diffusion_fit(t, t, min_start_ps=10)
    assert bounded['fit_start_ps'] == 16
    assert bounded['start_is_earliest_testable'] is True
    assert [(s['start_index'],s['stop_index']) for s in base['automatic_selection']['segments']] == [
           (s['start_index'],s['stop_index']) for s in bounded['automatic_selection']['segments']]
    assert all(s['eligible'] == (s['start_ps'] >= 10) for s in bounded['automatic_selection']['segments'])
    assert automatic_diffusion_fit(t, t, min_start_ps=300)['D_cm2_per_s'] is None
    assert automatic_diffusion_fit(t, t, min_start_ps=0)['fit_start_ps'] == base['fit_start_ps']


def test_halved_tie_prefers_later_run_despite_lower_r_squared(monkeypatch):
    import msd_fitting
    t = np.arange(1025, dtype=float)
    boundaries = np.array([4,8,16,32,64,128,256,512,1024])
    exponents = [1,1,1,.5,.5,1,1,1]
    values = np.ones(len(boundaries))
    for i,power in enumerate(exponents):
        values[i+1] = values[i] * (boundaries[i+1]/boundaries[i])**power
    y = np.zeros_like(t)
    y[1:] = np.exp(np.interp(np.log(t[1:]), np.log(boundaries), np.log(values)))
    original = msd_fitting.checked_diffusion_fit
    def diagnostic_with_lower_later_r2(*args, **kwargs):
        fit = original(*args, **kwargs)
        fit['r_squared'] = .01 if args[3][0] >= 128 else 1.
        return fit
    monkeypatch.setattr(msd_fitting, 'checked_diffusion_fit', diagnostic_with_lower_later_r2)
    fit = msd_fitting.automatic_diffusion_fit(t, y)
    assert (fit['fit_start_ps'],fit['fit_stop_ps'],fit['n_segments']) == (128,1024,3)
    assert fit['r_squared'] == .01


def test_halved_boundaries_choose_earlier_saved_lag_on_tie():
    from msd_fitting import automatic_diffusion_fit
    t = np.arange(5001, dtype=float) * 0.10000000149011612
    fit = automatic_diffusion_fit(t, t)
    segments = fit['automatic_selection']['segments']
    assert [(s['start_index'],s['stop_index']) for s in segments] == [
        (4,9),(9,19),(19,39),(39,78),(78,156),(156,312),(312,625),
        (625,1250),(1250,2500),(2500,5000)]


@pytest.mark.parametrize('dataset,mode,start,stop,D,earliest', [
    ('tip3p_1ns','fixed',.4,500,4.5252e-5,True),
    ('tip3p_1ns','all',.4,500,4.5333e-5,True),
    ('ethanol_water_1ns','fixed',3.9,250,3.6340e-5,False),
    ('ethanol_water_1ns','all',3.9,250,3.3003e-5,False)])
def test_halved_saved_molecular_reference_results(dataset,mode,start,stop,D,earliest):
    import csv
    from pathlib import Path
    from msd_fitting import automatic_diffusion_fit
    path = Path(__file__).parent/'examples'/dataset/'sampling_results/msd_comparison.csv'
    with path.open() as stream:
        rows=[r for r in csv.DictReader(stream) if r['fixed_half_msd_angstrom2']]
    key = 'fixed_half_msd_angstrom2' if mode=='fixed' else 'all_half_msd_angstrom2'
    fit=automatic_diffusion_fit([float(r['lag_ps']) for r in rows],[float(r[key]) for r in rows])
    assert (fit['fit_start_ps'],fit['fit_stop_ps']) == pytest.approx((start,stop),rel=1e-6)
    assert fit['D_cm2_per_s'] == pytest.approx(D,rel=2e-5)
    assert fit['start_is_earliest_testable'] is earliest


def test_frame_interval_rounding_does_not_grow_to_fractional_frames():
    from msd_blocks import frame_count
    with pytest.raises(ValueError,match='not a multiple'):
        frame_count(600000.6,1)
    assert frame_count(600000.000001,1)==600000
    assert frame_count(1000,0.09999999629143953)==10000
