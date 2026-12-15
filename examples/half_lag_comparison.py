"""Tutorial diagnostic: how does sampling support fall with lag? Compare bulk water with ethanol in water.

Each curve is the ordinary MSD averaged over every selected molecule and every
available time origin, up to the longest possible lag, N-1. Its origin
count falls with lag; preprint/run_tutorial.py compares it with fixed origins.
It deliberately
shows lags beyond half the record, which analyze_msd.py does not report by default.
The noise is the standard error between molecules, assuming independent molecules.
"""
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from msd_fitting import checked_diffusion_fit, fit_diffusion_diagnostics

SAVED = ROOT / 'examples/half_lag_results'
OUTPUT_DIR = ROOT / 'half-lag-reader-results'
FROM_TRAJECTORIES = False
SYSTEMS = {
    'water': dict(title='Bulk water: 520 molecules', folder='tip3p_1ns', topology='topology.pdb',
                  trajectory='trajectory.dcd', selection='name O'),
    'ethanol': dict(title='Ethanol in water: 20 molecules', folder='ethanol_water_1ns', topology='topology.gro',
                    trajectory='trajectory.xtc', selection='name C2')}
FIT_START_PS = 20
MAX_LAGS = (250, 500, 750, None)  # the record stays 1 ns; None means the longest lag, N-1
COLORS = ('#1f5fa8', '#2a9d8f', '#e09f3e', '#d1495b')
TABLE_LAGS = (20, 100, 500, 900)
GUIDE_PS = (20, 100)  # where the slope-1 guide line is matched to the curve
CHECK_LAGS = (100, 500, 900)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def msd_per_molecule(x):
    """All-origin MSD of each particle at every lag 0..N-1, by FFT."""
    n = len(x)
    x = x - x[0]
    size = 1 << (2 * n - 2).bit_length()
    squared = np.sum(x**2, axis=2)
    prefix = np.vstack([np.zeros(x.shape[1]), np.cumsum(squared, axis=0)])
    lag = np.arange(n)
    result = np.empty((n, x.shape[1]))
    for i in range(x.shape[1]):
        transform = np.fft.rfft(x[:, i], n=size, axis=0)
        correlation = np.fft.irfft(np.sum(np.abs(transform)**2, axis=1), n=size)[:n]
        result[:, i] = (prefix[n - lag, i] + prefix[n, i] - prefix[lag, i] - 2 * correlation) / (n - lag)
    result[0] = 0
    return result


def calculate(system):
    """Read one trajectory; return lag, origins, MSD and standard error between molecules."""
    import MDAnalysis as mda
    from MDAnalysis.transformations.nojump import NoJump
    folder = ROOT / 'examples' / system['folder']
    universe = mda.Universe(str(folder / system['topology']), str(folder / system['trajectory']))
    atoms, unwrap, x = universe.select_atoms(system['selection']), NoJump(), []
    for ts in universe.trajectory:
        unwrap(ts)
        x.append(atoms.positions.copy())
    x = np.array(x, dtype=float)
    values = msd_per_molecule(x)
    n = len(x)
    for k in (1, n // 2, 9 * n // 10, n - 1):  # direct sums, including the last lag
        direct = np.mean(np.sum((x[k:] - x[:n - k])**2, axis=2), axis=0)
        np.testing.assert_allclose(values[k], direct, rtol=1e-7, atol=1e-6)
    return np.column_stack([np.arange(n) * universe.trajectory.dt, n - np.arange(n), values.mean(axis=1),
                            values.std(axis=1, ddof=1) / np.sqrt(values.shape[1])])


def load(folder, name):
    return np.loadtxt(Path(folder) / f'{name}_curve.csv', delimiter=',', skiprows=1)


def summarise(folder):
    result = {'scope': 'One 1 ns record per system; all-origin MSD averaged over all selected molecules.',
              'noise': 'standard error between molecules divided by the MSD; not an uncertainty for D',
              'curve_sha256': {}, 'noise_by_lag': [], 'fits': []}
    for name in SYSTEMS:
        result['curve_sha256'][name] = sha256(Path(folder) / f'{name}_curve.csv')
        lag, origins, msd, error = load(folder, name).T
        for k in [int(np.argmin(np.abs(lag - value))) for value in TABLE_LAGS] + [len(lag) - 1]:
            result['noise_by_lag'].append({'system': name, 'lag_ps': round(float(lag[k]), 1), 'origins': int(origins[k]),
                                           'msd_angstrom2': float(msd[k]), 'noise_percent': float(100 * error[k] / msd[k])})
        for maximum in MAX_LAGS:
            window = (FIT_START_PS, float(lag[-1]) if maximum is None else maximum)
            fit = fit_diffusion_diagnostics(lag, msd, 'xyz', window)
            screen = checked_diffusion_fit(lag, msd, 'xyz', window)
            result['fits'].append({'system': name, 'window_ps': list(window),
                                   'unchecked_D_1e-5_cm2_per_s': fit['D_cm2_per_s'] * 1e5,
                                   'r_squared': fit['r_squared'], 'global_slope': screen['loglog_slope'],
                                   'local_slopes': screen['local_loglog_slopes'],
                                   'passes_screen': screen['D_cm2_per_s'] is not None})
    runs = np.loadtxt(ROOT / 'examples/ethanol_water_1ns/replica_check.csv', delimiter=',', skiprows=1)
    result['ethanol_msd_in_three_independent_runs_angstrom2'] = {
        str(value): runs[runs[:, 0] == value][0, 1:].tolist() for value in CHECK_LAGS}
    # The same fit to half for every ethanol run: the outcome differs between runs.
    result['ethanol_runs_fit_20_500ps'] = []
    for run in (1, 2, 3):
        fit = fit_diffusion_diagnostics(runs[:, 0], runs[:, run], 'xyz', (FIT_START_PS, 500))
        screen = checked_diffusion_fit(runs[:, 0], runs[:, run], 'xyz', (FIT_START_PS, 500))
        result['ethanol_runs_fit_20_500ps'].append({
            'run': run, 'unchecked_D_1e-5_cm2_per_s': fit['D_cm2_per_s'] * 1e5,
            'global_slope': screen['loglog_slope'], 'local_slopes': screen['local_loglog_slopes'],
            'passes_screen': screen['D_cm2_per_s'] is not None})
    return result


def draw(folder):
    """One curve per maximum lag, overlaid. Top: normal axes. Bottom: log-log axes."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.4), layout='constrained')
    for column, (name, system) in enumerate(SYSTEMS.items()):
        lag, _, msd, _ = load(folder, name).T
        normal, loglog = axes[:, column]
        for ax in (normal, loglog):
            for order, (maximum, color) in enumerate(zip(MAX_LAGS, COLORS)):
                stop = lag[-1] if maximum is None else maximum
                keep = (lag > 0) & (lag <= stop)
                # The curves coincide, so shorter ones go on top; a dot marks where each stops.
                ax.plot(lag[keep], msd[keep], color=color, lw=2, marker='o', ms=6,
                        markevery=[-1], zorder=9 - order, clip_on=False,
                        label=f'Lag up to {stop:g} ps' + (' (half)' if maximum == 500 else ''))
            ax.set(xlabel='Lag (ps)', ylabel='MSD (Å²)')
        normal.set(title=system['title'], xlim=(0, 1010), ylim=(0, None))
        normal.legend(fontsize=8, loc='upper left', frameon=False)
        fitted = (lag >= GUIDE_PS[0]) & (lag <= GUIDE_PS[1])
        level = np.exp(np.mean(np.log(msd[fitted] / lag[fitted])))
        loglog.plot(lag[1:], level * lag[1:], color='black', ls='--', lw=1, label='Slope 1')
        loglog.set(xscale='log', yscale='log', xlim=(lag[1], 1100))
        loglog.legend(handles=loglog.lines[-1:], fontsize=8, loc='upper left', frameon=False)
    for suffix in ('png', 'pdf'):
        fig.savefig(Path(folder) / f'half_lag_comparison.{suffix}', dpi=180)
    plt.close(fig)


def main():
    if OUTPUT_DIR.exists():
        raise SystemExit('Choose a fresh OUTPUT_DIR')
    curves = {name: calculate(system) for name, system in SYSTEMS.items()} if FROM_TRAJECTORIES else None
    OUTPUT_DIR.mkdir(parents=True)
    for name in SYSTEMS:
        target = OUTPUT_DIR / f'{name}_curve.csv'
        if curves is None:
            target.write_bytes((SAVED / target.name).read_bytes())
            continue
        with target.open('w', newline='') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow(('lag_ps', 'origins_per_molecule', 'msd_angstrom2', 'standard_error_angstrom2'))
            writer.writerows((f'{a:.4f}', int(b), f'{c:.6f}', f'{d:.6f}') for a, b, c, d in curves[name])
    result = summarise(OUTPUT_DIR)
    (OUTPUT_DIR / 'summary.json').write_text(json.dumps(result, indent=2) + '\n')
    draw(OUTPUT_DIR)
    for row in result['noise_by_lag']:
        print(f"{row['system']:8s} lag {row['lag_ps']:6.1f} ps: {row['origins']:5d} origins, noise {row['noise_percent']:.1f}%")
    for fit in result['fits']:
        print(f"{fit['system']:8s} {fit['window_ps'][0]}-{fit['window_ps'][1]:g} ps: fitted D "
              f"{fit['unchecked_D_1e-5_cm2_per_s']:.2f}e-5 cm2/s, slope check {'passes' if fit['passes_screen'] else 'fails'}")
    for fit in result['ethanol_runs_fit_20_500ps']:
        print(f"ethanol run {fit['run']}, 20-500 ps: fitted D {fit['unchecked_D_1e-5_cm2_per_s']:.2f}e-5 cm2/s, "
              f"slope check {'passes' if fit['passes_screen'] else 'fails'}")


if __name__ == '__main__':
    main()
