"""Check expected saved-curve outcomes and input/implementation identities."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "reader-results"


def main():
    summary = json.loads((RESULTS_DIR/'tutorial_summary.json').read_text())
    errors = []
    digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    for name, expected in summary['source_csv_sha256'].items():
        if digest(ROOT/name) != expected:
            errors.append(f'input hash: {name}')
    for filename, key in [('msd_blocks.py', 'implementation_sha256'),
                          ('msd_fitting.py', 'fitting_implementation_sha256'),
                          ('msd_memory.py', 'memory_implementation_sha256'),
                          ('preprint/run_tutorial.py', 'tutorial_script_sha256')]:
        if digest(ROOT/filename) != summary[key]:
            errors.append(f'implementation hash: {filename}')
    fits = summary['fits']
    for dataset, expected in [('bulk_water', 8), ('ethanol_water', 4)]:
        rows = [r for r in fits if r['dataset'] == dataset]
        accepted = sum(r['D_cm2_per_s'] is not None for r in rows)
        print(f'{dataset}: {accepted}/{len(rows)} pass; expected {expected}/8')
        if len(rows) != 8 or accepted != expected:
            errors.append(f'outcome: {dataset}')
        if any(not r['regime_reason'] for r in rows):
            errors.append(f'missing reasons: {dataset}')
    for name, o in summary['origin_sets'].items():
        n, last, k = o['frames_N'], o['maximum_lag_frames_L'], o['fixed_origins_K']
        good = (last == n // 2 and k == n - last == o['all_origins_at_L']
                and o['cropped_minus_full_max_abs_angstrom2'] == 0
                and abs(o['fixed_minus_all_at_L_angstrom2']) < 1e-7)
        print(f"{name}: origin sets {'agree' if good else 'DISAGREE'} with N={n}, L={last}, K=N-L={k}")
        if not good:
            errors.append(f'origin sets: {name}')
    for filename in ['origin_sets.pdf', 'origin_sets.png', 'origin_sets_table.tex', 'tutorial_diagnostics.pdf', 'tutorial_diagnostics.png', 'tutorial_fits.csv', 'tutorial_table.tex']:
        if not (RESULTS_DIR/filename).is_file():
            errors.append(f'missing output: {filename}')
    if errors:
        raise SystemExit('Checks failed: '+ '; '.join(errors))
    print('Expected outcomes, source identities and output files verified.')


if __name__ == '__main__':
    main()
