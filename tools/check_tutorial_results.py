"""Check expected saved-curve outcomes and input/implementation identities."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    args = parser.parse_args()
    summary = json.loads((args.results/'tutorial_summary.json').read_text())
    errors = []
    digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    for name, expected in summary['source_csv_sha256'].items():
        if digest(ROOT/name) != expected:
            errors.append(f'input hash: {name}')
    for filename, key in [('msd_blocks.py', 'implementation_sha256'),
                          ('preprint/run_tutorial.py', 'tutorial_script_sha256')]:
        if digest(ROOT/filename) != summary[key]:
            errors.append(f'implementation hash: {filename}')
    fits = summary['fits']
    for dataset, expected in [('bulk_water', 8), ('cellulose_water', 0)]:
        rows = [r for r in fits if r['dataset'] == dataset]
        accepted = sum(r['D_cm2_per_s'] is not None for r in rows)
        print(f'{dataset}: {accepted}/{len(rows)} pass; expected {expected}/8')
        if len(rows) != 8 or accepted != expected:
            errors.append(f'outcome: {dataset}')
        if any(not r['regime_reason'] for r in rows):
            errors.append(f'missing reasons: {dataset}')
    for filename in ['tutorial_diagnostics.pdf', 'tutorial_diagnostics.png', 'tutorial_fits.csv', 'tutorial_table.tex']:
        if not (args.results/filename).is_file():
            errors.append(f'missing output: {filename}')
    if errors:
        raise SystemExit('Checks failed: '+ '; '.join(errors))
    print('Expected outcomes, source identities and output files verified.')


if __name__ == '__main__':
    main()
