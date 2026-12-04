"""Reassess saved molecular curves, without rereading trajectories or simulating data."""
import argparse
import csv
import json
from pathlib import Path
import sys
import platform
import numpy as np
import MDAnalysis as mda

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import msd_blocks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--min-start-ps', type=float, default=20.)
    args = parser.parse_args()
    report = {'provenance': {'source': msd_blocks.file_identity(__file__),
                            'implementation': msd_blocks.file_identity(msd_blocks.__file__),
                            'python': platform.python_version(), 'numpy': np.__version__,
                            'mdanalysis': mda.__version__, 'min_start_ps': args.min_start_ps},
              'examples': {}}
    for name in ('tip3p_1ns', 'cellulose_water_10wt'):
        source = ROOT/'examples'/name/'sampling_results/msd_comparison.csv'
        with source.open() as stream:
            rows = [row for row in csv.DictReader(stream) if row['fixed_half_msd_angstrom2']]
        fit = msd_blocks.automatic_diffusion_fit(
            [float(row['lag_ps']) for row in rows],
            [float(row['fixed_half_msd_angstrom2']) for row in rows], min_start_ps=args.min_start_ps)
        report['examples'][name] = {'source': msd_blocks.file_identity(source), 'fit': fit}
        print(name, fit['analysis_status'], fit['fit_start_ps'], fit['fit_stop_ps'], fit['D_cm2_per_s'])
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
