"""Reassess saved molecular curves, without rereading trajectories or simulating data."""
import csv
import json
from pathlib import Path
import sys
import platform
import numpy as np
import MDAnalysis as mda

ROOT = Path(__file__).resolve().parents[1]
OUTPUT_FILE = ROOT / "automatic-reader.json"
MIN_START_PS = None
sys.path.insert(0, str(ROOT))
import msd_blocks
import msd_fitting
import msd_memory


def main():
    if OUTPUT_FILE.exists():raise SystemExit("Choose a new OUTPUT_FILE; existing results are preserved")
    report = {'provenance': {'source': msd_blocks.file_identity(__file__),
                            'implementation': msd_blocks.file_identity(msd_blocks.__file__),
                            'fitting_implementation': msd_blocks.file_identity(msd_fitting.__file__),
                            'memory_implementation': msd_blocks.file_identity(msd_memory.__file__),
                            'python': platform.python_version(), 'numpy': np.__version__,
                            'mdanalysis': mda.__version__, 'min_start_ps': MIN_START_PS},
              'examples': {}}
    for name in ('tip3p_1ns', 'ethanol_water_1ns'):
        source = ROOT/'examples'/name/'sampling_results/msd_comparison.csv'
        with source.open() as stream:
            rows = [row for row in csv.DictReader(stream) if row['fixed_half_msd_angstrom2']]
        fit = msd_fitting.automatic_diffusion_fit(
            [float(row['lag_ps']) for row in rows],
            [float(row['fixed_half_msd_angstrom2']) for row in rows], min_start_ps=MIN_START_PS)
        all_fit = msd_fitting.automatic_diffusion_fit(
            [float(row['lag_ps']) for row in rows],
            [float(row['all_half_msd_angstrom2']) for row in rows], min_start_ps=MIN_START_PS)
        report['examples'][name] = {
            'source': msd_blocks.file_identity(source),
            'origin_mode': 'fixed',
            'max_lag_ps': float(rows[-1]['lag_ps']),
            'fit': fit, 'all_origin_fit': all_fit}
        for mode, result in [('fixed', fit), ('all', all_fit)]:
            print(name, mode, result['analysis_status'], result['fit_start_ps'], result['fit_stop_ps'],
                  result['D_cm2_per_s'], 'earliest start:', result['start_is_earliest_testable'])
    OUTPUT_FILE.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
