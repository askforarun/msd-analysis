"""Check the tutorial's worked environment without changing it."""
import argparse
from importlib import metadata
from pathlib import Path
import platform
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--strict', action='store_true', help='Fail on any worked-version difference')
    args = parser.parse_args()
    expected = {'MDAnalysis': '2.11.0', 'numpy': '2.5.5', 'scipy': '1.18.1',
                'tidynamics': '1.1.2', 'matplotlib': '3.11.2'}
    missing, differences = [], []
    print('Python', platform.python_version(), '(worked major/minor: 3.12)')
    if sys.version_info[:2] != (3, 12):
        differences.append('Python major/minor')
    for name, version in expected.items():
        try:
            actual = metadata.version(name)
            print(f'{name}: {actual}; worked: {version}')
            if actual != version:
                differences.append(name)
        except metadata.PackageNotFoundError:
            missing.append(name)
    try:
        import msd_blocks
        print('Analysis module:', Path(msd_blocks.__file__).resolve())
    except ImportError as exc:
        missing.append(f'analysis import: {exc}')
    if missing:
        print('Missing:', ', '.join(missing), file=sys.stderr)
    if differences:
        print('Worked-version differences:', ', '.join(differences), file=sys.stderr)
    if missing or (args.strict and differences):
        raise SystemExit(1)
    print('Environment check passed; version agreement does not establish scientific validity.')


if __name__ == '__main__':
    main()
