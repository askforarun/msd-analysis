"""Build local tutorial/software and production-data bundles with SHA-256 manifests."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tarfile

ROOT = Path(__file__).resolve().parents[1]
VERSION = '0.1.0rc1'


def identity(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            digest.update(chunk)
    return {'path': path.relative_to(ROOT).as_posix(), 'bytes': path.stat().st_size,
            'sha256': digest.hexdigest()}


def source_paths():
    files = ['msd_blocks.py', 'test_msd_blocks.py', 'pyproject.toml', 'README.md', 'LICENSE',
             '.gitignore', 'requirements-tutorial.txt', 'requirements-test.txt',
             'environment-observed.txt', 'docs/TUTORIAL.rst', 'release/RELEASE_NOTES.txt',
             'release/validation.json', 'preprint/main.tex', 'preprint/main.pdf',
             'preprint/run_tutorial.py', 'preprint/check_automatic_windows.py',
             'examples/tip3p_1ns/README.md', 'examples/tip3p_1ns/compare_sampling.py',
             'examples/tip3p_1ns/plot_msd.py', 'examples/tip3p_1ns/msd_loglog.png',
             'examples/cellulose_water_10wt/README.md']
    for folder, pattern in [('tools', '*.py'), ('preprint/tutorial_results', '*'),
                            ('examples/tip3p_1ns/sampling_results', '*'),
                            ('examples/cellulose_water_10wt/sampling_results', '*')]:
        files += [p.relative_to(ROOT).as_posix() for p in sorted((ROOT/folder).glob(pattern)) if p.is_file()]
    return sorted(set(files))


def data_paths():
    return ['examples/tip3p_1ns/topology.pdb', 'examples/tip3p_1ns/trajectory.dcd',
            'examples/cellulose_water_10wt/output/production_nvt_300K.tpr',
            'examples/cellulose_water_10wt/output/production_nvt_300K.xtc',
            'examples/cellulose_water_10wt/output/production_nvt_300K.gro',
            'examples/cellulose_water_10wt/output/production_nvt_300K.mdout.mdp',
            'examples/cellulose_water_10wt/protocol_provenance.json']


def bundle(destination, names):
    # Stable member order, timestamps and ownership; contents remain exact.
    with destination.open('wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=1) as zipped:
        with tarfile.open(fileobj=zipped, mode='w|') as archive:
            for name in names:
                path = ROOT/name
                info = archive.gettarinfo(str(path), arcname=f'md-msd-blocks-{VERSION}/{name}')
                info.uid = info.gid = info.mtime = 0
                info.uname = info.gname = ''
                with path.open('rb') as stream:
                    archive.addfile(info, stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--include-trajectories', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    manifest = {'version': VERSION, 'publication_status': 'local candidate only',
                'source_license': 'MIT for original code/documentation',
                'data_license': 'not assigned; confirm before public redistribution', 'bundles': {}}
    groups = {'tutorial': source_paths()}
    if args.include_trajectories:
        groups['trajectories'] = data_paths()
    for label, names in groups.items():
        records = [identity(ROOT/name) for name in names]
        destination = args.output/f'md-msd-blocks-{VERSION}-{label}.tar.gz'
        bundle(destination, names)
        digest = hashlib.sha256()
        with destination.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b''):
                digest.update(chunk)
        manifest['bundles'][label] = {'file': destination.name, 'bytes': destination.stat().st_size,
                                     'sha256': digest.hexdigest(), 'members': records}
        print(label, destination, destination.stat().st_size, 'bytes')
    (args.output/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')


if __name__ == '__main__':
    main()
