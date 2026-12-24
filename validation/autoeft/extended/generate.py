"""Rebuild AutoEFT reference files in a fresh directory, outside QFTGen."""
import argparse
from hashlib import sha256
from importlib.metadata import distribution
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def compatible_copy(root):
    """Cast permutation signs to Python integers before Fraction arithmetic."""
    dist = distribution('autoeft')
    if dist.version != '1.0.1':
        raise ValueError('Expected AutoEFT 1.0.1')
    copy = root / 'autoeft'
    shutil.copytree(dist.locate_file('autoeft'), copy, ignore=shutil.ignore_patterns('__pycache__'))
    path = copy / 'base/tensors.py'
    source = path.read_text()
    for arg in ('list(column) + c_column', 'column + list(c_column)'):
        expr = f'_Permutations({arg}).sign()'
        source = source.replace(f'lc_sign *= {expr}', f'lc_sign *= int({expr})')
    if sha256(source.encode()).hexdigest() != '10e46ce57bcfaef779b999b91424441d02bc438db5bf7c024bd95912aa626d80':
        raise ValueError('Unexpected AutoEFT tensor source')
    path.write_text(source)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    target = parser.parse_args().destination.resolve()
    target.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        compatible_copy(root)
        for model in sorted((HERE / 'models').glob('*.yml')):
            for dim in ('3', '4'):
                subprocess.run([sys.executable, '-c',
                                'from autoeft.cli import main; raise SystemExit(main())',
                                'construct', str(model), dim, '-t', '1', '-o', str(root/'efts')],
                               cwd=root, check=True)
                src = root/'efts'/f'{model.stem}-eft'/dim
                dest = target/model.stem/dim
                dest.mkdir(parents=True)
                shutil.copyfile(src/'stats.yml', dest/'stats.yml')
                for file in (src/'basis').rglob('*.yml'):
                    path = dest/file.name
                    if path.exists():
                        raise ValueError(f'Duplicate operator filename {file.name}')
                    shutil.copyfile(file, path)


if __name__ == '__main__':
    main()
