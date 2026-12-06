"""List the actual installed WebAssembly Python wheels for a PyPI advisory scan.

This does not audit compiled libraries, CPython, or the JavaScript/WASM runtime.
Run install-runtime.py before using this helper.
"""
from email.parser import BytesParser
from pathlib import Path
import re
from zipfile import ZipFile

root = Path(__file__).resolve().parents[1] / 'static' / 'runtime'
versions = {}
for wheel in sorted(root.glob('*.whl')):
    with ZipFile(wheel) as archive:
        metadata = [n for n in archive.namelist() if n.endswith('.dist-info/METADATA')]
        if len(metadata) != 1:
            raise ValueError(f'Unexpected metadata in {wheel.name}')
        msg = BytesParser().parsebytes(archive.read(metadata[0]))
        name, version = msg['Name'], msg['Version']
        if not name or not version or not re.fullmatch(r'[A-Za-z0-9_.+-]+', name) or not re.fullmatch(r'[A-Za-z0-9_.+!-]+', version):
            raise ValueError(f'Invalid distribution name/version in {wheel.name}')
        key = re.sub(r'[-_.]+', '-', name).lower()
        if key in versions and versions[key] != version:
            raise ValueError(f'Conflicting runtime wheel versions: {name}')
        versions[key] = version
if not {'numpy','scipy','scikit-image','pillow','pydicom'} <= versions.keys():
    raise RuntimeError('Incomplete runtime installation')
for name, version in sorted(versions.items()):
    print(f'{name}=={version}')
