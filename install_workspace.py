#!/usr/bin/env python3
"""Replace deployed application code with the v0.9.6 snapshot.
Stop the service first. Keep config.toml and the installed runtime in place.
The old application files are retained in a local backup directory.
"""
from pathlib import Path
import argparse, hashlib, os, shutil, tempfile

SRC=Path(__file__).resolve().parent
FILES=('server.py','server_config.py','install-runtime.py','start-linux.sh','start-windows.bat')

def install(dest):
    dest=Path(dest).resolve()
    if dest==SRC or SRC.is_relative_to(dest/'static'):
        raise SystemExit('Extract this archive into a separate directory first.')
    if not (dest/'config.toml').is_file() or not (dest/'static'/'runtime'/'manifest.json').is_file():
        raise SystemExit('Expected an existing installation with config.toml and static/runtime/manifest.json.')
    if (dest/'static').is_symlink() or (dest/'static'/'runtime').is_symlink():
        raise SystemExit('Symlinked static/runtime installation: perform a manual backup and deployment.')
    manifest={}
    for line in (SRC/'SHA256SUMS.txt').read_text().splitlines():
        digest,rel=line.split('  ',1);manifest[rel]=digest
    expected=[SRC/x for x in FILES]+[p for p in (SRC/'static').rglob('*') if p.is_file() and '__pycache__' not in p.parts and 'runtime' not in p.relative_to(SRC/'static').parts]
    for p in expected:
        rel=p.relative_to(SRC).as_posix()
        if manifest.get(rel)!=hashlib.sha256(p.read_bytes()).hexdigest():
            raise SystemExit(f'Source integrity mismatch: {rel}')
    stage=Path(tempfile.mkdtemp(prefix='.v093w-stage-',dir=dest))
    backup=Path(tempfile.mkdtemp(prefix='.v093w-backup-',dir=dest))
    backed_static=False;installed_static=False;replaced=[]
    try:
        shutil.copytree(SRC/'static',stage/'static',ignore=shutil.ignore_patterns('runtime','__pycache__','*.pyc'))
        for name in FILES:
            shutil.copy2(SRC/name,stage/name)
            if (dest/name).exists():shutil.copy2(dest/name,backup/name)
        os.rename(dest/'static',backup/'static');backed_static=True
        os.rename(backup/'static'/'runtime',stage/'static'/'runtime')
        os.rename(stage/'static',dest/'static');installed_static=True
        for name in FILES:
            os.replace(stage/name,dest/name);replaced.append(name)
    except BaseException:
        for name in replaced:
            if (backup/name).exists():shutil.copy2(backup/name,dest/name)
            else:(dest/name).unlink(missing_ok=True)
        if backed_static:
            new=dest/'static' if installed_static else stage/'static'
            if (new/'runtime').exists():os.rename(new/'runtime',backup/'static'/'runtime')
            if installed_static:shutil.rmtree(dest/'static')
            os.rename(backup/'static',dest/'static')
        print(f'Installation failed; backup location: {backup}')
        raise
    finally:shutil.rmtree(stage,ignore_errors=True)
    print('Installed v0.9.6; config.toml and runtime preserved.')
    print(f'Previous application code backup: {backup}')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('destination');args=ap.parse_args();install(args.destination)
