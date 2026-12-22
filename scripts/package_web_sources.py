"""Build a developer handoff ZIP from source, never from a live workspace dump."""
from __future__ import annotations

import argparse
from datetime import date
import hashlib
from pathlib import Path
import re
import zipfile

ROOT = Path(__file__).resolve().parents[1]
EXCLUDED = {'.git', '.venv', '.swf', '.tools', '.ssh', '.aws', '.surfacekit-web',
            '.surfacekit-credentials', 'credentials', 'node_modules', '__pycache__',
            '.pytest_cache', '.mypy_cache', '.ruff_cache', 'potcar', 'mp_api_key.txt',
            'id_rsa', 'id_ed25519', 'credentials.json'}
IGNORE = {'.pyc', '.pyo', '.db', '.sqlite', '.sqlite3', '.pem', '.key', '.pfx', '.p12',
          '.lnk', '.aux', '.log', '.toc', '.out', '.exe', '.zip', '.bak', '.tmp'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reference', type=Path, default=ROOT / 'reference')
    args = parser.parse_args()
    contents = {}
    adjusted = []

    def take(path, base=ROOT, prefix=''):
        rel = path.relative_to(base)
        if any(part.lower() in EXCLUDED or part.lower().startswith('.env') for part in rel.parts):
            return
        if path.suffix.lower() in IGNORE or not path.is_file():
            return
        if path.is_symlink() or not path.resolve().is_relative_to(base.resolve()):
            raise ValueError(f'Unexpected link: {rel}')
        name = prefix + rel.as_posix()
        data = path.read_bytes()
        # Only anonymize deployment settings in the archive copy.
        if path.suffix.lower() in {'.md', '.py', '.toml', '.example', '.cjs', '.tex'}:
            old = data
            data = re.sub(rb'/share/home/[^/\s]+/soft/', b'/share/home/USER/soft/', data)
            data = re.sub(rb'C:([/\\])Users\1[^/\\\s]+\1', rb'C:\1Users\1USER\1', data)
            if path.suffix == '.md' or name in {'surface_workflow/interface/menu.py', 'surface_workflow/workflows/jobs.py'}:
                data = re.sub(rb'\bxuh\b', b'example_user', data)
            if name.startswith('diagnostics_'):
                data = re.sub(rb'\b172\.18\.\d+\.\d+\b', b'cluster.example.org', data)
                data = re.sub(rb'\b26111\b', b'22', data)
                data = re.sub(rb'\bxuh\b', b'example_user', data)
                data = data.replace(b'D:/codex-local/surfacekit/.venv/', b'.venv/')
                if name.endswith('/prepare_html.py'):
                    data = re.sub(rb'^source=Path\(.*\)$', b"source=Path('reference/atom-viewer-demo')",
                                  data, flags=re.MULTILINE)
            if data != old:
                adjusted.append(name)
        contents[name] = data

    manifest = (ROOT / 'MANIFEST_DEPLOY.txt').read_text('utf-8-sig').splitlines()
    for filename in manifest:
        if filename and not filename.startswith('#') and '/' not in filename and filename != 'workflow.toml':
            take(ROOT / filename)
    for filename in ('开发交接指南.md', 'requirements-dev.txt', 'constraints-win-py311.txt',
                     '0921-test/POSCAR', 'POSCAR_Cu-P_only_mp-927_CuP2', 'POSCAR_Cu_only_mp-30_Cu'):
        take(ROOT / filename)
    for folder in ('scripts', 'tests', 'docs', 'surface_workflow', 'web'):
        base = ROOT / folder
        for path in base.rglob('*'):
            if path.is_relative_to(ROOT / 'surface_workflow/web/static/assets'):
                continue
            take(path)
    # Older desktop builds can leave unused fingerprinted files behind.
    static = ROOT / 'surface_workflow/web/static'
    assets = set(re.findall(r'["\x27]/assets/([\w.-]+)["\x27]', (static / 'index.html').read_text('utf-8')))
    if not assets:
        raise ValueError('Build web/ before packaging')
    assets.update(p.name for p in (static / 'assets').glob('react-*.js') if not p.read_bytes().strip())
    for file in assets:
        take(static / 'assets' / file)
    for folder in ('diagnostics_20261122/assistant', 'diagnostics_20261125/editor',
                   'diagnostics_20261205/local_web', 'diagnostics_20261205/node_availability',
                   'diagnostics_20261205/remote_files', 'diagnostics_20261205/ssh_runtime',
                   'diagnostics_20261207/desktop_sync', 'diagnostics_20261215/windows',
                   'diagnostics_20261215/windows-r2'):
        for path in (ROOT / folder).glob('*'):
            if path.suffix in {'.py', '.cjs'}:
                take(path)
    for name in ('recovery.json', 'verification.json', 'shortcut-check.json', 'repair.png', 'ready.png', 'surface-symmetry.png'):
        take(ROOT / 'diagnostics_20261215/windows-r2' / name)
    if args.reference.is_dir():
        for guide in args.reference.glob('SurfaceKit-Web-WEAS-ASE-*.md'):
            take(guide, args.reference, 'reference/')
        demo = args.reference / 'atom-viewer-demo'
        for path in demo.glob('*'):
            take(path, args.reference, 'reference/')
        for folder in ('editor_backend', 'tools', 'tests', 'examples', 'vendor'):
            for path in (demo / folder).rglob('*'):
                take(path, args.reference, 'reference/')
    contents['workflow.toml'] = contents['workflow.toml.example']
    contents['.gitignore'] = b""".venv/
__pycache__/
*.py[cod]
.pytest_cache/
.surfacekit-web/
.surfacekit-credentials/
.env*
.swf/
*.egg-info/
*.sqlite*
*.pem
*.key
mp_api_key.txt
POTCAR
web/node_modules/
/dist/
/build/
/releases/
/workflow.toml
"""
    contents['PACKAGE-NOTES.txt'] = (
        'workflow.toml is a fresh copy of workflow.toml.example.\n'
        'Local deployment references were replaced in these archive copies:\n' +
        '\n'.join(sorted(adjusted)) + '\n').encode()
    for required in ('web/package-lock.json', 'surface_workflow/web/runtime_install.py',
                     'web/src/ServerSettings.tsx', 'web/public/structure-editor/editor.js',
                     'scripts/windows/Setup.cs', 'tests/test_web_runtime_recovery.py',
                     '开发交接指南.md', 'constraints-win-py311.txt', 'requirements-dev.txt'):
        if not contents.get(required):
            raise ValueError(f'Missing source file: {required}')
    if len({name.casefold() for name in contents}) != len(contents):
        raise ValueError('Case-insensitive name collision')
    contents['SHA256SUMS.txt'] = ''.join(
        f'{hashlib.sha256(data).hexdigest()}  {name}\n' for name, data in sorted(contents.items())
    ).encode()
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with zipfile.ZipFile(args.output, 'x', zipfile.ZIP_DEFLATED, compresslevel=7) as z:
        for name, data in sorted(contents.items()):
            info = zipfile.ZipInfo('surfacekit/' + name, date.today().timetuple()[:3] + (0, 0, 0))
            info.create_system = 3
            info.external_attr = (0o100755 if name.endswith('.sh') else 0o100644) << 16
            z.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=7)
    with zipfile.ZipFile(args.output) as z:
        if z.testzip() is not None:
            raise ValueError('ZIP checksum failure')
    print(len(contents), 'files,', args.output.stat().st_size, 'bytes')
    print('SHA-256', hashlib.sha256(args.output.read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
