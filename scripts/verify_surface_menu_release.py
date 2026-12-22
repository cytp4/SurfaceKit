"""v0.1.57 output-only archive/scope verification and isolated import checks."""
import ast
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import zipfile


def main():
    root = Path(__file__).resolve().parents[1]
    version = (root / 'VERSION').read_text().strip()
    path = root / 'releases' / f'surfacekit-linux-deploy-20260925-simatkit-v{version}.zip'
    baseline = root / 'releases/surfacekit-linux-deploy-20260925-simatkit-v0.1.56.zip'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == Path(str(path) + '.sha256').read_text().split()[0]
    prefix = 'surfacekit/'
    changed_expected = {'surface_workflow/interface/menu.py', 'surface_workflow/workflows/surface_slip_plots.py',
                        'surface_workflow/version.py', 'surface_workflow/workflows/surface_slip.py'}
    added = 'surface_workflow/workflows/surface_slip_output.py'
    with zipfile.ZipFile(path) as archive, zipfile.ZipFile(baseline) as old:
        assert archive.testzip() is None
        names = set(archive.namelist())
        before = {n for n in old.namelist() if n.startswith(prefix + 'surface_workflow/')}
        after = {n for n in names if n.startswith(prefix + 'surface_workflow/')}
        assert not before - after, before - after
        assert after - before == {prefix + added}, after - before
        changed = {n.removeprefix(prefix) for n in before & after if old.read(n) != archive.read(n)}
        assert changed == changed_expected, changed
        # Geometry functions in local-slip remain literally AST-identical.
        name = prefix + 'surface_workflow/workflows/surface_slip.py'
        def definitions(data):
            return {n.name: ast.dump(n) for n in ast.parse(data).body
                    if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
        previous, current = definitions(old.read(name)), definitions(archive.read(name))
        assert not set(current) - set(previous)
        assert not set(previous) - set(current)
        altered = {k for k in previous if previous[k] != current[k]}
        assert altered == {'generate_surface_registry_boundary_ensemble'}, altered
        for name in names:
            parts = Path(name).parts
            assert name.startswith(prefix) and '..' not in parts
            assert not set(parts) & {'__pycache__', '.venv', '.git', 'generated', 'runs', 'inputs',
                                     '0921-test', '0829-test', 'examples', '.swf'}
            assert not any(p.startswith('diagnostics_') for p in parts)
            assert Path(name).suffix not in {'.pyc', '.pyo', '.db', '.sqlite', '.key'}
        assert archive.read(prefix + 'VERSION').decode().strip() == version
        assert tomllib.loads(archive.read(prefix + 'pyproject.toml').decode())['project']['version'] == version
        with tempfile.TemporaryDirectory(prefix='surface_menu_release_') as tmp:
            archive.extractall(tmp)
            extracted = Path(tmp) / 'surfacekit'
            env = dict(os.environ)
            env.pop('PYTHONPATH', None)
            check = subprocess.run([sys.executable, '-B', '-c',
                'from pathlib import Path; import surface_workflow; '
                'from surface_workflow.version import __version__; '
                'from surface_workflow.workflows.surface_slip_plots import write_registry_top_views; '
                'from surface_workflow.workflows.surface_slip_output import parse_seam_counts; '
                'assert parse_seam_counts("0-3", [0, 1, 3, 5])==[0, 1, 3]; '
                'from surface_workflow.workflows.surface_triangle_contraction import surface_c3_triangle_contraction_candidates; '
                'from surface_workflow.interface.menu import surface_menu; '
                f'assert __version__=={version!r}; '
                'assert Path(surface_workflow.__file__).resolve().parent.parent==Path.cwd(); '
                'print(__version__)'], cwd=extracted, env=env, capture_output=True, text=True, check=True)
            for args in (['--version'], ['surface', '--help'], ['surface', 'triangle-contraction-slip', '--help']):
                result = subprocess.run([sys.executable, '-B', '-m', 'surface_workflow', *args],
                                        cwd=extracted, env=env, capture_output=True, text=True, check=True)
                if args == ['--version']:
                    assert version in result.stdout
                if args == ['surface', '--help']:
                    assert 'strain-slip' not in result.stdout
                    assert 'triangle-contraction-slip' in result.stdout
    print(f'PASS {path.name}: checksum, CRC, versions, exclusions, isolated imports/CLI')
    print(f'Functional scope: {sorted(changed)}, no removed files, added={added}')
    print('All triangle engines byte-identical; local-slip geometry definitions unchanged.')


if __name__ == '__main__':
    main()
