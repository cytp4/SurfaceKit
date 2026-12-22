"""Verify v0.1.68 full source archive and the requested 04/05 application diff."""
import ast
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import zipfile


def functions(data):
    return {n.name: ast.dump(n) for n in ast.parse(data).body if isinstance(n, ast.FunctionDef)}


def main():
    root = Path(__file__).resolve().parents[1]
    archive = root/'releases/surfacekit-linux-deploy-20261024-simatkit-v0.1.68.zip'
    baseline = root/'releases/surfacekit-linux-deploy-20260926-simatkit-v0.1.67.zip'
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == Path(str(archive)+'.sha256').read_text().split()[0]
    prefix = 'surfacekit/'
    with zipfile.ZipFile(archive) as new, zipfile.ZipFile(baseline) as old:
        assert new.testzip() is None
        before = {n for n in old.namelist() if n.startswith(prefix+'surface_workflow/')}
        after = {n for n in new.namelist() if n.startswith(prefix+'surface_workflow/')}
        assert before == after
        changed = {n.removeprefix(prefix) for n in before if old.read(n) != new.read(n)}
        assert changed == {'surface_workflow/workflows/adsorption.py', 'surface_workflow/version.py',
                           'surface_workflow/workflows/surface_slip.py',
                           'surface_workflow/workflows/surface_triangle_contraction.py'}, changed
        name = prefix+'surface_workflow/workflows/adsorption.py'
        a, b = functions(old.read(name)), functions(new.read(name))
        assert a.keys() <= b.keys()
        assert b.keys()-a.keys() == {'_nearest_projected_layer_images', '_is_projected_threefold', '_registry_hollow_layers'}
        assert {k for k in a if a[k] != b[k]} == {
            'build_slab_mode_cases', 'get_layer_info', 'get_surface_layers_by_z',
            'classify_hollow_site', 'prepare_adsorption_output_package',
            '_enumerate_registry_adsorption_sites', '_domain_site_patterns',
            'generate_boundary_aware_adsorption', 'generate_collective_adsorption',
            'generate_two_atom_adsorption',
        }
        for module, allowed, added in (
            ('surface_slip.py', {'generate_surface_local_slip', '_candidate_poscar_from_source',
                '_boundary_relax_selective_dynamics', 'generate_surface_registry_boundary_ensemble'},
                {'_mapped_source_selective_dynamics'}),
            ('surface_triangle_contraction.py', {'generate_surface_c3_triangle_contraction'}, set()),
        ):
            name = prefix+'surface_workflow/workflows/'+module
            a, b = functions(old.read(name)), functions(new.read(name))
            assert a.keys() <= b.keys()
            assert b.keys()-a.keys() == added
            assert {k for k in a if a[k] != b[k]} == allowed, module
        for name in new.namelist():
            parts = Path(name).parts
            assert name.startswith(prefix) and '..' not in parts
            assert not set(parts) & {'__pycache__', '.venv', '.git', 'generated', 'runs', 'inputs', '.swf'}
            assert Path(name).suffix not in {'.pyc', '.pyo', '.db', '.sqlite', '.key'}
        assert new.read(prefix+'VERSION').decode().strip() == '0.1.68'
        assert tomllib.loads(new.read(prefix+'pyproject.toml').decode())['project']['version'] == '0.1.68'
        with tempfile.TemporaryDirectory(prefix='adsorption_registry_release_') as tmp:
            new.extractall(tmp)
            extracted = Path(tmp)/'surfacekit'
            env = dict(os.environ); env.pop('PYTHONPATH', None)
            code = ('from pathlib import Path; import surface_workflow; '
                    'from surface_workflow.workflows.adsorption import classify_hollow_site, generate_boundary_aware_adsorption; '
                    'assert surface_workflow.__version__ == "0.1.68"; '
                    'assert Path(surface_workflow.__file__).resolve().parent.parent == Path.cwd()')
            subprocess.run([sys.executable, '-B', '-c', code], cwd=extracted, env=env, check=True)
            for args in (['--version'], ['adsorption', '--help']):
                result = subprocess.run([sys.executable, '-B', '-m', 'surface_workflow', *args],
                                        cwd=extracted, env=env, check=True, capture_output=True, text=True)
                if args == ['--version']:
                    assert '0.1.68' in result.stdout
    print('PASS: SHA256/CRC, 04/05-only source scope, clean extraction/import/version and adsorption CLI.')


if __name__ == '__main__':
    main()
