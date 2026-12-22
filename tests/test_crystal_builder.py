"""Build from scratch without a project, file or cluster."""
import base64

import numpy as np
import pytest

from surface_workflow.web.crystal_builder import build_crystal, CrystalInput
from surface_workflow.web.materials import materials
from surface_workflow.web.research import research
from surface_workflow.web.research_bulk import read_cell


def build(**kwargs):
    return build_crystal(CrystalInput(**kwargs))


@pytest.mark.parametrize('kind,n,group', [
    ('fcc', 4, 225), ('bcc', 2, 229), ('sc', 1, 221), ('diamond', 8, 227), ('hcp', 2, 194)
])
def test_cell_and_v1(tmp_path,kind,n,group):
    source = build(lattice=kind, element='ag', a=4.1, c=6.6)
    info = materials(tmp_path, dict(action='preview', source=source))
    assert not list(tmp_path.iterdir())
    assert info['atoms'] == n and info['group'].endswith(f'· {group}')
    assert info['lattice'] == pytest.approx([4.1, 4.1, 6.6 if kind == 'hcp' else 4.1])
    assert info['angles'] == pytest.approx([90,90,120 if kind == 'hcp' else 90])
    create = dict(action='create', source=source, name='Ag', project_name='P–Ag', digest=info['digest'])
    with pytest.raises(ValueError,match='变化'):
        materials(tmp_path, {**create, 'source':build(lattice=kind, element='Ag', a=4.2,c=6.6)})
    assert not list(tmp_path.iterdir())
    saved = materials(tmp_path, create)
    rows = research(tmp_path,dict(action='list'))['records']
    assert len(rows) == 2
    task = next(r for r in rows if r['id']==saved['changed'])
    version, = task['versions']
    assert version['number']==1 and version['digest']==info['structure']
    assert (tmp_path/version['path']).read_bytes()==base64.b64decode(source['data'])
    assert version['settings']==info['settings'] and not version.get('template')
    assert '从零建结构' in version['material']['label']
    assert not version.get('calculation')


@pytest.mark.parametrize('mode', ['direct','cartesian'])
def test_custom_skewed_cell_preserves_positions(mode):
    vectors = [[4,0,0],[1,5,0],[0,1,6]]
    pos = np.array([[0,0,0],[.5,.5,.5],[.25,.5,.25]])
    xyz = pos if mode=='direct' else pos @ vectors
    sites = [dict(element=e,xyz=p.tolist()) for e,p in zip(['Ag','P','Ag'],xyz)]
    src = build(lattice='custom', vectors=vectors, sites=sites, coordinates=mode)
    doc,cell = read_cell(base64.b64decode(src['data']))
    assert [doc.symbol(a) for a in doc.ordered()]==['Ag','Ag','P']
    np.testing.assert_allclose(cell.lattice.matrix,vectors)
    np.testing.assert_allclose(cell.frac_coords,pos[[0,2,1]],atol=1e-10)


def test_reject_invalid():
    for el,a in [('Xx',4),('Ag',-1),('Ag',0),('Ag',float('nan'))]:
        with pytest.raises(ValueError):
            build(lattice='fcc',element=el,a=a)
    sites = [dict(element='Ag',xyz=[0,0,0]),dict(element='P',xyz=[0,0,1])]
    with pytest.raises(ValueError, match='重合'):
        build(lattice='custom',vectors=np.eye(3).tolist(),sites=sites)
    with pytest.raises(ValueError,match='右手系'):
        build(lattice='custom',vectors=[[4,0,0],[0,4,0],[0,4,0]],sites=sites)


def test_reference_values_and_provenance(tmp_path):
    from surface_workflow.web.crystal_builder import lattice_references
    table = lattice_references()
    rows = table['rows']
    assert rows['Ag'] == dict(lattice='fcc', a=4.09)
    assert 'P' not in rows
    ti = rows['Ti']
    assert ti['lattice'] == 'hcp'
    assert ti['c'] == pytest.approx(ti['ratio'] * ti['a'])
    for el, row in rows.items():
        source = build(element=el, lattice=row['lattice'], a=row['a'], c=row.get('c'), reference=True)
        assert 'ASE ' + table['version'] in source['path']
    src = build(element='Ag', lattice='fcc', a=4.09, reference=True)
    info = materials(tmp_path, dict(action='preview', source=src))
    assert 'ASE' in info['trace']['label']
    assert 'ASE' not in build(element='Ag', lattice='fcc', a=4.09)['path']
    for lattice, a in [('bcc', 4.09), ('fcc', 4.1)]:
        with pytest.raises(ValueError, match='参考值'):
            build(element='Ag', lattice=lattice, a=a, reference=True)


def test_cell_lengths_and_angles():
    options = dict(lattice='custom', sites=[dict(element='Ag', xyz=[0, 0, 0])])
    params = [3.2, 3.2, 5.8, 90, 90, 120]
    src = build(**options, parameters=params)
    _, cell = read_cell(base64.b64decode(src['data']))
    assert cell.lattice.parameters == pytest.approx(params)
    for angles in ([0, 90, 90], [120, 120, 120], [10, 10, 90]):
        with pytest.raises(ValueError, match='夹角'):
            build(**options, parameters=params[:3] + angles)
    with pytest.raises(ValueError, match='输入方式'):
        build(**options, parameters=params, vectors=np.eye(3).tolist())
