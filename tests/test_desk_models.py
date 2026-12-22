"""In-memory desk models, isolated from real server folders and jobs."""
import base64

import pytest

from surface_workflow.web.materials import materials
from surface_workflow.web.research import research
from surface_workflow.web.research_bulk import read_cell


QUERY = dict(element='P', height=2, minimum=1.5)


def preview(root, source, **kw):
    return materials(root, dict(action='preview', source=source, **kw))


def test_three_layer_silver_to_adsorption(tmp_path):
    bulk = dict(kind='sample', sample='ag_bulk')
    base = preview(tmp_path, bulk)
    assert base['geometry']['kind'] == 'bulk'
    plan = dict(base=base['structure'], cut=dict(layers=3, fixed=1))
    slab = dict(**bulk, plan=plan)
    clean = preview(tmp_path, slab)
    assert clean['geometry']['kind'] == 'slab' and clean['geometry']['layers'] == 3
    assert clean['geometry']['gap'] == pytest.approx(12)
    assert clean['atoms'] == 12 and clean['fixed'] == 4
    choices = preview(tmp_path, slab, site_query=QUERY, base_digest=clean['structure'])['rows']
    assert len(choices) == 4
    assert all(label in row['title'] for label, row in zip(('顶位', '桥位', 'FCC', 'HCP'), choices))
    assert not list(tmp_path.iterdir())
    for row in choices:
        src = dict(**bulk, plan={**plan, 'site': dict(QUERY, digest=row['digest'])})
        ads = preview(tmp_path, src)
        assert ads['structure'] == row['digest']
        assert ads['counts'] == {'Ag':12, 'P':1} and ads['fixed'] == 4
        assert ads['geometry']['layers'] == 3 and ads['geometry']['gap'] == pytest.approx(10)
        assert ads['trace']['desk_model']['substrate'] == clean['structure']
        payload = materials(tmp_path, dict(action='editor_copy', source=src, base_digest=ads['structure']))
        _, cell = read_cell(base64.b64decode(payload['data']))
        assert cell[-1].coords[2] - max(cell.cart_coords[:-1, 2]) == pytest.approx(2)
        assert all(cell[-1].properties['selective_dynamics'])
    with pytest.raises(ValueError, match='重新识别'):
        preview(tmp_path, dict(**bulk, plan={**plan, 'site': dict(QUERY, height=1.9, digest=row['digest'])}))
    with pytest.raises(ValueError, match='最近距离'):
        preview(tmp_path, dict(**bulk, plan={**plan, 'site': dict(QUERY, minimum=5, digest=row['digest'])}))
    assert preview(tmp_path, bulk)['structure'] == base['structure']


def test_trim_preserves_source_and_parameters(tmp_path):
    sample = dict(kind='sample', sample='ag111')
    base = preview(tmp_path, sample)
    task = materials(tmp_path, dict(action='create',source=sample,digest=base['digest'],
                                    name='Ag111',project_name='silver'))['changed']
    settings = dict(auto=False, values=dict(encut=525), locks=['encut'], thresholds=dict(encut=1,kpoints=2))
    research(tmp_path,dict(action='parameters', target=task, expected=1, settings=settings))
    version = dict(kind='version', id=task, version=2)
    old = preview(tmp_path, version)
    trimmed = dict(**version, plan=dict(base=old['structure'], keep=3))
    result = preview(tmp_path, trimmed)
    assert old['atoms'] == 64 and result['atoms'] == 48
    assert result['geometry']['layers'] == 3 and result['geometry']['gap'] == pytest.approx(12)
    saved = materials(tmp_path, dict(action='save', source=trimmed, digest=result['digest'], name='3 layers'))
    personal = dict(kind='personal', id=saved['changed'])
    current = preview(tmp_path, personal)
    rows = preview(tmp_path, personal, base_digest=current['structure'],site_query=QUERY)['rows']
    source = dict(**personal, plan=dict(base=current['structure'],site=dict(QUERY,digest=rows[0]['digest'])))
    info = preview(tmp_path, source)
    new = materials(tmp_path, dict(action='create',source=source,digest=info['digest'],
                                   name='P over Ag',project_name='P-Ag'))['changed']
    records = research(tmp_path,dict(action='list'))['records']
    v, = next(r['versions'] for r in records if r['id']==new)
    reopened = preview(tmp_path, dict(kind='version', id=new, version=1))
    assert reopened['geometry']['layers']==3
    assert v['model_kind'] == 'adsorption' and v['material']['desk_model']['element']=='P'
    assert v['settings']['locks']==['encut'] and v['settings']['values']['encut']==525
    assert not v['reference'] and not v.get('calculation') and not v['surface_point']
    assert preview(tmp_path, version)['structure']==old['structure']
    assert preview(tmp_path, personal)['structure']==result['structure']


def test_reject_stale_or_inappropriate_inputs(tmp_path):
    bulk = dict(kind='sample',sample='ag_bulk')
    sha = preview(tmp_path, bulk)['structure']
    with pytest.raises(ValueError, match='原结构已变化'):
        preview(tmp_path, dict(**bulk,plan=dict(base='0'*64,cut={})))
    with pytest.raises(ValueError, match='真空'):
        preview(tmp_path, bulk, base_digest=sha, site_query=QUERY)
    with pytest.raises(ValueError, match='弛豫层'):
        preview(tmp_path, dict(**bulk,plan=dict(base=sha,cut=dict(fixed=3))))
    ads = dict(kind='sample',sample='pag111')
    info = preview(tmp_path, ads)
    assert info['geometry']['kind']=='adsorption' and info['geometry']['layers'] is None
    with pytest.raises(ValueError, match='清洁表面'):
        preview(tmp_path, ads, base_digest=info['structure'], site_query=QUERY)
    with pytest.raises(ValueError, match='清洁表面'):
        preview(tmp_path, dict(**ads, plan=dict(base=info['structure'],keep=3)))
