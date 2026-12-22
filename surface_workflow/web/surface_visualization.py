"""Save the crystal basis once and build each analytical slab on demand."""
import json

from .files import structure_view_data
from .tasks import atomic, directory


def record_planes(row, index, input_structure, conventional, primitive, setup):
    from pymatgen.core.surface import get_symmetrically_distinct_miller_indices

    folder, limit, layers = setup
    hkls = sorted({tuple(map(int, hkl)) for hkl in get_symmetrically_distinct_miller_indices(conventional, limit)},
                  key=lambda hkl: (max(map(abs, hkl)), sum(map(abs, hkl)), tuple(-x for x in hkl)))
    row['miller_planes'] = [{'hkl': hkl, 'd_hkl': float(conventional.lattice.d_hkl(hkl))} for hkl in hkls]
    row['miller_limit'] = limit
    row['preview_layers'] = layers
    folder.mkdir(parents=True, exist_ok=True)
    atomic(folder / f'{index}.json', {'input': input_structure.as_dict(), 'conventional': conventional.as_dict(),
                                    'primitive': primitive.as_dict(), 'hkls': hkls, 'layers': layers})


def surface_view(root, task, record, basis, plane=None):
    from pymatgen.core import Structure
    from ..workflows.surface import (assign_layer_indices_by_z, get_surface_layer_formula, get_termination_candidates,
        make_single_slab, orthogonalize_slab_cell_and_set_vacuum, resolve_generation_hkl, surface_cell_metrics)

    if type(record) is not int or record < 0 or basis not in {'input', 'conventional', 'primitive', 'plane'}:
        raise ValueError('请选择有效的表面分析记录。')
    folder = directory(root, task)
    snapshot = folder / 'surface-cells' / f'{record}.json'
    if snapshot.resolve() != snapshot:
        raise ValueError('表面分析记录超出项目范围。')
    if not snapshot.is_file():
        raise ValueError('该分析尚未保存晶胞快照，请重新运行分析表面输入。')
    state = json.loads((folder / 'status.json').read_text(encoding='utf-8'))
    if state['operation'] != 'surface_analyze' or state['status'] != 'succeeded':
        raise ValueError('请先完成表面输入分析。')
    saved = json.loads(snapshot.read_text(encoding='utf-8'))
    if basis != 'plane':
        structure = Structure.from_dict(saved[basis])
        return {'structure': structure_view_data(structure)}
    if type(plane) is not int or not 0 <= plane < len(saved['hkls']):
        raise ValueError('请选择已分析的米勒指数。')
    conventional = Structure.from_dict(saved['conventional'])
    primitive = Structure.from_dict(saved['primitive'])
    hkl = tuple(saved['hkls'][plane])
    generation_hkl = resolve_generation_hkl(hkl, conventional, primitive, 'primitive')
    vacuum = 12.0
    terms = get_termination_candidates(primitive, generation_hkl, probe_layers=4, vacuum=vacuum)
    if not terms:
        raise ValueError(f'晶面 {hkl} 没有可预览的终止。')
    wanted = saved['layers']
    slab = make_single_slab(primitive, generation_hkl, wanted, terms[0]['shift'], vacuum, nearest_preview=True)
    slab = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=vacuum)
    _, actual = assign_layer_indices_by_z(slab)
    metrics = surface_cell_metrics(slab)
    return {'structure': {**structure_view_data(slab), 'pbc': [True, True, False]},
            'surface': {'hkl': hkl, 'generation_hkl': generation_hkl, 'layers': actual,
                        'requested_layers': wanted, 'termination': 1, 'termination_count': len(terms),
                        'top': get_surface_layer_formula(slab, 'top'), 'bottom': get_surface_layer_formula(slab, 'bottom'),
                        'vacuum_A': vacuum, **metrics}}
