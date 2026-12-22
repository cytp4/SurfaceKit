"""05/04: actual-geometry adapter for audited compressed triangle pairs.

No source file is rewritten. The existing adsorption search and VASP writer
receive finite domain sites in local (compressed) lattice coordinates.
"""
from itertools import combinations, product
from pathlib import Path
import json

import numpy as np
from pymatgen.io.vasp import Poscar

from .adsorption_coordinated import _raw, _vectors, _rotate_sites

INFO = 'surface_triangle_contraction_info.json'


def compressed_candidate_sources(project, source=None):
    from .surface import resolve_project_path
    root = resolve_project_path(project, source) if source else project.path('generated', 'surface_triangle_contraction')
    if root.is_file():
        if root.name != INFO:
            raise ValueError(f'Select a candidate directory or {INFO}.')
        paths = [root]
    else:
        paths = sorted(root.rglob(INFO))
    records = []
    for path in paths:
        data = json.loads(path.read_text(encoding='utf-8'))
        candidate = data.get('candidate', {})
        if data.get('status') != 'accepted_geometry_seed' or not candidate.get('accepted'):
            continue
        if (path.parent / 'POSCAR').is_file():
            records.append(dict(workdir=str(path.parent), candidate_id=candidate['candidate_id'],
                                delta_n=candidate.get('delta_n'), metadata_path=str(path)))
    return records


class CompressedGeometry:
    def __init__(self, slab, data):
        self.slab = slab
        self.metrics = data['candidate']['metrics']
        self.domains = self.metrics['domains']
        if len(self.domains) != 2:
            raise ValueError('Two audited compressed domains are required.')
        self.provenance = ['deeper_layer'] * len(slab)
        self.raw = []
        self.bases = []
        self.audit = []
        for domain, region, frame in zip(self.domains,
                ('shifted_interior', 'unshifted_interior'),
                ('boundary_shifted_side', 'boundary_unshifted_side')):
            ids = np.asarray(domain['output_indices_1based'], int) - 1
            points = np.asarray(domain['target_cart_A'], float)
            if len(points) != len(ids) or np.max(np.linalg.norm(
                    _vectors(slab, np.zeros(3), slab.cart_coords[ids] - points), axis=1)) > 1e-5:
                raise ValueError('POSCAR no longer matches audited compressed domain coordinates; regenerate the source.')
            grid = domain.get('integer_grid_indices')
            if grid is None:
                # Older paired-core files: recover integer coordinates from the
                # recorded compressed primitive basis, never from cell area.
                basis = np.array([data['analysis']['basis_u_cart_A'], data['analysis']['basis_v_cart_A']])
                basis *= float(domain['common_scale'])
                uv = np.linalg.lstsq(basis.T, (points-points[0]).T, rcond=None)[0].T
                grid = np.rint(uv)
            grid = np.asarray(grid, float)
            fit, _, rank, _ = np.linalg.lstsq(np.column_stack((np.ones(len(grid)), grid)), points, rcond=None)
            residual = float(np.max(np.linalg.norm(np.column_stack((np.ones(len(grid)), grid)) @ fit-points, axis=1)))
            if rank != 3 or residual > 1e-5:
                raise ValueError('Compressed domain is not a regular audited triangular lattice.')
            basis = fit[1:]
            lengths = np.linalg.norm(basis, axis=1)
            if abs(lengths[0]-lengths[1]) > 1e-5 or abs(np.dot(*basis)/np.prod(lengths)-.5) > 1e-5:
                raise ValueError('Compressed integer basis must be a 60-degree triangular lattice.')
            self.bases.append(basis)
            self.audit.append(dict(domain=domain['domain'], local_basis_cart_A=basis.tolist(),
                local_origin_cart_A=fit[0].tolist(), grid_residual_A=residual,
                common_scale=domain['common_scale'], nearest_neighbor_A=float(lengths[0])))
            # Enumerate actual finite-domain elementary edges/triangles. No
            # artificial periodic extension of a shrunken primitive lattice.
            d = float(lengths[0])
            distance = np.linalg.norm(points[:, None]-points[None, :], axis=2)
            neighbors = np.abs(distance-d) < 1e-5
            # Added regular edge rows can turn a former core perimeter atom
            # into an interior atom. Use the occupied domain, not the original
            # n-triangle perimeter, to identify its present boundary frame.
            for index, degree in zip(ids, neighbors.sum(axis=1)):
                self.provenance[index] = region if degree == 6 else frame
            supports = [(i,) for i in range(len(ids))]
            supports += [(i,j) for i,j in combinations(range(len(ids)),2) if neighbors[i,j]]
            supports += [(i,j,k) for i in range(len(ids)) for j,k in combinations(np.flatnonzero(neighbors[i]),2)
                         if i<j<k and neighbors[j,k]]
            for selected in supports:
                kind = {1:'ontop',2:'bridge',3:'hollow'}[len(selected)]
                site = _raw(points[list(selected)].mean(axis=0), ids[list(selected)], region, kind)
                site['frac_coord'] = slab.lattice.get_fractional_coords(site['cart_coord']).tolist()
                site['template_uv'] = grid[list(selected)].mean(axis=0).tolist()
                self.raw.append(site)
        if abs(self.audit[0]['nearest_neighbor_A']-self.audit[1]['nearest_neighbor_A']) > 1e-5:
            raise ValueError('The two compressed domains must share the audited common scale.')
        for channel in self.metrics['channels']:
            for key, points_key in (('inner_output_indices_1based','inner_points_cart_A'),
                                    ('outer_output_indices_1based','paired_points_cart_A')):
                ids=np.asarray(channel[key],int)-1
                points=np.asarray(channel[points_key],float)
                if len(ids)!=len(points) or np.max(np.linalg.norm(_vectors(slab,np.zeros(3),slab.cart_coords[ids]-points),axis=1))>1e-5:
                    raise ValueError('Channel support coordinates do not match the audited POSCAR.')
        # Every top atom needs explicit provenance, including vertex decoration.
        for i, label in enumerate(data['candidate']['labels']):
            if label != 'fixed_subsurface' and self.provenance[i] == 'deeper_layer':
                self.provenance[i] = 'boundary'

    def domain_sites(self):
        return self.raw

    def domain_context(self, context, region):
        basis = self.bases[0 if region == 'shifted_interior' else 1]
        return {**context, 'basis_u_cart_A':basis[0], 'basis_v_cart_A':basis[1]}

    def domain_patterns(self, context, region, require_c3=True):
        from .adsorption import _strict_domain_site_membership, _c3_site_orbits
        groups = {}
        for raw in self.raw:
            if raw['region'] != region or raw['raw_site_type'] != 'hollow':
                continue
            if not _strict_domain_site_membership(raw, self.provenance, region)[0]:
                continue
            uv = np.array(raw['template_uv'])
            offset = uv % 1
            offset[np.isclose(offset,1)|np.isclose(offset,0)] = 0
            integer = np.rint(uv-offset).astype(int)
            key = (*np.round(offset,6), int(integer[0]-integer[1])%3)
            groups.setdefault(key, []).append({**raw, 'template_phase':list(key),
                'template_integer_coordinate':integer.tolist(), 'template_lattice_residual_A':0.,
                'domain_coverage':'sqrt3xsqrt3_R30'})
        return [dict(phase=list(key), targets=sites) for key,sites in sorted(groups.items())
                if not require_c3 or sum(map(len,_c3_site_orbits(self.slab,sites,context))) == len(sites)]

    def edge_layouts(self, context):
        a,b = self.slab.lattice.matrix[:2]
        normal = np.cross(a,b); normal /= np.linalg.norm(normal)
        x = a / np.linalg.norm(a); basis = np.array([x,np.cross(normal,x)])
        vertices = (np.array(self.domains[0]['vertices_cart_A'])-context['center_cart_A']) @ basis.T
        segments = [c for c in self.metrics['channels'] if c.get('side') == 1]
        pools = []
        for channel in segments:
            left = np.array(channel['inner_points_cart_A'])
            right = np.array(channel['paired_points_cart_A'])
            li = np.array(channel['inner_output_indices_1based'])-1
            ri = np.array(channel['outer_output_indices_1based'])-1
            tangent = np.array(channel['tangent_cart'])
            choices = []
            for phase in range(3):
                starts = list(range(phase,len(left)-1,3))
                if not starts: continue
                for first in range(len(right)-1):
                    sites=[]; anchors=[]
                    for k,i in enumerate(starts):
                        j=first+3*k
                        if j+1>=len(right): break
                        lt=left[i:i+2]@tangent; rt=right[j:j+2]@tangent
                        if min(max(lt),max(rt))-max(min(lt),min(rt))<=1e-6: break
                        point=np.concatenate((left[i:i+2],right[j:j+2])).mean(axis=0)
                        sites.append(_raw(point,[li[i],li[i+1],ri[j],ri[j+1]],'boundary','four_support'))
                        if k<len(starts)-1: anchors.append((int(li[i+2]),int(ri[j+2])))
                    else:
                        choices.append((phase,first,sites,anchors))
            pools.append(choices)
        layouts=[]
        for choices in product(*pools) if pools else []:
            raw=[s for _,_,sites,_ in choices for s in sites]
            pairs=[]
            for _,_,_,anchors in choices:
                for i,j in anchors:
                    for _ in range(3):
                        pairs.append((i,j)); i,j=int(context['mapping'][i]),int(context['mapping'][j])
            layouts.append(dict(phase=[v[0] for v in choices],outer_start=[v[1] for v in choices],
                                sites=_rotate_sites(raw,context),skipped_pairs=pairs))
        return layouts,vertices,basis

    def boundary_sites(self):
        from .adsorption import _local_boundary_lateral_sites
        return _local_boundary_lateral_sites(self.slab,self.provenance)


def load_compressed_source(project, source):
    from .surface import resolve_project_path
    from ..vasp import validate_vacuum_axis_for_structure
    path=resolve_project_path(project,source)
    path=path if path.is_file() else path/INFO
    data=json.loads(path.read_text(encoding='utf-8'))
    if data.get('status')!='accepted_geometry_seed' or not data.get('candidate',{}).get('accepted'):
        raise ValueError('Only accepted compressed candidates are adsorption sources, not diagnostic structures.')
    poscar=Poscar.from_file(path.parent/'POSCAR',check_for_potcar=False)
    slab=poscar.structure
    validate_vacuum_axis_for_structure(slab, 'c')
    geometry=CompressedGeometry(slab,data)
    candidate={**data['candidate'],'provenance':geometry.provenance}
    metadata={**data,'candidate':candidate,'compressed_domain_audit':geometry.audit,
        'registry_domain_analysis':dict(strict_c3=True,
            c3_center=dict(center_cart_A=geometry.domains[0]['center_cart_A']),
            basis_u_cart_A=geometry.bases[0][0].tolist(),basis_v_cart_A=geometry.bases[0][1].tolist(),
            d_nn_A=geometry.audit[0]['nearest_neighbor_A'])}
    from .adsorption import _strict_c3_context
    from .surface_slip import _c3_mapping
    context=_strict_c3_context(slab,geometry.provenance,metadata)
    if context['mapping_residual_A']>1e-5:
        raise ValueError('Compressed source must retain exact C3, including region labels.')
    flags=poscar.selective_dynamics
    _c3_mapping(slab,slab.cart_coords,context['center_cart_A'],tolerance_A=1e-5,
                keys=[f'{s.species_string}:{tuple(flags[i]) if flags is not None else "free"}' for i,s in enumerate(slab)])
    return dict(workdir=path.parent,metadata_path=path,metadata=metadata,candidate=candidate,
        structure=slab,provenance=geometry.provenance,structure_path=path.parent/'POSCAR',source_poscar=poscar,
        source_structure_policy='audited_poscar',relaxed_source=False,source_relaxation='geometry_seed',
        warnings=['Compressed-domain local lattices; original substrate coordinates are unchanged.'],geometry=geometry)


def generate_compressed_boundary_adsorption(project, source, **settings):
    from .adsorption import generate_boundary_aware_adsorption
    if settings.get('source_structure_policy','audited_poscar')!='audited_poscar':
        raise ValueError('Compressed adsorption uses the audited POSCAR, not CONTCAR.')
    settings.setdefault('output_root',project.path('generated','adsorption','compressed_boundary'))
    settings.setdefault('bond_length_mode','radius_scan')
    settings['pre_relax']=False
    settings.setdefault('boundary_orbit_count',1 if not any(k in settings for k in
        ('shifted_recipe','unshifted_recipe','boundary_adsorbate_count','boundary_orbit_count')) else None)
    result=generate_boundary_aware_adsorption(project,source,_source_adapter=load_compressed_source,**settings)
    result['source_geometry']='compressed_triangle_pair'
    return result


def generate_compressed_adsorption_batch(project, sources, **settings):
    from .adsorption_boundary_batch import generate_boundary_adsorption_batch
    settings.setdefault('output_root',project.path('generated','adsorption','compressed_boundary'))
    return generate_boundary_adsorption_batch(project,sources,_generator=generate_compressed_boundary_adsorption,**settings)
