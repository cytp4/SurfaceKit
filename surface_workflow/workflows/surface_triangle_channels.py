"""Surface 06: two exact scaled triangular domains separated by empty channels.

No atom-wise optimizer is used. Geometry, occupancy and source assignment are
separate steps; source atoms on the unshifted triangle are protected first.
"""
from __future__ import annotations

import itertools
import math
import time
from typing import Any

import numpy as np
from scipy.optimize import linear_sum_assignment

from .surface_slip import (
    _c3_mapping, _c3_orbits, _c3_rotation, _distance_matrix_2d_pbc,
    _mic_vector, _select_exact_c3_triangle_sites, _validate_c3_compatible_centers,
    analyze_close_packed_surface,
)


def triangle_grid(n, center, u, v, sign, scale=1.0):
    indices = [(i, j) for i in range(n) for j in range(n-i)]
    points = np.asarray([center + sign*scale*((n-1)*(u+v)/3-i*u-j*v) for i,j in indices])
    sides = [[k for k,(i,j) in enumerate(indices) if predicate(i,j)] for predicate in
             (lambda i,j: i==0, lambda i,j: j==0, lambda i,j: i+j==n-1)]
    vertices = [indices.index(pair) for pair in ((0,0),(n-1,0),(0,n-1))]
    return dict(points=points, indices=indices, sides=sides, vertices=vertices, n=n,
                center=np.asarray(center), sign=sign, scale=scale)


def _clip(polygon, first, last, inside=True):
    """Clip a convex CCW polygon against one directed line in 2D."""
    if len(polygon) < 3: return np.empty((0,2))
    edge=last-first
    values=edge[0]*(polygon[:,1]-first[1])-edge[1]*(polygon[:,0]-first[0])
    if not inside: values=-values
    result=[]
    for k, p in enumerate(polygon):
        q=polygon[(k+1)%len(polygon)]; a=values[k]; b=values[(k+1)%len(polygon)]
        if a>=-1e-10: result.append(p)
        if (a>=0)!=(b>=0) and abs(a-b)>1e-14: result.append(p+(q-p)*a/(a-b))
    return np.asarray(result).reshape(-1,2)


def _area(polygon):
    return .5*abs(float(np.sum(polygon[:,0]*np.roll(polygon[:,1],-1)-polygon[:,1]*np.roll(polygon[:,0],-1)))) if len(polygon)>=3 else 0.0


def _ccw(polygon):
    from scipy.spatial import ConvexHull
    return np.asarray(polygon)[ConvexHull(polygon).vertices]


def _subtract(polygon, cutter):
    inside=polygon
    outside=[]
    for a,b in zip(cutter,np.roll(cutter,-1,axis=0)):
        piece=_clip(inside,a,b,False)
        if _area(piece)>1e-9: outside.append(piece)
        inside=_clip(inside,a,b,True)
        if _area(inside)<1e-9: break
    return outside


def _inside(points, polygon, margin=1e-7):
    if not len(points): return np.zeros(0,dtype=bool)
    cross=[]
    for a,b in zip(polygon,np.roll(polygon,-1,axis=0)):
        edge=b-a
        if np.linalg.norm(edge)<1e-10: continue
        cross.append((edge[0]*(points[:,1]-a[1])-edge[1]*(points[:,0]-a[0]))/np.linalg.norm(edge))
    return np.min(cross,axis=0)>margin if cross else np.zeros(len(points),dtype=bool)


def channel_geometry(source, inner, outer, normal, dnn):
    """Pair three facing rows over periodic images; return explicit empty bands."""
    matrix=np.asarray(source.lattice.matrix)
    records=[]
    for side, ids in enumerate(inner['sides']):
        row=inner['points'][ids]
        tangent=row[-1]-row[0]; length=np.linalg.norm(tangent); tangent/=length
        outward=np.cross(tangent,normal)
        if np.dot(outward,inner['center']-row[0])>0: outward=-outward
        choices=[]
        for ia,ib in itertools.product(range(-2,3),repeat=2):
            image=ia*matrix[0]+ib*matrix[1]
            for other_side, js in enumerate(outer['sides']):
                other=outer['points'][js]+image
                direction=other[-1]-other[0]; direction/=np.linalg.norm(direction)
                if abs(np.dot(direction,tangent))<1-1e-8: continue
                if np.dot(outer['center']+image-other[0],outward)<=1e-7: continue
                gap=float(np.mean((other-row[0])@outward))
                if gap<=1e-7: continue
                along=(other-row[0])@tangent
                if min(along)>1e-6 or max(along)<length-1e-6: continue
                order=np.argsort(along); other=other[order]; js=[js[k] for k in order]
                if len(js)<len(ids): continue
                # A contiguous subsequence enforces order-preserving pairing.
                start=min(range(len(js)-len(ids)+1),key=lambda k: float(np.sum(((other[k:k+len(ids)]-row)@tangent)**2)))
                paired=other[start:start+len(ids)]
                slip=(paired-row)@tangent
                rectangle=[]
                for k in range(len(ids)-1):
                    across=paired[k]-row[k]
                    edge=row[k+1]-row[k]
                    rectangle.append(abs(float(np.dot(across,edge)))/(np.linalg.norm(across)*np.linalg.norm(edge)))
                corners=np.array([row[0],row[-1],other[-1],other[0]])
                choices.append((gap,float(np.sqrt(np.mean(slip**2))),ia,ib,other_side,dict(
                    side=side+1, outer_side=other_side+1, outer_image=[ia,ib],
                    width_A=gap, width_ratio_g0=gap/(2*dnn/np.sqrt(3)),
                    normal_width_spread_A=float(np.ptp((paired-row)@outward)),
                    tangential_rms_A=float(np.sqrt(np.mean(slip**2))),
                    tangential_max_A=float(np.max(np.abs(slip))),
                    rectangle_cosine_max=max(rectangle,default=0),
                    inner_target_indices=ids, outer_target_indices=js[start:start+len(ids)],
                    paired_points_cart_A=paired.tolist(), inner_points_cart_A=row.tolist(),
                    polygon_cart_A=corners.tolist(), tangent_cart=tangent.tolist(), outward_cart=outward.tolist())))
        if not choices: raise ValueError(f'channel_{side+1}: no facing outer row covers the full inner side')
        records.append(min(choices,key=lambda c:c[:5])[-1])
    return records


def _empty_partition(source, inner, outer, channels, basis, dnn, high):
    """Partition the periodic cell before occupancy decisions: domains, bands, junctions."""
    matrix=np.asarray(source.lattice.matrix)
    cell2=matrix[:2]@basis.T
    cell=_ccw(np.array([[0.,0.],cell2[0],cell2[0]+cell2[1],cell2[1]]))
    # Coordinates are wrapped by domain center before replication so that every
    # image intersecting the central cell is covered without origin assumptions.
    cutters=[]
    for grid in (inner,outer):
        frac=source.lattice.get_fractional_coords(grid['center'])
        shift=np.floor(frac[:2])@matrix[:2]
        for ia,ib in itertools.product(range(-2,3),repeat=2):
            cutters.append(_ccw((grid['points'][grid['vertices']]-shift+ia*matrix[0]+ib*matrix[1])@basis.T))
    empty=[cell]
    for cutter in cutters:
        empty=[part for poly in empty for part in _subtract(poly,cutter)]
    domain_empty_area=sum(_area(poly) for poly in empty)
    domain_area=sum(_area(_ccw(grid['points'][grid['vertices']]@basis.T)) for grid in (inner,outer))
    junctions=list(empty)
    for channel in channels:
        polygon=np.asarray(channel['polygon_cart_A'])
        shift=np.floor(source.lattice.get_fractional_coords(polygon.mean(axis=0))[:2])@matrix[:2]
        for ia,ib in itertools.product(range(-2,3),repeat=2):
            cutter=_ccw((polygon-shift+ia*matrix[0]+ib*matrix[1])@basis.T)
            junctions=[part for poly in junctions for part in _subtract(poly,cutter)]
    # Junctions are allowed only near the analytically fixed domain vertices;
    # their mask cannot be expanded after seeing a vacancy or a failed audit.
    vertices=np.vstack([grid['points'][grid['vertices']] for grid in (inner,outer)])
    largest=0.0
    for polygon in junctions:
        points=polygon@basis+np.dot(inner['center'],np.cross(basis[0],basis[1]))*np.cross(basis[0],basis[1])
        midpoint=points.mean(axis=0)
        nearby=np.array([midpoint+_mic_vector(source,midpoint,p) for p in vertices])
        # A convex polygon whose vertices lie in one disk lies entirely in it.
        # This is a conservative coverage certificate, not a sampling heuristic.
        radius=min(float(np.max(np.linalg.norm(points-p,axis=1))) for p in nearby)
        largest=max(largest,radius)
    return dict(junction_polygons_plane_A=[p.tolist() for p in junctions],
                empty_area_A2=domain_empty_area, junction_area_A2=sum(_area(p) for p in junctions),
                cell_area_A2=_area(cell), domain_area_sum_A2=domain_area,
                domain_overlap_area_A2=max(0.,domain_area-(_area(cell)-domain_empty_area)),
                maximum_junction_vertex_distance_A=largest,
                junction_vertex_radius_limit_A=high*2*dnn/np.sqrt(3),
                plane_basis_cart=basis.tolist())


def assign_source(source, top, inner_unscaled, outer_unscaled, center):
    """Protect every original outer-domain site; match remaining whole orbits."""
    xyz=np.asarray(source.cart_coords)[top]
    keys=[source[i].species_string+repr(sorted((k,str(v)) for k,v in source[i].properties.items())) for i in top]
    smap,_=_c3_mapping(source,xyz,center,tolerance_A=1e-6,keys=keys)
    bdist=_distance_matrix_2d_pbc(source,outer_unscaled['points'],xyz)
    bmap=np.argmin(bdist,axis=1)
    if len(set(bmap))!=len(bmap) or np.max(bdist[np.arange(len(bmap)),bmap])>1e-6:
        raise ValueError('outer_uncontracted_grid_is_not_the_unshifted_source_registry')
    protected=set(int(i) for i in bmap)
    sorbits=[o for o in _c3_orbits(smap) if not set(o)&protected]
    amap,_=_c3_mapping(source,inner_unscaled['points'],center,tolerance_A=1e-6)
    aorbits=_c3_orbits(amap)
    costs=np.full((len(aorbits),len(sorbits)),np.inf)
    phases={}
    for i,orbit in enumerate(aorbits):
        tt=[orbit[0],amap[orbit[0]],amap[amap[orbit[0]]]][:len(orbit)]
        for j,src in enumerate(sorbits):
            if len(src)!=len(orbit): continue
            options=[]
            for first in src:
                ss=[first,smap[first],smap[smap[first]]][:len(src)]
                distances=[_mic_vector(source,xyz[a],inner_unscaled['points'][b]) for a,b in zip(ss,tt)]
                options.append((sum(float(np.dot(p,p)) for p in distances),ss))
            value,ss=min(options,key=lambda x:x[0]); costs[i,j]=value; phases[i,j]=(ss,tt)
    rows,cols=linear_sum_assignment(costs)
    if len(rows)!=len(aorbits): raise ValueError('insufficient_source_orbits_for_complete_inner_triangle')
    inner_map={}
    for i,j in zip(rows,cols):
        ss,tt=phases[i,j]
        inner_map.update({b:top[a] for a,b in zip(ss,tt)})
    outer_map={i:top[int(j)] for i,j in enumerate(bmap)}
    used=set(inner_map.values())|set(outer_map.values())
    deleted=set(top)-used
    deleted_orbits=[[top[i] for i in orbit] for orbit in _c3_orbits(smap) if {top[i] for i in orbit}<=deleted]
    if {i for orbit in deleted_orbits for i in orbit}!=deleted: raise ValueError('deletion_would_split_C3_orbit')
    # A source atom strictly inside the target's pre-contraction domain cannot
    # be sacrificed just to improve assignment cost. Boundary channel atoms may.
    normal=np.cross(source.lattice.matrix[0],source.lattice.matrix[1]);normal/=np.linalg.norm(normal)
    e1=np.asarray(source.lattice.matrix[0]);e1=e1/np.linalg.norm(e1);basis=np.array([e1,np.cross(normal,e1)])
    polygon=_ccw(inner_unscaled['points'][inner_unscaled['vertices']]@basis.T)
    for i in deleted:
        p=center+_mic_vector(source,center,source[i].coords)
        if _inside(np.array([p@basis.T]),polygon)[0]: raise ValueError('protected_inner_source_atom_would_be_deleted')
    # A channel may remove local row segments, never a complete periodic row.
    origin=inner_unscaled['points'][inner_unscaled['indices'].index((0,0))]
    u=inner_unscaled['points'][inner_unscaled['indices'].index((1,0))]-origin
    v=inner_unscaled['points'][inner_unscaled['indices'].index((0,1))]-origin
    for step in (u,v,v-u):
        dist=_distance_matrix_2d_pbc(source,xyz+step,xyz)
        permutation=np.argmin(dist,axis=1)
        if len(set(permutation))!=len(top) or np.max(dist[np.arange(len(top)),permutation])>1e-6:
            raise ValueError('source_top_layer_is_not_a_complete_periodic_regular_grid')
        pending=set(range(len(top)))
        while pending:
            cycle=[];i=min(pending)
            while i not in cycle:
                cycle.append(i);pending.discard(i);i=int(permutation[i])
            if {top[i] for i in cycle}<=deleted:
                raise ValueError('deletion_would_remove_a_complete_periodic_row')
    return inner_map,outer_map,deleted,deleted_orbits


def audit_channels(source, candidate, mapping, top, second, inner, outer,
                   inner_map, outer_map, channels, partition, center, dnn, bounds):
    """Re-audit output coordinates, not objective values or the construction flags."""
    from .surface_triangle_contraction import _radius
    errors=[]
    domain_records=[]
    all_top=[]
    for name,grid,assignment in (('inner',inner,inner_map),('outer',outer,outer_map)):
        ids=[mapping[str(assignment[k]+1)]-1 for k in range(len(grid['points']))]
        points=candidate.cart_coords[ids]
        residual=max(float(np.linalg.norm(_mic_vector(candidate,p,q))) for p,q in zip(points,grid['points']))
        if residual>1e-6: errors.append(f'{name}_regular_grid_deformed: {residual:.8g} A')
        # Nearest-neighbor topology is derived from integer lattice coordinates.
        index={pair:k for k,pair in enumerate(grid['indices'])}
        lengths=[]
        for k,(i,j) in enumerate(grid['indices']):
            for neighbor in ((i+1,j),(i,j+1),(i+1,j-1)):
                if neighbor in index: lengths.append(candidate.get_distance(ids[k],ids[index[neighbor]]))
        if not lengths or max(abs(v-grid['scale']*dnn) for v in lengths)>1e-6:
            errors.append(f'{name}_common_scale_or_neighbor_order_failed')
        domain_records.append(dict(domain=name,edge_atom_count=grid['n'],atom_count=len(ids),
            output_indices_1based=[i+1 for i in ids], source_indices_1based=[assignment[k]+1 for k in range(len(ids))],
            integer_grid_indices=[list(v) for v in grid['indices']],target_cart_A=grid['points'].tolist(),
            vertices_cart_A=grid['points'][grid['vertices']].tolist(),center_cart_A=grid['center'].tolist(),
            grid_residual_A=residual,common_scale=grid['scale'],
            minimum_internal_neighbor_A=min(lengths,default=None),maximum_internal_neighbor_A=max(lengths,default=None)))
        all_top.extend(ids)
    if len(set(all_top))!=len(all_top): errors.append('domains_overlap_in_occupancy')
    if len(candidate)!=len(source)-len(top)+len(all_top): errors.append('unexpected_atoms_outside_the_two_domains')
    if partition['domain_overlap_area_A2']>1e-6: errors.append('domain_polygons_overlap_or_self_overlap')
    distances=_distance_matrix_2d_pbc(candidate,candidate.cart_coords[all_top]);np.fill_diagonal(distances,np.inf)
    min_top=float(np.min(distances))
    if min_top<.75*dnn-1e-8: errors.append(f'top_short_contact: {min_top:.6f} < {.75*dnn:.6f} A')
    second_out=[mapping[str(i+1)]-1 for i in second]
    between=_distance_matrix_2d_pbc(candidate,candidate.cart_coords[all_top],candidate.cart_coords[second_out])
    old=float(np.min(_distance_matrix_2d_pbc(source,source.cart_coords[top],source.cart_coords[second])))
    floors=np.maximum(.75*old,.8*(np.array([_radius(candidate[i].specie) for i in all_top])[:,None]
                                 +np.array([_radius(candidate[i].specie) for i in second_out])[None,:]))
    if np.any(between<floors-1e-8): errors.append('top_second_short_contact')
    keys=[site.species_string+repr(sorted((k,str(v)) for k,v in site.properties.items())) for site in candidate]
    try:
        _,residual=_c3_mapping(candidate,candidate.cart_coords,center,tolerance_A=1e-6,keys=keys)
    except ValueError as exc: residual=None;errors.append('final_C3_mapping: '+str(exc))
    # Recompute channel rows from actual positions, retaining the unwrapped images.
    actual=[]
    for grid,assignment in ((inner,inner_map),(outer,outer_map)):
        points=np.array([p+_mic_vector(candidate,p,candidate[mapping[str(assignment[k]+1)]-1].coords) for k,p in enumerate(grid['points'])])
        actual.append(dict(grid,points=points))
    normal=np.cross(source.lattice.matrix[0],source.lattice.matrix[1]);normal/=np.linalg.norm(normal)
    try: checked=channel_geometry(candidate,*actual,normal,dnn)
    except ValueError as exc: checked=[];errors.append(str(exc))
    basis=np.asarray(partition['plane_basis_cart'])
    matrix=np.asarray(candidate.lattice.matrix)
    widths=[]
    for channel in checked:
        width=channel['width_A']; widths.append(width)
        if not bounds[0]-1e-8<=channel['width_ratio_g0']<=bounds[1]+1e-8:
            errors.append(f"channel_{channel['side']}_width_out_of_range: {channel['width_ratio_g0']:.6f} g0")
        polygon=_ccw(np.asarray(channel['polygon_cart_A'])@basis.T)
        centroid=np.mean(channel['polygon_cart_A'],axis=0)
        points=np.array([centroid+_mic_vector(candidate,centroid,candidate[i].coords) for i in all_top])
        occupied=set()
        for ia,ib in itertools.product((-1,0,1),repeat=2):
            flags=_inside((points+ia*matrix[0]+ib*matrix[1])@basis.T,polygon)
            occupied.update(all_top[i]+1 for i in np.flatnonzero(flags))
        channel['occupied_output_indices_1based']=sorted(occupied)
        channel['occupancy']=len(occupied)
        if occupied: errors.append(f"channel_{channel['side']}_not_empty")
        channel['inner_output_indices_1based']=[mapping[str(inner_map[i]+1)] for i in channel['inner_target_indices']]
        channel['outer_output_indices_1based']=[mapping[str(outer_map[i]+1)] for i in channel['outer_target_indices']]
    if widths and np.ptp(widths)>1e-6: errors.append('three_channel_widths_not_C3_equal')
    wrapped=candidate.cart_coords[all_top].copy()
    wrapped-=np.floor(candidate.lattice.get_fractional_coords(wrapped)[:,:2])@matrix[:2]
    junction_occupied=set()
    for polygon in partition['junction_polygons_plane_A']:
        for ia,ib in itertools.product((-1,0,1),repeat=2):
            flags=_inside((wrapped+ia*matrix[0]+ib*matrix[1])@basis.T,np.asarray(polygon))
            junction_occupied.update(all_top[i]+1 for i in np.flatnonzero(flags))
    if junction_occupied: errors.append('channel_junction_not_empty')
    if partition['maximum_junction_vertex_distance_A']>partition['junction_vertex_radius_limit_A']+1e-6:
        errors.append('unexplained_empty_region_outside_channel_vertex_zones')
    # Fixed layers and source attributes are independent hard invariants.
    for i in set(range(len(source)))-set(top):
        j=mapping[str(i+1)]-1
        if not np.array_equal(source[i].frac_coords,candidate[j].frac_coords): errors.append('fixed_lower_layer_moved');break
    if not np.array_equal(source.lattice.matrix,candidate.lattice.matrix): errors.append('lattice_changed')
    for key,new_index in mapping.items():
        if new_index is not None:
            original=source[int(key)-1]; output=candidate[new_index-1]
            if original.species!=output.species or repr(original.properties)!=repr(output.properties):
                errors.append('source_element_or_site_properties_changed');break
    return dict(valid=not errors,validation_errors=errors,domains=domain_records,channels=checked,
                empty_partition=partition,minimum_top_top_A=min_top,minimum_top_second_A=float(np.min(between)),
                junction_occupancy=len(junction_occupied),
                top_top_hard_floor_A=.75*dnn,top_second_hard_floor_min_A=float(np.min(floors)),
                final_C3_residual_A=residual,symmetry_class='strict_C3' if residual is not None else 'C3_failed',
                common_scale=inner['scale'],total_edited_atoms=len(source)-len(candidate),
                inner_source_indices_1based=domain_records[0]['source_indices_1based'],
                outer_source_indices_1based=domain_records[1]['source_indices_1based'],
                channel_width_reference_A=2*dnn/np.sqrt(3),channel_width_ratio_bounds=list(bounds),
                intentional_channels_exempt_from_cross_gap_connectivity=True)


def paired_triangle_candidates(source, *, center_atom, edge_atom_count, orientation,
                               compression_fractions, translation_branch, outer_edge_atom_count,
                               channel_width_ratio_bounds, layer_tolerance_A, progress_callback=None):
    from .surface_triangle_contraction import (
        SurfaceTriangleContractionCandidate,SurfaceTriangleContractionEnsemble,
        _compatible_translations,_make_structure,_source_geometry_fingerprint,
    )
    started=time.monotonic();done=0;attempts=[];accepted=[];diagnostics=[]
    if orientation not in ('up','down') or int(edge_atom_count)!=edge_atom_count or edge_atom_count<3:
        raise ValueError('orientation must be up/down and edge_atom_count an integer >=3')
    fractions=tuple(dict.fromkeys(float(x) for x in compression_fractions))
    if not fractions or any(not np.isfinite(x) or not 0<=x<=.30 for x in fractions): raise ValueError('compression_fractions must be in 0..0.30')
    bounds=tuple(float(x) for x in channel_width_ratio_bounds)
    if len(bounds)!=2 or not all(np.isfinite(bounds)) or not 0<bounds[0]<=bounds[1]: raise ValueError('invalid channel_width_ratio_bounds')
    branches=(1,2) if translation_branch=='auto' else (int(translation_branch),)
    if any(b not in (1,2) for b in branches): raise ValueError('translation_branch must be auto, 1 or 2')
    total=0
    def progress(stage,**extra):
        if progress_callback:
            elapsed=time.monotonic()-started
            progress_callback(dict(stage=stage,completed=done,total_upper_bound=total,accepted=len(accepted),
                provisional=len(diagnostics),rejected=done-len(accepted)-len(diagnostics),elapsed_seconds=elapsed,
                skipped=params['trial_counts']['skipped'] if stage=='complete' else 0,
                eta_seconds=elapsed/done*max(0,total-done) if done and stage!='complete' else None,**extra))
    progress('preflight')
    analysis=analyze_close_packed_surface(source,layer_tolerance_A)
    top=[i-1 for i in analysis['top_indices_1based']];second=[i-1 for i in analysis['second_indices_1based']]
    if center_atom-1 not in top: raise ValueError('center_atom must identify a top-layer atom')
    if len({source[i].species_string for i in top})!=1: raise ValueError('paired triangles currently require a single-element top layer')
    dnn=analysis['d_nn_A'];u=np.asarray(analysis['basis_u_cart_A']);v=np.asarray(analysis['basis_v_cart_A'])
    normal=np.cross(u,v);normal/=np.linalg.norm(normal);basis=np.array([u/dnn,np.cross(normal,u/dnn)])
    maximum=int((math.sqrt(1+8*(len(top)-edge_atom_count*(edge_atom_count+1)//2))-1)//2) if len(top)>edge_atom_count*(edge_atom_count+1)//2 else 0
    if maximum<3: raise ValueError('insufficient atoms for a second solid triangle')
    if outer_edge_atom_count=='max': sizes=list(range(maximum,2,-1))
    else:
        m=int(outer_edge_atom_count)
        if not 3<=m<=maximum: raise ValueError(f'outer_edge_atom_count must be 3..{maximum} or max')
        sizes=[m]
    centers,failures=_validate_c3_compatible_centers(source,analysis,center_atom-1,'auto')
    templates=[]
    for branch in branches:
        slip=np.asarray(analysis['slip_vectors_cart_A'][0])*(1 if branch==1 else -1)
        target=source.cart_coords[top]+slip
        for option in centers:
            center=np.asarray(option['center_cart_A'])
            try:
                _select_exact_c3_triangle_sites(source,target,center,u,v,orientation,edge_atom_count,1e-6)
                _c3_mapping(source,source.cart_coords,center,tolerance_A=1e-6,keys=[s.species_string for s in source])
                templates.append((branch,slip,option,center))
            except ValueError as exc: failures.append(str(exc))
    if not templates: raise ValueError('No complete target triangle: '+' | '.join(failures))
    translations=[np.zeros(3),*_compatible_translations(source)]
    total=len(sizes)*len(fractions)*len(templates)*len(translations)
    params=dict(source_geometry_sha256=_source_geometry_fingerprint(source),construction_mode='paired_triangle_channels',
        center_atom_1based=center_atom,edge_atom_count=edge_atom_count,orientation=orientation,
        compression_fractions=list(fractions),translation_branch=translation_branch,
        outer_edge_atom_count=outer_edge_atom_count,outer_size_upper_bound=maximum,
        channel_width_ratio_bounds=list(bounds),channel_width_reference_A=2*dnn/np.sqrt(3),
        center_type=templates[0][2]['center_type'],center_cart_A=templates[0][3].tolist(),
        translation_vectors_cart_A=[x[1].tolist() for x in templates],inner_indices_1based=[],outer_frame_indices_1based=[],
        deletion_policy='complete_orbits_in_predeclared_channels_and_vertex_junctions; no additions',
        compression_definition='two exact lattices with the same scale; no atom-wise relaxation',
        layer_tolerance_A=layer_tolerance_A)
    ensemble=SurfaceTriangleContractionEnsemble(analysis,params,accepted,diagnostics,attempts)
    sign=1 if orientation=='up' else -1
    for m in sizes:
        for branch,slip,option,center in templates:
            a0=triangle_grid(edge_atom_count,center,u,v,sign)
            for location,translation in enumerate(translations):
                b0=triangle_grid(m,center+translation,u,v,-sign)
                for compression in fractions:
                    event=dict(outer_n=m,branch=branch,outer_position_class=location,compression_fraction=compression)
                    progress('construct',**event)
                    a=triangle_grid(edge_atom_count,center,u,v,sign,1-compression)
                    b=triangle_grid(m,center+translation,u,v,-sign,1-compression)
                    try:
                        if compression>.25+1e-10:
                            raise ValueError(f'inner_and_outer_short_contact: scale {1-compression:.6f} < 0.750000 dNN; request not clamped')
                        channels=channel_geometry(source,a,b,normal,dnn)
                        if any(not bounds[0]-1e-8<=c['width_ratio_g0']<=bounds[1]+1e-8 for c in channels):
                            raise ValueError('channel_width_out_of_range: '+str([round(c['width_ratio_g0'],6) for c in channels])+' g0')
                        imap,omap,deleted,orbits=assign_source(source,top,a0,b0,center)
                        partition=_empty_partition(source,a,b,channels,basis,dnn,bounds[1])
                        xyz=np.asarray(source.cart_coords).copy()
                        for grid,assignment in ((a,imap),(b,omap)):
                            for k,i in assignment.items(): xyz[i]=grid['points'][k]
                        output,mapping=_make_structure(source,xyz,deleted,[])
                        metrics=audit_channels(source,output,mapping,top,second,a,b,imap,omap,channels,partition,center,dnn,bounds)
                        metrics['deletion_provenance']=dict(
                            source_indices_1based=sorted(i+1 for i in deleted),
                            source_cart_A=[source[i].coords.tolist() for i in sorted(deleted)],
                            region='precontraction_channel_and_vertex_junction',
                            protected_domain_source_atoms_removed=0,complete_periodic_rows_removed=0)
                        labels=['shifted_inner' if i in imap.values() else 'unshifted_outer_triangle' if i in omap.values() else 'fixed_subsurface'
                                for i in range(len(source)) if i not in deleted]
                        item=SurfaceTriangleContractionCandidate(f'candidate_{done+1:04d}',output,metrics['valid'],compression,
                            branch,slip.tolist(),m,-len(deleted),labels,mapping,[[i+1 for i in o] for o in orbits],[],metrics)
                        (accepted if item.accepted else diagnostics).append(item)
                        attempts.append(dict(event,accepted=item.accepted,candidate_id=item.candidate_id,
                                             validation_errors=metrics['validation_errors'],deleted_orbits_1based=item.deleted_orbits_1based))
                    except ValueError as exc:
                        attempts.append(dict(event,accepted=False,validation_errors=[str(exc)],stage='geometric_prescreen'))
                    done+=1;progress('audit',**event)
        if accepted and outer_edge_atom_count=='max':
            params['smaller_sizes_skipped']=list(range(m-1,2,-1));break
    accepted.sort(key=lambda c:(-c.outer_edge_atom_count,max(x['tangential_rms_A'] for x in c.metrics['channels']),
                                c.compression_fraction,c.translation_branch,c.candidate_id))
    ensemble.provisional=diagnostics[:5]
    if accepted or diagnostics:
        best=(accepted or diagnostics)[0]
        params['inner_indices_1based']=best.metrics['inner_source_indices_1based']
        params['outer_frame_indices_1based']=best.metrics['outer_source_indices_1based']
    params['maximum_size_certificate']=dict(theoretical_upper_bound=maximum,
        available_top_atoms=len(top),next_larger_size=maximum+1,
        next_larger_required_atoms=edge_atom_count*(edge_atom_count+1)//2+(maximum+1)*(maximum+2)//2,
        accepted_maximum=max((c.outer_edge_atom_count for c in accepted),default=None),
        evaluated_sizes=sorted(set(a['outer_n'] for a in attempts),reverse=True),
        larger_size_attempts=[a for a in attempts if accepted and a['outer_n']>accepted[0].outer_edge_atom_count])
    params['trial_counts']=dict(completed=done,accepted=len(accepted),diagnostic_retained=len(ensemble.provisional),
                               search_upper_bound=total,skipped=total-done)
    analysis['search_elapsed_seconds']=time.monotonic()-started
    if not accepted: ensemble.warnings.append('No regular two-triangle geometry passed channel, occupancy and symmetry gates. No free-atom relaxation fallback was used.')
    total=done;progress('complete')
    return ensemble


def write_channel_artifacts(candidate, directory):
    """Export explicit pair tables and domain-only scientific top views."""
    import csv
    import json
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    metrics=candidate.metrics
    (directory/'channel_geometry.json').write_text(json.dumps(dict(
        domains=metrics['domains'],channels=metrics['channels'],empty_partition=metrics['empty_partition']),indent=2),encoding='utf-8')
    with (directory/'edge_pairs.csv').open('w',newline='',encoding='utf-8') as handle:
        writer=csv.writer(handle)
        writer.writerow(('channel','pair','inner_output_index','outer_output_index','outer_image_a','outer_image_b','normal_gap_A','tangential_offset_A'))
        for ch in metrics['channels']:
            for k,(a,b) in enumerate(zip(ch['inner_output_indices_1based'],ch['outer_output_indices_1based'])):
                delta=np.asarray(ch['paired_points_cart_A'][k])-np.asarray(ch['inner_points_cart_A'][k])
                writer.writerow((ch['side'],k+1,a,b,*ch['outer_image'],ch['width_A'],float(delta@np.asarray(ch['tangent_cart']))))
    basis=np.asarray(metrics['empty_partition']['plane_basis_cart'])
    center=np.asarray(metrics['domains'][0]['center_cart_A'])
    matrix=np.asarray(candidate.structure.lattice.matrix)
    for periodic,name in ((False,'top_view'),(True,'periodic_top_view')):
        fig,ax=plt.subplots(figsize=(8,8),layout='constrained')
        extent=(1.05 if periodic else .65)*np.linalg.norm(matrix[0])
        shifts=list(itertools.product((-1,0,1),repeat=2))
        for domain,color in zip(metrics['domains'],('#e5a22a','#3885ab')):
            points=np.asarray(domain['target_cart_A']); vertices=np.asarray(domain['vertices_cart_A'])
            # Normalize to a nearby image for readable, consistent centering.
            offset=-np.floor(candidate.structure.lattice.get_fractional_coords(np.asarray(domain['center_cart_A'])-center)[:2]+.5)@matrix[:2]
            for ia,ib in shifts:
                shift=offset+ia*matrix[0]+ib*matrix[1]-center
                xy=(points+shift)@basis.T
                ax.scatter(xy[:,0],xy[:,1],s=30 if periodic else 55,color=color,edgecolors='white',linewidths=.3,zorder=3)
                ax.add_patch(Polygon((vertices+shift)@basis.T,fill=False,edgecolor=color,lw=1))
        for ch in metrics['channels']:
            polygon=np.asarray(ch['polygon_cart_A'])
            for ia,ib in shifts if periodic else [(0,0)]:
                xy=(polygon+ia*matrix[0]+ib*matrix[1]-center)@basis.T
                ax.add_patch(Polygon(xy,facecolor='#dc5959',edgecolor='#bf3939',alpha=.18,lw=.6))
            p=np.asarray(ch['inner_points_cart_A']);q=np.asarray(ch['paired_points_cart_A'])
            for a,b in zip(p,q):
                line=(np.array([a,b])-center)@basis.T
                ax.plot(line[:,0],line[:,1],color='#777777',lw=.45,ls=':')
        ns=[d['edge_atom_count'] for d in metrics['domains']]
        ax.set(aspect='equal',xlim=(-extent,extent),ylim=(-extent,extent),xlabel='x (angstrom)',ylabel='y (angstrom)',
               title=f"Regular triangles n={ns[0]} / {ns[1]} | common scale={metrics['common_scale']:.4f}\n"
                     f"Three empty channels: {metrics['channels'][0]['width_A']:.3f} A | Delta N={candidate.delta_n}")
        ax.grid(alpha=.1)
        fig.savefig(directory/(name+'.png'),dpi=160)
        fig.savefig(directory/(name+'.svg'))
        plt.close(fig)
