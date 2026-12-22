"""Surface 04/06 only: exact triangular cores with finite C3 decorations.

All coordinates are constructed on the two scaled lattices. No optimization
or relaxed symmetry test is used. Source assignment is separate from geometry.
"""
from __future__ import annotations

import itertools
import math
import time
from collections import Counter

import numpy as np
from scipy.optimize import linear_sum_assignment

from .surface_triangle_channels import triangle_grid, _inside, _ccw
from .surface_slip import (
    analyze_close_packed_surface, _validate_c3_compatible_centers,
    _select_exact_c3_triangle_sites, _c3_mapping, _c3_orbits,
    _distance_matrix_2d_pbc, _mic_vector,
)

NEIGHBORS = ((1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1))


def rotate_index(ij, n):
    i, j = ij
    return j, n - 1 - i - j


def orbit(ij, n):
    return tuple(sorted({ij, rotate_index(ij, n), rotate_index(rotate_index(ij, n), n)}))


def row_patterns(n, lengths='auto'):
    """One complete C3-related set of contiguous first-shell row segments."""
    if isinstance(lengths, str):
        requested = range(1, n + 2) if lengths == 'auto' else [int(x) for x in lengths.split(',')]
    elif isinstance(lengths, int):
        requested = [lengths]
    else:
        requested = list(lengths)
    if any(int(x) != x or x < 0 for x in requested):
        raise ValueError('edge_row_lengths must be auto or nonnegative integers')
    result = [(frozenset(), dict(length=0, offset=0))]
    seen = {frozenset()}
    for length in sorted(set(requested)):
        if not 0 < length <= n + 1:
            continue
        for start in range(n + 2 - length):
            sites = frozenset(p for j in range(start, start + length) for p in orbit((-1, j), n))
            if sites not in seen:
                result.append((sites, dict(length=length, offset=start)))
                seen.add(sites)
    return result


def vertex_orbits(n):
    """Predeclared two-shell vertex pool, not enlarged after a failed audit."""
    core = {(i, j) for i in range(n) for j in range(n-i)}
    vertices = ((0, 0), (n-1, 0), (0, n-1))
    pool = set(vertices)
    for _ in range(2):
        pool |= {(i+di, j+dj) for i, j in pool for di, dj in NEIGHBORS}
    pool -= core
    return sorted({orbit(p, n) for p in pool if len(orbit(p, n)) == 3 and set(orbit(p, n)) <= pool})


def connected(indices, core):
    reached = set(core)
    while True:
        new = reached | {p for p in indices if any((p[0]+di, p[1]+dj) in reached for di, dj in NEIGHBORS)}
        if new == reached:
            return set(indices) <= reached
        reached = new


def decorated_grid(core, extra, u, v):
    indices = list(core['indices']) + sorted(set(extra) - set(core['indices']))
    points = np.asarray([core['center'] + core['sign']*core['scale']*
                         ((core['n']-1)*(u+v)/3-i*u-j*v) for i, j in indices])
    return dict(core, indices=indices, points=points, core_count=len(core['indices']))


def geometry_key(structure, indices):
    # Only integer periodic translations and atom order are ignored, not
    # arbitrary translations relative to the fixed substrate.
    frac = structure.frac_coords[indices].copy()
    frac[:, :2] %= 1
    frac = np.round(frac, 7)
    frac[:, :2] %= 1
    return tuple(sorted((structure[i].species_string, *p) for i, p in zip(indices, frac)))


def facing_segments(source, inner, outer, normal, dnn, bounds):
    """Reconstruct exposed straight runs and pair their actual overlap only.

    Visibility removes core rows hidden behind a finite peripheral row. Each
    surviving row pair is a separate band, never the convex hull of a stepped
    domain. All three sides are audited independently.
    """
    matrix = source.lattice.matrix
    spacing = inner['scale']*dnn
    g0 = 2*dnn/np.sqrt(3)
    channels = []
    for side, ids in enumerate(inner['sides'], 1):
        p = inner['points'][ids]
        tangent = p[-1]-p[0]; tangent /= np.linalg.norm(tangent)
        outward = np.cross(tangent, normal)
        if (p.mean(axis=0)-inner['center'])@outward < 0:
            outward = -outward
        origin = p[0]
        a = inner['points']
        ax = (a-origin)@tangent; ay = (a-origin)@outward
        # Exposed envelope, including decorated vertices and partial rows.
        exposed = [k for k in range(len(a)) if not np.any(
            (np.abs(ax-ax[k]) < .51*spacing) & (ay > ay[k]+.1*spacing))]
        images=[]
        for ia, ib in itertools.product(range(-2, 3), repeat=2):
            pts=outer['points']+ia*matrix[0]+ib*matrix[1]
            core=pts[:outer.get('core_count',len(pts))]
            xx=(core-origin)@tangent;yy=(core-origin)@outward
            overlap=min(float(xx.max()),float((p[-1]-origin)@tangent))-max(float(xx.min()),0.)
            if yy.min()>1e-8 and overlap>=spacing-1e-8:
                images.append((round(float(yy.min()),7),round(abs(float(xx.mean())-float(ax[ids].mean())),7),ia,ib,pts))
        if not images: raise ValueError(f'channel_{side}: no adjacent opposing core image')
        _,_,ia,ib,b=min(images,key=lambda x:x[:4])
        labels=[(k,ia,ib) for k in range(len(b))]
        bx = (b-origin)@tangent; by = (b-origin)@outward
        grouped = {}
        used=set()
        for k in sorted(exposed,key=lambda j:round(float(ax[j]),7)):
            # Do not discard an opposing row merely because it has the wrong
            # phase! Audit its half-step offset (and width) as a hard failure.
            candidates = [j for j in np.flatnonzero((np.abs(bx-ax[k]) <= .51*spacing+1e-8) & (by > ay[k]+1e-8)) if j not in used]
            if not len(candidates):
                continue
            l = min(candidates, key=lambda j: (round(float(by[j]),7), round(abs(float(bx[j]-ax[k])),7), round(float(bx[j]),7)))
            # An intervening row blocks the selected pair even if its phase
            # differs by half a lattice spacing.
            if np.any((np.abs(bx-ax[k]) < .51*spacing) & (by > ay[k]) & (by < by[l]-.1*spacing)):
                continue
            gap = by[l]-ay[k]
            used.add(l)
            group = (round(float(ay[k]), 7), round(float(by[l]), 7), labels[l][1:])
            grouped.setdefault(group, []).append((k, l))
        side_channels = []
        for group, pairs in sorted(grouped.items()):
            pairs.sort(key=lambda kl: ax[kl[0]])
            runs = []
            for pair in pairs:
                if not runs or abs(ax[pair[0]]-ax[runs[-1][-1][0]]-spacing) > 1e-6:
                    runs.append([])
                runs[-1].append(pair)
            for run in runs:
                if len(run) < 2:
                    continue
                ii, jj = zip(*run); pp = a[list(ii)]; qq = b[list(jj)]
                gaps = (qq-pp)@outward; offsets = (qq-pp)@tangent
                gap = float(np.mean(gaps))
                side_channels.append(dict(side=side, segment=len(side_channels)+1,
                    width_A=gap, width_ratio_g0=gap/g0, normal_width_spread_A=float(np.ptp(gaps)),
                    tangential_rms_A=float(np.sqrt(np.mean(offsets**2))),
                    tangential_max_A=float(np.max(np.abs(offsets))),
                    rectangle_cosine_max=float(np.max(np.abs(offsets)/np.linalg.norm(qq-pp,axis=1))),
                    inner_target_indices=list(ii), outer_target_indices=[labels[j][0] for j in jj],
                    outer_image=list(group[2]), inner_points_cart_A=pp.tolist(), paired_points_cart_A=qq.tolist(),
                    tangent_cart=tangent.tolist(), outward_cart=outward.tolist(),
                    polygon_cart_A=[pp[0].tolist(), pp[-1].tolist(), qq[-1].tolist(), qq[0].tolist()]))
        if not side_channels:
            raise ValueError(f'channel_{side}: no exposed overlap with at least two aligned pairs')
        channels.extend(side_channels)
    return channels


def assign_targets(source, top, grids, center):
    """Reuse complete source orbits before adding any new three-point orbit."""
    targets = np.concatenate([g['points'] for g in grids])
    keys = [source[i].species_string+repr(source[i].properties) for i in top]
    perm, _ = _c3_mapping(source, source.cart_coords[top], center, tolerance_A=1e-6, keys=keys)
    old_orbits = _c3_orbits(perm)
    perm, _ = _c3_mapping(source, targets, center, tolerance_A=1e-6)
    new_orbits = _c3_orbits(perm)
    assignment = {}; used = set(); new = []
    distances = _distance_matrix_2d_pbc(source, source.cart_coords[top], targets)**2
    for size in (1, 3):
        old = [o for o in old_orbits if len(o) == size]
        target = [o for o in new_orbits if len(o) == size]
        cost = np.zeros((len(old), len(target))); matches = {}
        for i, oo in enumerate(old):
            for j, nn in enumerate(target):
                best = None
                for order in itertools.permutations(oo):
                    value = sum(distances[k,l] for k,l in zip(order,nn))
                    if best is None or value < best[0]: best = value, order
                cost[i,j] = best[0]; matches[i,j] = best[1]
        rows, cols = linear_sum_assignment(cost)
        for i, j in zip(rows, cols):
            for k, l in zip(matches[i,j], target[j]): assignment[l] = top[k]; used.add(top[k])
        for j, nn in enumerate(target):
            if j not in cols:
                if size != 3: raise ValueError('no source singleton for a C3-fixed target; additions must be triples')
                new.append(list(nn))
    deleted = set(top)-used
    removed = [[top[k]+1 for k in o] for o in old_orbits if all(top[k] in deleted for k in o)]
    if any(len(o) != 3 for o in removed):
        raise ValueError('cannot delete a source C3-fixed singleton')
    return targets, assignment, deleted, removed, new


def audit_flexible(source, output, mapping, target_output, top, second, grids,
                   center, dnn, bounds, decoration, limits=None):
    """Audit final coordinates independently of enumeration and source matching."""
    from .surface_triangle_contraction import _radius
    errors = []; actual = []; records = []; start = 0
    requested=[set(),set()]
    row=decoration['edge_row']
    allowed_rows={tuple(sorted(s)) for s,d in row_patterns(grids[1]['n'],'auto')
                  if d['length']==row['length'] and d['offset']==row['offset']}
    row_sites=set()
    if not allowed_rows:
        errors.append('invalid_contiguous_edge_row')
    else:
        row_sites.update(next(iter(allowed_rows)));requested[1].update(row_sites)
    corner_count=0
    for item in decoration['corner_orbits']:
        domain=item['domain'];indices=tuple(sorted(tuple(p) for p in item['indices']))
        if domain not in (0,1) or indices not in vertex_orbits(grids[domain]['n']):
            errors.append('decoration_outside_predeclared_vertex_pool');continue
        if requested[domain]&set(indices): errors.append('duplicate_decoration_site')
        requested[domain].update(indices);corner_count+=len(indices)
    if limits:
        if len(output)-len(source)>limits['max_net_added_atoms']: errors.append('net_addition_budget_exceeded')
        if corner_count>limits['max_corner_atoms']: errors.append('corner_budget_exceeded')
    for name, grid in zip(('inner', 'outer'), grids):
        ids = target_output[start:start+len(grid['points'])]; start += len(ids)
        points = np.array([p+_mic_vector(output,p,output[i].coords) for p,i in zip(grid['points'],ids)])
        residual = float(np.max(np.linalg.norm(points-grid['points'],axis=1)))
        if residual > 1e-6: errors.append(f'{name}_lattice_residual: {residual:.8g} A')
        index = {ij:k for k,ij in enumerate(grid['indices'])}
        lengths = [output.get_distance(ids[k],ids[index[q]]) for p,k in index.items()
                   for di,dj in NEIGHBORS[:3] if (q:=(p[0]+di,p[1]+dj)) in index]
        if not lengths or max(abs(x-grid['scale']*dnn) for x in lengths)>1e-6:
            errors.append(f'{name}_neighbor_grid_distorted')
        if not .75-1e-8 <= grid['scale'] <= 1.30+1e-8: errors.append(f'{name}_bond_length_outside_hard_limits')
        core = {(i,j) for i in range(grid['n']) for j in range(grid['n']-i)}
        if not core <= set(index): errors.append(f'{name}_incomplete_core')
        if set(index)-core != requested[len(records)]: errors.append(f'{name}_unexpected_peripheral_site')
        if not connected(set(index), core): errors.append(f'{name}_detached_decoration')
        cells=[]
        for i,j in index:
            for tri in (((i,j),(i+1,j),(i,j+1)),((i+1,j),(i,j+1),(i+1,j+1))):
                if set(tri)<=set(index): cells.append([index[p] for p in tri])
        actual.append(dict(grid,points=points))
        records.append(dict(domain=name,edge_atom_count=grid['n'],core_atom_count=len(core),atom_count=len(ids),
            output_indices_1based=[i+1 for i in ids],integer_grid_indices=[list(p) for p in grid['indices']],
            target_cart_A=points.tolist(),vertices_cart_A=points[grid['vertices']].tolist(),
            center_cart_A=grid['center'].tolist(),common_scale=grid['scale'],grid_residual_A=residual,
            core_output_indices_1based=[ids[k]+1 for k,p in enumerate(grid['indices']) if p in core],
            decoration_output_indices_1based=[ids[k]+1 for k,p in enumerate(grid['indices']) if p not in core],
            row_output_indices_1based=[ids[k]+1 for k,p in enumerate(grid['indices']) if name=='outer' and p in row_sites],
            corner_output_indices_1based=[ids[k]+1 for k,p in enumerate(grid['indices'])
                if p not in core and not (name=='outer' and p in row_sites)],
            occupied_elementary_cells_target_indices=cells,
            minimum_internal_neighbor_A=min(lengths,default=None),maximum_internal_neighbor_A=max(lengths,default=None)))
    if len(set(target_output)) != len(target_output): errors.append('duplicate_target_assignment')
    if len(output) != len(source)-len(top)+len(target_output): errors.append('unexpected_top_atoms')
    distances = _distance_matrix_2d_pbc(output,output.cart_coords[target_output]);np.fill_diagonal(distances,np.inf)
    minimum = float(distances.min())
    if minimum < .75*dnn-1e-8: errors.append(f'top_short_contact: {minimum/dnn:.6f} dNN')
    lower = [mapping[str(i+1)]-1 for i in second]
    between = _distance_matrix_2d_pbc(output,output.cart_coords[target_output],output.cart_coords[lower])
    old = float(_distance_matrix_2d_pbc(source,source.cart_coords[top],source.cart_coords[second]).min())
    floors = np.maximum(.75*old,.8*(np.array([_radius(output[i].specie) for i in target_output])[:,None]
                                  +np.array([_radius(output[i].specie) for i in lower])[None,:]))
    if np.any(between < floors-1e-8): errors.append('top_second_short_contact')
    keys = [s.species_string+repr(s.properties) for s in output]
    try: _, residual = _c3_mapping(output,output.cart_coords,center,tolerance_A=1e-6,keys=keys)
    except ValueError as exc: residual = None; errors.append('final_C3_mapping: '+str(exc))
    normal = np.cross(*source.lattice.matrix[:2]);normal /= np.linalg.norm(normal)
    axis = source.lattice.matrix[0]/np.linalg.norm(source.lattice.matrix[0]);basis = np.array([axis,np.cross(normal,axis)])
    try: channels = facing_segments(output,*actual,normal,dnn,bounds)
    except ValueError as exc: channels = [];errors.append(str(exc))
    for ch in channels:
        if not bounds[0]-1e-8 <= ch['width_ratio_g0'] <= bounds[1]+1e-8:
            errors.append(f"channel_{ch['side']}_width: {ch['width_ratio_g0']:.6f} g0")
        if ch['tangential_max_A'] > .05*dnn+1e-8: errors.append('channel_pair_tangential_offset')
        polygon = _ccw(np.array(ch['polygon_cart_A'])@basis.T)
        occupied = set()
        for ia,ib in itertools.product(range(-2,3),repeat=2):
            pts = (output.cart_coords[target_output]+ia*output.lattice.matrix[0]+ib*output.lattice.matrix[1])@basis.T
            occupied.update(target_output[k]+1 for k in np.flatnonzero(_inside(pts,polygon)))
        ch['occupancy']=len(occupied);ch['occupied_output_indices_1based']=sorted(occupied)
        if occupied: errors.append(f"channel_{ch['side']}_occupied")
        ch['inner_output_indices_1based']=[target_output[i]+1 for i in ch['inner_target_indices']]
        ch['outer_output_indices_1based']=[target_output[len(grids[0]['points'])+i]+1 for i in ch['outer_target_indices']]
    signatures = [sorted((len(c['inner_target_indices']),round(c['width_A'],6)) for c in channels if c['side']==s) for s in (1,2,3)]
    if not signatures[0] or not signatures[0]==signatures[1]==signatures[2]: errors.append('three_channel_profiles_not_C3_equal')
    for i in set(range(len(source)))-set(top):
        j=mapping.get(str(i+1))
        if j is None or not np.array_equal(source[i].frac_coords,output[j-1].frac_coords):
            errors.append('fixed_lower_layer_moved');break
    if not np.array_equal(source.lattice.matrix,output.lattice.matrix): errors.append('lattice_changed')
    for key,j in mapping.items():
        if j is not None and (source[int(key)-1].species!=output[j-1].species or repr(source[int(key)-1].properties)!=repr(output[j-1].properties)):
            errors.append('source_attributes_changed');break
    return dict(valid=not errors,validation_errors=errors,domains=records,channels=channels,
        minimum_top_top_A=minimum,minimum_top_second_A=float(between.min()),final_C3_residual_A=residual,
        symmetry_class='strict_C3' if residual is not None else 'C3_failed',common_scale=grids[0]['scale'],
        decoration=decoration,empty_partition=dict(plane_basis_cart=basis.tolist(),
            definition='occupied integer lattice cells; no convex-hull filling of partial rows'),
        inner_source_indices_1based=[],outer_source_indices_1based=[],
        intentional_channels_exempt_from_cross_gap_connectivity=True)


def flexible_triangle_candidates(source, *, center_atom, edge_atom_count, orientation,
        compression_fractions, translation_branch, outer_edge_atom_count, channel_width_ratio_bounds,
        layer_tolerance_A, edge_row_lengths='auto', max_corner_atoms=9, max_net_added_atoms=9,
        max_decoration_trials=2000, max_output_structures=50, progress_callback=None):
    from .surface_triangle_contraction import (SurfaceTriangleContractionCandidate,
        SurfaceTriangleContractionEnsemble,_compatible_translations,_make_structure,_source_geometry_fingerprint)
    started=time.monotonic()
    if orientation not in ('up','down') or int(edge_atom_count)!=edge_atom_count or edge_atom_count<3:
        raise ValueError('orientation must be up/down and edge_atom_count an integer >=3')
    for name,value in [('max_corner_atoms',max_corner_atoms),('max_net_added_atoms',max_net_added_atoms)]:
        if int(value)!=value or value<0 or value%3: raise ValueError(name+' must be a nonnegative multiple of 3')
    if any(int(x)!=x or x<1 for x in (max_decoration_trials,max_output_structures)):
        raise ValueError('trial/output limits must be positive integers')
    fractions=tuple(dict.fromkeys(float(x) for x in compression_fractions))
    if not fractions or any(not np.isfinite(x) or not 0<=x<=.30 for x in fractions): raise ValueError('compression_fractions must be in 0..0.30')
    bounds=tuple(float(x) for x in channel_width_ratio_bounds)
    if len(bounds)!=2 or not all(np.isfinite(bounds)) or not 0<bounds[0]<=bounds[1]: raise ValueError('invalid channel_width_ratio_bounds')
    branches=(1,2) if translation_branch=='auto' else (int(translation_branch),)
    if any(b not in (1,2) for b in branches): raise ValueError('translation_branch must be auto, 1 or 2')
    analysis=analyze_close_packed_surface(source,layer_tolerance_A)
    top=[i-1 for i in analysis['top_indices_1based']];second=[i-1 for i in analysis['second_indices_1based']]
    if center_atom-1 not in top: raise ValueError('center_atom must be a top-layer atom')
    if len({source[i].species_string for i in top})!=1: raise ValueError('single-element top layer required')
    dnn=analysis['d_nn_A'];u=np.array(analysis['basis_u_cart_A']);v=np.array(analysis['basis_v_cart_A'])
    normal=np.cross(u,v);normal/=np.linalg.norm(normal)
    centers,failures=_validate_c3_compatible_centers(source,analysis,center_atom-1,'auto')
    remaining=len(top)+max_net_added_atoms-edge_atom_count*(edge_atom_count+1)//2
    maximum=int((math.sqrt(1+8*max(0,remaining))-1)//2)
    if maximum<3: raise ValueError('insufficient atom budget for two triangular cores')
    sizes=list(range(maximum,2,-1)) if outer_edge_atom_count=='max' else [int(outer_edge_atom_count)]
    if any(not 3<=m<=maximum for m in sizes): raise ValueError(f'outer core must have 3..{maximum} edge atoms')
    params=dict(construction_mode='flexible_triangle_channels',source_geometry_sha256=_source_geometry_fingerprint(source),
        center_atom_1based=center_atom,edge_atom_count=edge_atom_count,orientation=orientation,
        compression_fractions=list(fractions),translation_branch=translation_branch,outer_edge_atom_count=outer_edge_atom_count,
        outer_size_upper_bound=maximum,channel_width_ratio_bounds=list(bounds),channel_width_reference_A=2*dnn/np.sqrt(3),
        layer_tolerance_A=layer_tolerance_A,edge_row_lengths=edge_row_lengths,max_corner_atoms=max_corner_atoms,
        max_net_added_atoms=max_net_added_atoms,max_decoration_trials=max_decoration_trials,max_output_structures=max_output_structures,
        inner_indices_1based=[],outer_frame_indices_1based=[],vertex_pool_shells=2)
    result=SurfaceTriangleContractionEnsemble(analysis,params)
    sign=1 if orientation=='up' else -1
    bases=[];prescreens=[]
    incompatible_sizes=[m for m in sizes if (edge_atom_count*(edge_atom_count+1)//2+m*(m+1)//2-len(top))%3]
    params['count_incompatible_outer_sizes']=incompatible_sizes
    if incompatible_sizes:
        result.warnings.append('C3 triple-edit atom-count constraint excludes outer core sizes '+str(incompatible_sizes)+
            ': core total minus source top count is not divisible by 3. Peripheral triples cannot change this remainder.')
    for branch in branches:
        slip=np.array(analysis['slip_vectors_cart_A'][0])*(1 if branch==1 else -1)
        for option in centers:
            center=np.array(option['center_cart_A'])
            try: _select_exact_c3_triangle_sites(source,source.cart_coords[top]+slip,center,u,v,orientation,edge_atom_count,1e-6)
            except ValueError: continue
            for m in sizes:
                if m in incompatible_sizes: continue
                for loc,translation in enumerate([np.zeros(3),*_compatible_translations(source)]):
                    a0=triangle_grid(edge_atom_count,center,u,v,sign)
                    b0=triangle_grid(m,center+translation,u,v,-sign)
                    # Keep the outer core on its original (unshifted) registry.
                    distance=_distance_matrix_2d_pbc(source,b0['points'],source.cart_coords[top])
                    if np.max(distance.min(axis=1))>1e-6: continue
                    for fraction in fractions:
                        event=dict(outer_n=m,branch=branch,outer_position_class=loc,compression_fraction=fraction)
                        a=triangle_grid(edge_atom_count,center,u,v,sign,1-fraction)
                        b=triangle_grid(m,center+translation,u,v,-sign,1-fraction)
                        if fraction>.25+1e-10:
                            prescreens.append(dict(event,validation_errors=['core_short_contact'],accepted=False));continue
                        # Decoration can only reduce an open gap; discard overlapping cores,
                        # but retain wide gaps which an extra row can narrow.
                        pts=np.concatenate([a['points'],b['points']]);dd=_distance_matrix_2d_pbc(source,pts);np.fill_diagonal(dd,np.inf)
                        if dd.min()<.75*dnn-1e-8:
                            prescreens.append(dict(event,validation_errors=['core_short_contact'],accepted=False));continue
                        bases.append((event,a,b,center,slip))
    # Enumerate templates lazily. Round-robin over geometries for each edit
    # count prevents one large core from consuming the entire search budget.
    pools={m:row_patterns(m,edge_row_lengths) for m in sizes}
    corners={m:vertex_orbits(m) for m in set(sizes+[edge_atom_count])}
    # Cache pairwise incompatibility against immutable cores. A colliding
    # component can never be rescued by adding more sites, so these templates
    # are removed before the bounded combination search.
    components={}
    component_rejections=Counter()
    for bi,(event,a,b,center,slip) in enumerate(bases):
        core_points=np.concatenate([a['points'],b['points']])
        pool=[];rows=[]
        for domain,grid in enumerate((a,b)):
            for o in corners[grid['n']]:
                pts=decorated_grid(grid,o,u,v)['points'][len(grid['points']):]
                dd=_distance_matrix_2d_pbc(source,pts,core_points)
                own=_distance_matrix_2d_pbc(source,pts);np.fill_diagonal(own,np.inf)
                if dd.min()<.75*dnn-1e-8 or own.min()<.75*dnn-1e-8:
                    component_rejections['vertex_core_collision']+=1;continue
                pool.append((domain,o))
        for row,desc in pools[b['n']]:
            if row:
                pts=decorated_grid(b,row,u,v)['points'][len(b['points']):]
                dd=_distance_matrix_2d_pbc(source,pts,core_points)
                own=_distance_matrix_2d_pbc(source,pts);np.fill_diagonal(own,np.inf)
                if dd.min()<.75*dnn-1e-8 or own.min()<.75*dnn-1e-8:
                    component_rejections['row_core_collision']+=1;continue
            # Cache the row-only channel audit; adding corner clusters may
            # change it, so invalid rows remain available for combined trials.
            try:
                bands=facing_segments(source,a,decorated_grid(b,row,u,v),normal,dnn,bounds)
                row_valid=all(bounds[0]-1e-8<=c['width_ratio_g0']<=bounds[1]+1e-8
                              and c['tangential_max_A']<=.05*dnn+1e-8 for c in bands)
            except ValueError: row_valid=False
            rows.append((row,dict(desc),row_valid))
            if not row_valid: component_rejections['row_only_channel_failure']+=1
        components[bi]=(pool,rows)
    def decorations(bi,a,b,total,phase,viable_seed):
        ac=set(a['indices']);bc=set(b['indices'])
        pool,rows=components[bi]
        for row,description,row_valid in sorted(rows,key=lambda x:not x[2]):
            if bool(row) != (phase in ('rows','combined')): continue
            if row_valid != viable_seed: continue
            if phase in ('bare','rows') and not row_valid: continue
            for count in range(min(max_corner_atoms//3,len(pool))+1):
                if bool(count) != (phase in ('corners','combined')): continue
                if len(row)+3*count != total: continue
                for choice in itertools.combinations(pool,count):
                    aa=set();bb=set(row)
                    for domain,o in choice: (aa if domain==0 else bb).update(o)
                    if len(aa)+len(bb)!=total: continue
                    if not connected(aa,ac) or not connected(bb,bc): continue
                    yield aa,bb,dict(edge_row=description,corner_orbits=[dict(domain=d,indices=[list(p) for p in o]) for d,o in choice])
    counts=dict(completed=0,accepted=0,skipped=0,search_complete=True,prescreen_rejected=len(prescreens),
                count_incompatible_sizes=len(incompatible_sizes))
    seen=set();last_report=0.;more=False
    max_decor=max(3*(m+1) for m in sizes)+max_corner_atoms
    phase_truncated=[]
    def trials():
        for phase,viable_seed in (('bare',True),('rows',True),('corners',True),('combined',True),
                                  ('corners',False),('combined',False)):
            phase_count=0
            for total in range(0,max_decor+1,3):
                for bi,base in enumerate(bases):
                    event,a,b,center,slip=base
                    if len(a['points'])+len(b['points'])+total>len(top)+max_net_added_atoms: continue
                    for aa,bb,desc in decorations(bi,a,b,total,phase,viable_seed):
                        if phase=='corners' and phase_count>=max(1,max_decoration_trials//3):
                            if phase not in phase_truncated: phase_truncated.append(phase)
                            break
                        desc['search_phase']=phase
                        phase_count+=1
                        yield base,aa,bb,desc
    for base,aa,bb,desc in trials():
        if counts['completed']>=max_decoration_trials: more=True;break
        event,a,b,center,slip=base
        grids=[decorated_grid(a,aa,u,v),decorated_grid(b,bb,u,v)]
        counts['completed']+=1
        event=dict(event,decoration=desc,accepted=False)
        try:
            pts=np.concatenate([g['points'] for g in grids]);dd=_distance_matrix_2d_pbc(source,pts);np.fill_diagonal(dd,np.inf)
            if dd.min()<.75*dnn-1e-8: raise ValueError('decoration_short_contact')
            channels=facing_segments(source,*grids,normal,dnn,bounds)
            if any(not bounds[0]-1e-8<=c['width_ratio_g0']<=bounds[1]+1e-8 for c in channels):
                raise ValueError('channel_width_out_of_range: '+str([round(c['width_ratio_g0'],6) for c in channels]))
            if any(c['tangential_max_A']>.05*dnn+1e-8 for c in channels):
                raise ValueError('channel_pair_tangential_offset')
            targets,assignment,deleted,removed,new=assign_targets(source,top,grids,center)
            xyz=source.cart_coords.copy()
            for k,i in assignment.items(): xyz[i]=targets[k]
            add_indices=[k for o in new for k in o]
            output,mapping=_make_structure(source,xyz,deleted,[(source[top[0]].species,targets[k]) for k in add_indices])
            # New orbit members have identical properties; surviving sites retain theirs.
            target_output=[None]*len(targets)
            for k,i in assignment.items(): target_output[k]=mapping[str(i+1)]-1
            for j,k in enumerate(add_indices): target_output[k]=len(output)-len(add_indices)+j
            key=geometry_key(output,target_output)
            if key in seen: raise ValueError('duplicate_periodic_geometry')
            seen.add(key)
            metrics=audit_flexible(source,output,mapping,target_output,top,second,grids,center,dnn,bounds,desc,params)
            metrics.update(total_edited_atoms=len(deleted)+len(add_indices),reused_top_atoms=len(assignment),
                           added_atoms=len(add_indices),removed_atoms=len(deleted),actual_top_atoms=len(targets))
            for record in metrics['domains']:
                reverse={j:int(i) for i,j in mapping.items() if j is not None}
                record['source_indices_1based']=[reverse.get(i) for i in record['output_indices_1based']]
            metrics['inner_source_indices_1based']=metrics['domains'][0]['source_indices_1based']
            metrics['outer_source_indices_1based']=metrics['domains'][1]['source_indices_1based']
            labels=['fixed_subsurface']*len(output)
            for record in metrics['domains']:
                for i in record['core_output_indices_1based']: labels[i-1]=record['domain']+'_core'
                for i in record['decoration_output_indices_1based']: labels[i-1]=record['domain']+'_decoration'
            item=SurfaceTriangleContractionCandidate(f"candidate_{counts['completed']:04d}",output,metrics['valid'],
                event['compression_fraction'],event['branch'],slip.tolist(),b['n'],len(output)-len(source),labels,mapping,
                removed,[[target_output[k]+1 for k in o] for o in new],metrics)
            if item.accepted: result.accepted.append(item)
            elif len(result.provisional)<5 and metrics['final_C3_residual_A'] is not None and metrics['minimum_top_top_A']>=.75*dnn:
                result.provisional.append(item)
            event.update(accepted=item.accepted,candidate_id=item.candidate_id,validation_errors=metrics['validation_errors'])
        except ValueError as exc: event['validation_errors']=[str(exc)]
        result.attempts.append(event)
        elapsed=time.monotonic()-started
        if progress_callback and (elapsed-last_report>=2 or counts['completed']==1):
            progress_callback(dict(stage='decorate',completed=counts['completed'],total_upper_bound=max_decoration_trials,
                accepted=len(result.accepted),provisional=len(result.provisional),rejected=counts['completed']-len(result.accepted),
                elapsed_seconds=elapsed,eta_seconds=None));last_report=elapsed
    result.accepted.sort(key=lambda c:(-c.metrics['actual_top_atoms'],
        max(x['tangential_rms_A'] for x in c.metrics['channels']),c.metrics['total_edited_atoms'],
        geometry_key(c.structure,[i for i,x in enumerate(c.labels) if x!='fixed_subsurface'])))
    more=more or bool(phase_truncated)
    counts.update(accepted=len(result.accepted),search_complete=not more,skipped=None if more else 0,
                  skipped_lower_bound=1 if more else 0,search_upper_bound=max_decoration_trials,
                  output_limited=max(0,len(result.accepted)-max_output_structures),phase_truncated=phase_truncated)
    result.accepted=result.accepted[:max_output_structures]
    params.update(trial_counts=counts,base_geometries=len(bases),prescreen_failures=prescreens,
                  component_prescreen_rejections=dict(component_rejections),
                  failure_counts=dict(Counter(e.split(':')[0] for a in result.attempts for e in a.get('validation_errors',[]))))
    analysis['search_elapsed_seconds']=time.monotonic()-started
    if more: result.warnings.append('Search budget reached; remaining combinations are not enumerated (at least one remains). No completeness claim.')
    if not result.accepted: result.warnings.append('No decorated geometry passed all hard gates. Inspect exact rejection reasons; no limits were relaxed.')
    if progress_callback:
        progress_callback(dict(stage='complete',completed=counts['completed'],total_upper_bound=counts['completed'],
            accepted=len(result.accepted),provisional=len(result.provisional),rejected=counts['completed']-counts['accepted'],
            elapsed_seconds=analysis['search_elapsed_seconds'],eta_seconds=0))
    return result


def preview_flexible(ensemble):
    p=ensemble.parameters;c=p['trial_counts']
    lines=['Regular C3 cores / finite edge rows and vertex clusters',
        f"Inner core n={p['edge_atom_count']}; outer core={p['outer_edge_atom_count']}; net-add cap={p['max_net_added_atoms']}; corner cap={p['max_corner_atoms']}",
        f"Trials={c['completed']}; unique accepted={c['accepted']}; output={len(ensemble.accepted)}; complete search={c['search_complete']}",
        f"Prescreen failures={c['prescreen_rejected']}; unsearched={c['skipped'] if c['search_complete'] else 'unknown (budget truncated)'}",
        'Failures: '+str(p['failure_counts'])]
    for item in (ensemble.accepted or ensemble.provisional)[:5]:
        m=item.metrics
        lines.append(f"{item.candidate_id}: top={m['actual_top_atoms']} deltaN={item.delta_n:+d}, reused/added/deleted={m['reused_top_atoms']}/{m['added_atoms']}/{m['removed_atoms']}; row={m['decoration']['edge_row']}; corner orbits={len(m['decoration']['corner_orbits'])}; C3={m['final_C3_residual_A']}")
        lines.append(f"  min top/top-second={m['minimum_top_top_A']:.5f}/{m['minimum_top_second_A']:.5f} A; channels="+str([(x['side'],len(x['inner_target_indices']),round(x['width_A'],5),x['occupancy']) for x in m['channels']]))
        lines.extend('  '+e for e in m['validation_errors'])
    lines.extend(ensemble.warnings)
    lines.append('Geometry-screened seeds only; no job submission. Diagnostic structures are not runnable VASP packages.')
    return '\n'.join(lines)


def write_flexible_artifacts(candidate, directory):
    """06-only JSON, pair table and explicitly labelled scientific top views."""
    import csv
    import json
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    m=candidate.metrics
    (directory/'channel_geometry.json').write_text(json.dumps(dict(domains=m['domains'],channels=m['channels'],
        decoration=m['decoration'],empty_partition=m['empty_partition']),indent=2),encoding='utf-8')
    with (directory/'edge_pairs.csv').open('w',newline='',encoding='utf-8') as handle:
        writer=csv.writer(handle);writer.writerow(('side','segment','inner_output_index','outer_output_index','image_a','image_b','normal_gap_A','tangential_offset_A'))
        for ch in m['channels']:
            for a,b,p,q in zip(ch['inner_output_indices_1based'],ch['outer_output_indices_1based'],ch['inner_points_cart_A'],ch['paired_points_cart_A']):
                writer.writerow((ch['side'],ch['segment'],a,b,*ch['outer_image'],ch['width_A'],float((np.array(q)-p)@ch['tangent_cart'])))
    basis=np.asarray(m['empty_partition']['plane_basis_cart']);matrix=candidate.structure.lattice.matrix
    center=np.array(m['domains'][0]['center_cart_A'])
    for periodic,name in ((False,'top_view'),(True,'periodic_top_view')):
        fig,ax=plt.subplots(figsize=(8,8),layout='constrained')
        shifts=list(itertools.product((-1,0,1),repeat=2))
        for d,color in zip(m['domains'],('#e5a22a','#3885ab')):
            points=np.array(d['target_cart_A']);core=d['core_atom_count']
            offset=-np.floor(candidate.structure.lattice.get_fractional_coords(np.array(d['center_cart_A'])-center)[:2]+.5)@matrix[:2]
            for ia,ib in shifts:
                delta=offset+ia*matrix[0]+ib*matrix[1]-center
                xy=(points+delta)@basis.T
                ax.scatter(*xy[:core].T,color=color,s=28,zorder=3)
                for field,color_,marker in (('row_output_indices_1based','#309b46','s'),
                                             ('corner_output_indices_1based','#ad3983','D')):
                    selected=[k for k,i in enumerate(d['output_indices_1based']) if i in d[field]]
                    if selected: ax.scatter(*xy[selected].T,color=color_,marker=marker,s=28,zorder=4)
                ax.add_patch(Polygon((np.array(d['vertices_cart_A'])+delta)@basis.T,fill=False,edgecolor=color,lw=1))
        for ch in m['channels']:
            for ia,ib in shifts if periodic else [(0,0)]:
                xy=(np.array(ch['polygon_cart_A'])+ia*matrix[0]+ib*matrix[1]-center)@basis.T
                ax.add_patch(Polygon(xy,facecolor='#dc5959',edgecolor='#bf3939',alpha=.2,lw=.6))
        extent=(1.05 if periodic else .65)*np.linalg.norm(matrix[0])
        ax.set(xlim=(-extent,extent),ylim=(-extent,extent),aspect='equal',xlabel='x (angstrom)',ylabel='y (angstrom)',
            title=f"C3 cores; green rows; purple vertex clusters; red empty bands\nN(top)={m['actual_top_atoms']}; delta N={candidate.delta_n:+d}")
        fig.savefig(directory/(name+'.png'),dpi=150);plt.close(fig)
