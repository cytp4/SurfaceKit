"""Finite, exhaustive C3 four-support / r3 / junction adsorption construction.

Only used by the opt-in boundary-aware coordinated mode. No substrate edits.
"""
from collections import Counter
from itertools import combinations, product
import math

import numpy as np
from ase.geometry import find_mic
from scipy.optimize import minimize_scalar


def maximal_feasible_subsets(size, compatible, valid):
    """All inclusion-maximal *valid* subsets, not merely maximum cardinality.

    Upper nearest-neighbour bounds are not monotone: two added orbits may make
    each other valid. Therefore test all conflict-free subsets before dominance.
    """
    feasible = []
    def visit(i, chosen):
        if i == size:
            if valid(chosen):
                feasible.append(frozenset(chosen))
            return
        visit(i + 1, chosen)
        if all(compatible(i, j) for j in chosen):
            visit(i + 1, chosen + [i])
    visit(0, [])
    return [sorted(s) for s in feasible if not any(s < t for t in feasible)]


def _vectors(slab, origin, points):
    return find_mic(np.asarray(points) - origin, slab.lattice.matrix, pbc=(True, True, False))[0]


def _fingerprint(slab, targets, include_height=True):
    """Physical occupancy only; round before the final wrap (1.0 == 0.0)."""
    records=[]
    for target in targets:
        frac=slab.lattice.get_fractional_coords(target['cart_coord'])
        xy=np.round(frac[:2] % 1,8) % 1
        records.append((float(xy[0]),float(xy[1]),round(float(frac[2]),8) if include_height else 0.))
    return tuple(sorted(records))


def fit_site(slab, raw, element, mode, reference, manual_bond, height, scale=1.):
    """Same radius/bond/RMS safety semantics as regional mode, without widening
    the radius target to accommodate an impossible four-support geometry."""
    from .adsorption import _covalent_radius_A
    ids = [i - 1 for i in raw['support_indices_1based']]
    point = np.asarray(raw['cart_coord'], float)
    normal = np.cross(*slab.lattice.matrix[:2]); normal /= np.linalg.norm(normal)
    vectors = _vectors(slab, point, slab.cart_coords)
    radii = np.array([_covalent_radius_A(element) + _covalent_radius_A(s.specie.symbol) for s in slab])
    target = float(np.mean(radii[ids])) * scale
    if mode == 'reference_bond':
        target = float(reference.get('bond_target_A', reference['bond_mean_A']))
    elif mode == 'manual_bond':
        if manual_bond is None or manual_bond <= 0:
            raise ValueError('manual_bond requires a positive manual_bond_A')
        target = float(manual_bond)
    elif mode not in {'radius_scan', 'manual_height'}:
        raise ValueError('Unsupported coordinated bond mode')
    if mode == 'manual_height':
        z = float(np.max(slab.cart_coords @ normal)) + height - float(point @ normal)
    else:
        result = minimize_scalar(lambda z: float(np.mean((np.linalg.norm(vectors[ids] - z * normal, axis=1) - target)**2)),
                                 bounds=(0., 2 * target), method='bounded')
        z = float(result.x)
    distances = np.linalg.norm(vectors - z * normal, axis=1)
    bonds = distances[ids]
    rms = float(np.sqrt(np.mean((bonds - target)**2)))
    if (np.any(distances < .8 * radii - 1e-8) or np.any(bonds < .85 * target)
            or np.any(bonds > 1.20 * target) or rms > .15 * target):
        return None
    point = point + z * normal
    frac = slab.lattice.get_fractional_coords(point); frac[:2] %= 1
    return {**raw, 'cart_coord': slab.lattice.get_cartesian_coords(frac).tolist(), 'frac_coord': frac.tolist(),
            'target_bond_A': target, 'height_variant': f'{mode}_{scale:.2f}', 'height_source': mode,
            'initial_support_bond_lengths_A': bonds.tolist(), 'bond_target_rms_error_A': rms,
            'initial_minimum_substrate_distance_A': float(min(distances))}


def _raw(point, ids, region, label):
    return dict(cart_coord=np.asarray(point).tolist(), support_indices_1based=[int(i)+1 for i in ids],
                region=region, site_label=label, raw_site_type=label, operation='boundary_aware_adsorption',
                connects_both_domains=label == 'four_support', height_variant='raw')


def _rotate_sites(raw, context):
    output = []
    for site in raw:
        point = np.array(site['cart_coord']); ids = [i-1 for i in site['support_indices_1based']]
        for turn in range(3):
            output.append({**site, 'cart_coord': point.tolist(), 'support_indices_1based': [i+1 for i in ids]})
            point = context['center_cart_A'] + context['rotation'] @ (point-context['center_cart_A'])
            ids = [int(context['mapping'][i]) for i in ids]
    return output


def edge_layouts(slab, provenance, context):
    """Ordered nearest exterior row; enumerate all phase/row-offset pairings."""
    from .surface_slip_plots import project_registry_top_layer, triangle_outline
    ids, xy, shifted, basis = project_registry_top_layer(slab, provenance, context['center_cart_A'])
    if np.count_nonzero(shifted)<3:raise ValueError('Coordinated mode requires a complete ideal shifted triangle.')
    vertices = triangle_outline(xy[shifted]); a, b = vertices[:2]
    sides=np.linalg.norm(vertices-np.roll(vertices,1,axis=0),axis=1)
    n=int(round(float(sides[0]/context['d_nn_A'])))+1
    if np.ptp(sides)>1e-5 or np.count_nonzero(shifted)!=n*(n+1)//2:
        raise ValueError('Shifted domain is not a complete regular ideal triangle.')
    for start,end in zip(vertices,np.roll(vertices,-1,axis=0)):
        direction=end-start;rel=xy[shifted]-start
        if np.any(direction[0]*rel[:,1]-direction[1]*rel[:,0]<-1e-5):
            raise ValueError('Shifted domain does not fit the audited triangular boundary.')
    tangent = (b-a)/np.linalg.norm(b-a)
    outward = np.array([tangent[1], -tangent[0]])
    d = context['d_nn_A']; length = np.linalg.norm(b-a)
    row = sorted([(float((p-a)@tangent), int(i), p) for i,p,s in zip(ids,xy,shifted)
                  if s and abs(float((p-a)@outward)) < 1e-6], key=lambda x:x[0])
    exterior = []
    for ia, ib in product((-1,0,1), repeat=2):
        shift = (ia*slab.lattice.matrix[0]+ib*slab.lattice.matrix[1]) @ basis.T
        for i,p in zip(ids,xy):
            if provenance[i] not in {'unshifted_interior','boundary_unshifted_side'}: continue
            p = p + shift; t = float((p-a)@tangent); gap = float((p-a)@outward)
            if -.6*d <= t <= length+.6*d and 1e-6 < gap <= 2*d:
                exterior.append((gap,t,int(i),p))
    if not exterior or len(row)<3: return [], vertices, basis
    # Do not jump over the first ideal row to manufacture a wider corridor.
    gap = min(v[0] for v in exterior)
    outer = sorted([v for v in exterior if abs(v[0]-gap)<.05*d], key=lambda x:x[1])
    output = []
    for phase in range(3):
        starts = list(range(phase, len(row)-1, 3))
        if not starts: continue
        for first in range(len(outer)-1):
            pairs = []; anchors = []; good=True
            for k,i in enumerate(starts):
                j=first+3*k
                if j+1>=len(outer): good=False;break
                left, right=row[i:i+2],outer[j:j+2]
                if (abs((right[1][1]-right[0][1])-d)>.05*d or
                    min(left[1][0],right[1][1])-max(left[0][0],right[0][1])<=1e-6):
                    good=False;break
                supports=[left[0][1],left[1][1],right[0][2],right[1][2]]
                point=context['center_cart_A']+np.mean([left[0][2],left[1][2],right[0][3],right[1][3]],axis=0)@basis
                pairs.append(_raw(point,supports,'boundary','four_support'))
                if k<len(starts)-1:
                    anchors.append((row[i+2][1],outer[j+2][2]))
            if good:
                rotated_anchors=[]
                for x,y in anchors:
                    for turn in range(3):
                        rotated_anchors.append((x,y))
                        x,y=int(context['mapping'][x]),int(context['mapping'][y])
                output.append(dict(phase=phase,outer_start=first,sites=_rotate_sites(pairs,context),
                                   skipped_pairs=rotated_anchors))
    return output, vertices, basis


def domain_patterns(slab, provenance, context, region, require_c3=True):
    """Full raw hollow phases before height filtering, never partial survivors."""
    from .adsorption import _strict_domain_site_membership, _c3_site_orbits
    # Enumerate actual nearest-neighbour triangles. Fractional component
    # rounding is not a minimum-image operation in an oblique surface cell.
    labels={region, 'boundary_shifted_side' if region=='shifted_interior' else 'boundary_unshifted_side'}
    ids=[i for i,p in enumerate(provenance) if p in labels]
    raw=[]; seen=set(); d=context['d_nn_A']
    for i in ids:
        vectors=_vectors(slab,slab[i].coords,slab.cart_coords[ids])
        neighbors=[k for k,v in enumerate(vectors) if abs(np.linalg.norm(v)-d)<1e-5]
        for j,k in combinations(neighbors,2):
            if abs(np.linalg.norm(vectors[j]-vectors[k])-d)>1e-5:continue
            key=tuple(sorted((i,ids[j],ids[k])))
            if key in seen:continue
            seen.add(key)
            point=slab[i].coords+(vectors[j]+vectors[k])/3
            site=_raw(point,key,region,'hollow')
            if _strict_domain_site_membership(site,provenance,region)[0]:raw.append(site)
    basis=np.column_stack((context['basis_u_cart_A'],context['basis_v_cart_A']))
    groups={}
    for site in raw:
        v=_vectors(slab,context['center_cart_A'],[site['cart_coord']])[0]
        uv=np.linalg.lstsq(basis,v,rcond=None)[0]
        offset=np.mod(uv,1);offset[np.isclose(offset,1,atol=1e-6)|np.isclose(offset,0,atol=1e-6)]=0
        integer=np.rint(uv-offset).astype(int)
        key=(*np.round(offset,6),int(integer[0]-integer[1])%3)
        residual=float(np.linalg.norm(v-basis@(offset+integer)))
        if residual>1e-6:continue
        groups.setdefault(key,[]).append({**site,'template_phase':list(key),
            'template_integer_coordinate':integer.tolist(),'template_lattice_residual_A':residual,
            'domain_coverage':'sqrt3xsqrt3_R30','height_variant':'raw'})
    patterns=[]
    for key,sites in sorted(groups.items()):
        orbits=_c3_site_orbits(slab,sites,context)
        if not require_c3 or sum(map(len,orbits))==len(sites):
            patterns.append(dict(phase=list(key),targets=sites))
    return patterns


def _disjoint_support(targets):
    supports=[i for s in targets for i in s['support_indices_1based']]
    return len(supports)==len(set(supports))


def local_domain_patterns(slab, provenance, context, region, layout, raw_patterns=None):
    """C3-related sector phases, with vacancies only at support conflicts.

    Each orbit has one representative in the same 120-degree wedge. Its r3
    phase selects a local template; the other wedges are its rotated images,
    not an independently chosen mixture. Enumerate all maximal compatible
    orbit subsets and require every skipped edge atom to have a hollow anchor.
    """
    from .adsorption import _c3_site_orbits
    raw=[s for g in (raw_patterns if raw_patterns is not None else domain_patterns(slab,provenance,context,region,False)) for s in g['targets']]
    orbits=_c3_site_orbits(slab,raw,context)
    normal=np.cross(*slab.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
    u=np.array(context['basis_u_cart_A']);u/=np.linalg.norm(u);v=np.cross(normal,u)
    blocked={i for s in layout['sites'] for i in s['support_indices_1based']}
    side=0 if region=='shifted_interior' else 1
    anchors={pair[side]+1 for pair in layout['skipped_pairs']}
    groups={}
    for orbit in orbits:
        if not _disjoint_support(orbit) or any(blocked.intersection(s['support_indices_1based']) for s in orbit):continue
        def angle(s):
            vec=_vectors(slab,context['center_cart_A'],[s['cart_coord']])[0]
            return float(np.arctan2(vec@v,vec@u)%(2*math.pi))
        representative=min(orbit,key=angle)
        phase=tuple(representative['template_phase'])
        orbit=[{**s,'local_sector_index':min(2,int(angle(s)/(2*math.pi/3))),
                 'local_phase_reference_cart_A':representative['cart_coord']} for s in orbit]
        groups.setdefault(phase,[]).append(orbit)
    result=[]
    for phase,pool in sorted(groups.items()):
        supports=[{i for s in o for i in s['support_indices_1based']} for o in pool]
        conflict_free={(i,j):not supports[i].intersection(supports[j]) and
                       _clear(slab,pool[i]+pool[j],.9*math.sqrt(3)*context['d_nn_A'])
                       for i,j in combinations(range(len(pool)),2)}
        compatible=lambda i,j:conflict_free[tuple(sorted((i,j)))]
        valid=lambda chosen: anchors <= set().union(*(supports[i] for i in chosen))
        for subset in maximal_feasible_subsets(len(pool),compatible,valid):
            targets=[{**s,'domain_coverage':'local_c3_related_r3','local_sector_template_phase':list(phase)}
                     for i in subset for s in pool[i]]
            if targets:result.append(dict(phase=list(phase),targets=targets,
                local_phase_interface_omitted_orbits=len(pool)-len(subset),
                omitted_interface_orbit_sites=[s['cart_coord'] for i,o in enumerate(pool) if i not in subset for s in o]))
    return result


def anchor_compatible(slab, left, right, pairs, context):
    # Every skipped pair must have inward hollow anchors on both sides which
    # oppose the same segment (no pairing with a different repeated cell).
    normal=np.cross(*slab.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
    for a,b in pairs:
        axis=_vectors(slab,slab[a].coords,[slab[b].coords])[0]
        axis-=normal*(axis@normal);axis/=np.linalg.norm(axis)
        tangent=np.cross(normal,axis)
        l=[s for s in left if a+1 in s['support_indices_1based']]
        r=[s for s in right if b+1 in s['support_indices_1based']]
        if not any(abs(float(_vectors(slab,x['cart_coord'],[y['cart_coord']])[0]@tangent))<=.1*context['d_nn_A']
                   for x in l for y in r):return False
    return True


def _distances(slab, targets):
    if not targets:return np.zeros((0,0))
    points=np.array([t['cart_coord'] for t in targets])
    return np.linalg.norm(find_mic((points[:,None]-points).reshape(-1,3),slab.lattice.matrix,
                                  pbc=(True,True,False))[0],axis=1).reshape(len(points),len(points))


def _clear(slab, targets, minimum):
    distances=_distances(slab,targets);np.fill_diagonal(distances,np.inf)
    return bool(np.all(distances>=minimum-1e-8))


def junction_sites(slab, provenance, context, vertices, basis):
    """Finite 3/4-support centroids in a two-NN-shell corner neighbourhood."""
    top=[i for i,l in enumerate(provenance) if l!='deeper_layer']
    centers=context['center_cart_A']+vertices@basis
    raw=[];seen=set();d=context['d_nn_A']
    for center in centers:
        vectors=_vectors(slab,center,slab.cart_coords[top])
        pool=[(top[k],center+v) for k,v in enumerate(vectors) if np.linalg.norm(v)<=2.05*d]
        for count in (3,4):
            for support in combinations(pool,count):
                points=np.array([p for _,p in support]);point=points.mean(axis=0)
                if np.max(np.linalg.norm(points-point,axis=1))>1.15*d:continue
                if np.linalg.norm(point-center)>2*d:continue
                # Junction sites must touch different domains or active seam,
                # not become a second arbitrary template inside an ideal core.
                labels={provenance[i] for i,_ in support}
                if ('shifted_interior' in labels and labels<={'shifted_interior','boundary_shifted_side'}) or ('unshifted_interior' in labels and labels<={'unshifted_interior','boundary_unshifted_side'}):continue
                site=_raw(point,[i for i,_ in support],'boundary','junction')
                key=(_fingerprint(slab,[site],include_height=False),tuple(sorted(site['support_indices_1based'])))
                if key not in seen:seen.add(key);raw.append(site)
    return raw


def coordinated_combinations(slab, provenance, metadata, element, mode, reference,
                             manual_bond, height, minimum, sampling, spacing=(.9*math.sqrt(3),2.2), geometry=None):
    from .adsorption import (_strict_c3_context,_covalent_radius_A,_c3_site_orbits,
                            _adsorption_geometry_score)
    from .surface_slip import _c3_mapping
    if len(spacing)!=2 or not 0<spacing[0]<=spacing[1]:raise ValueError('Invalid junction spacing bounds')
    context=_strict_c3_context(slab,provenance,metadata);d=context['d_nn_A']
    if context['mapping_residual_A']>1e-5:
        raise ValueError('Coordinated mode requires exact source C3 (residual <= 1e-5 A).')
    context['mapping_tolerance_A']=1e-5
    minimum=float(minimum or max(1.2,1.6*_covalent_radius_A(element)))
    layouts,vertices,basis=(geometry.edge_layouts(context) if geometry is not None else edge_layouts(slab,provenance,context))
    patterns=[geometry.domain_patterns(context,r) if geometry is not None else domain_patterns(slab,provenance,context,r)
              for r in ('shifted_interior','unshifted_interior')]
    regional_pairs=list(product(layouts,*patterns))
    new_pairs=[]
    for layout in layouts:
        local=[local_domain_patterns(slab,provenance,context,r,layout,
                    geometry.domain_patterns(context,r,False) if geometry is not None else None)
               for r in ('shifted_interior','unshifted_interior')]
        new_pairs.extend((layout,left,right) for left,right in product(*local))
    reasons=Counter();combos=[];scores=[];seen=set()
    scales=(.95,1.,1.05) if sampling=='scan' else (1.,)
    raw_junctions=junction_sites(slab,provenance,context,vertices,basis) if layouts else []
    cache={}
    def fitted(raw,scale):
        key=(tuple(np.round(raw['cart_coord'],7)),tuple(raw['support_indices_1based']),raw['site_label'],scale)
        if key not in cache:cache[key]=fit_site(slab,raw,element,mode,reference,manual_bond,height,scale)
        if cache[key] is None:return None
        # Geometry may be shared by two families; their phase/sector audit must
        # not be inherited from whichever family populated the cache first.
        geometry_keys=('cart_coord','frac_coord','target_bond_A','height_variant','height_source',
                       'initial_support_bond_lengths_A','bond_target_rms_error_A','initial_minimum_substrate_distance_A')
        return {**raw,**{k:cache[key][k] for k in geometry_keys}}
    top=[i for i,l in enumerate(provenance) if l!='deeper_layer']
    def coordination(site, count=None, include_short=False):
        ds=np.linalg.norm(_vectors(slab,site['cart_coord'],slab.cart_coords[top]),axis=1)
        bonded={top[i]+1 for i,x in enumerate(ds) if (include_short or .85*site['target_bond_A']<=x) and x<=1.20*site['target_bond_A']}
        return (len(bonded)==count if count else len(bonded) in (3,4)) and set(site['support_indices_1based'])<=bonded
    trials=[('global_single_phase',*p) for p in regional_pairs]+[('local_r3_disjoint_support',*p) for p in new_pairs]
    for (family,layout,left,right),scale in product(trials,scales):
        local_family=family=='local_r3_disjoint_support'
        if not local_family and not anchor_compatible(slab,left['targets'],right['targets'],layout['skipped_pairs'],context):
            reasons['incompatible_opposing_hollow_anchors']+=1;continue
        raw=layout['sites']+left['targets']+right['targets']
        if local_family and not _disjoint_support(raw):
            reasons['shared_substrate_support']+=1;continue
        base=[fitted(s,scale) for s in raw]
        if any(s is None for s in base):reasons['support_height_or_substrate_contact']+=1;continue
        if any(not coordination(s,4 if s['site_label']=='four_support' else 3,local_family) for s in base):
            reasons['unexpected_support_coordination']+=1;continue
        if not _clear(slab,base,minimum):reasons['adsorbate_collision']+=1;continue
        if any(not _clear(slab,[s for s in base if s['region']==r],(0.9 if local_family else 1)*math.sqrt(3)*d-1e-6)
               for r in ('shifted_interior','unshifted_interior')):
            reasons['periodic_r3_conflict']+=1;continue
        fitted_j=[fitted(s,scale) for s in raw_junctions]
        fitted_j=[s for s in fitted_j if s is not None and coordination(s,
            len(s['support_indices_1based']) if local_family else None,local_family)]
        orbits=_c3_site_orbits(slab,fitted_j,context)
        if local_family:orbits=[o for o in orbits if _disjoint_support(base+o)]
        lower=max(minimum,spacing[0]*d);upper=spacing[1]*d
        orbits=[o for o in orbits if _clear(slab,o,lower) and all(
            min(np.linalg.norm(_vectors(slab,s['cart_coord'],[t['cart_coord'] for t in base]),axis=1))>=lower-1e-8 for s in o)]
        conflicts={(i,j):_clear(slab,orbits[i]+orbits[j],lower) and
            (not local_family or _disjoint_support(orbits[i]+orbits[j])) for i,j in combinations(range(len(orbits)),2)}
        def valid(chosen):
            targets=base+[s for i in chosen for s in orbits[i]]
            distances=_distances(slab,targets);np.fill_diagonal(distances,np.inf)
            return all(lower-1e-8<=min(row)<=upper+1e-8 for row in distances[len(base):])
        for subset in maximal_feasible_subsets(len(orbits),lambda i,j:conflicts[tuple(sorted((i,j)))],valid):
            targets=base+[s for i in subset for s in orbits[i]]
            try:
                _,residual=_c3_mapping(slab,[s['cart_coord'] for s in targets],context['center_cart_A'],tolerance_A=1e-5,
                    keys=[f"{s['region']}:{s['site_label']}:{s['height_variant']}" for s in targets])
            except ValueError:reasons['final_c3_failure']+=1;continue
            fingerprint=_fingerprint(slab,targets)
            if fingerprint in seen:continue
            seen.add(fingerprint);combos.append(targets)
            pair_distances=_distances(slab,targets)[np.triu_indices(len(targets),1)]
            scores.append({**_adsorption_geometry_score(slab,targets),
                'minimum_pair_distance_A':float(min(pair_distances)),
                'candidate_family':family,'support_sharing_allowed':not local_family,
                'local_phase_interface_omitted_orbits':left.get('local_phase_interface_omitted_orbits',0)+right.get('local_phase_interface_omitted_orbits',0),
                'omitted_interface_orbit_sites':left.get('omitted_interface_orbit_sites',[])+right.get('omitted_interface_orbit_sites',[]),
                'mean_pair_distance_A':float(np.mean(pair_distances)),'edge_phase':layout['phase'],
                'outer_start':layout['outer_start'],'skipped_support_pairs_1based':[[a+1,b+1] for a,b in layout['skipped_pairs']],
                'shifted_template_audit':left['phase'],'unshifted_template_audit':right['phase'],
                'junction_orbits':subset,'junction_orbit_pool_size':len(orbits),
                'four_support_indices_1based':[s['support_indices_1based'] for s in layout['sites']],
                'adsorbate_count':len(targets),'height_variant_scale':scale,
                'final_adsorbate_c3_residual_A':residual,
                'lateral_configuration_id':f'coordinated_{len(combos):06d}'})
    if not layouts:reasons['no_complete_opposing_edge_layout']=1
    for region, choices in zip(('shifted','unshifted'),patterns):
        if not choices:reasons[f'{region}_no_full_single_phase_r3_closed_under_source_C3']=1
    return combos,dict(c3_context=dict(center_cart_A=context['center_cart_A'].tolist(),mapping_residual_A=context['mapping_residual_A']),
        combination_scores=scores,rejection_counts=dict(reasons),edge_layout_count=len(layouts),
        shifted_pattern_count=len(patterns[0]),unshifted_pattern_count=len(patterns[1]),
        local_phase_pair_count=len(new_pairs),
        candidate_family_counts=dict(Counter(s['candidate_family'] for s in scores)),
        junction_seed_count=len(raw_junctions),junction_spacing_ratios=list(spacing),
        template_basis_cart_A=[(context['basis_u_cart_A']+context['basis_v_cart_A']).tolist(),
            (-context['basis_u_cart_A']+2*context['basis_v_cart_A']).tolist()],
        finite_catalog_exhausted=True,minimum_adsorbate_distance_A=minimum,
        unique_lateral_configuration_count=len({_fingerprint(slab,t,include_height=False) for t in combos}))
