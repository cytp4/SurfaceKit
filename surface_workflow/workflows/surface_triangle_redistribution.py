"""Periodic target-site matching and elastic redistribution for Surface 06 only."""
from __future__ import annotations

import time
import numpy as np
from scipy.optimize import linear_sum_assignment, minimize
from scipy.spatial import Delaunay

from .surface_slip import (
    _c3_mapping, _c3_orbits, _c3_rotation, _mic_vector,
    _select_exact_c3_triangle_sites, _validate_c3_compatible_centers,
)


def target_template(source, analysis, center_atom, n, orientation, branch=1):
    top = [i - 1 for i in analysis['top_indices_1based']]
    xyz = np.asarray(source.cart_coords)[top]
    slip = np.asarray(analysis['slip_vectors_cart_A'][0]) * (1 if branch == 1 else -1)
    target = xyz + slip
    keys = [source[i].species_string + repr(sorted((k, str(v)) for k, v in source[i].properties.items())) for i in top]
    options, failures = _validate_c3_compatible_centers(source, analysis, center_atom - 1, 'auto')
    for option in options:
        center = np.asarray(option['center_cart_A'])
        try:
            chosen, _, perimeter, rows, _, _ = _select_exact_c3_triangle_sites(
                source, target, center, np.asarray(analysis['basis_u_cart_A']),
                np.asarray(analysis['basis_v_cart_A']), orientation, n, 1e-6)
            smap, _ = _c3_mapping(source, xyz, center, tolerance_A=1e-6, keys=keys)
            tmap, _ = _c3_mapping(source, target[chosen], center, tolerance_A=1e-6, keys=[keys[i] for i in chosen])
            sorbits = _c3_orbits(smap)
            torbits = _c3_orbits(tmap)
            cost = np.empty((len(torbits), len(sorbits)))
            phase = {}
            for i, orbit in enumerate(torbits):
                for j, src in enumerate(sorbits):
                    choices = []
                    for member in src:
                        if len(src) != len(orbit): continue
                        ss = [member, smap[member], smap[smap[member]]][:len(src)]
                        tt = [orbit[0], tmap[orbit[0]], tmap[tmap[orbit[0]]]][:len(orbit)]
                        if any(keys[a] != keys[chosen[b]] for a, b in zip(ss, tt)):
                            continue
                        value = sum(np.dot(d, d) for d in
                                    [_mic_vector(source, xyz[a], target[chosen[b]]) for a, b in zip(ss, tt)])
                        choices.append((value, ss, tt))
                    value, ss, tt = min(choices, key=lambda x: x[0]) if choices else (np.inf, [], [])
                    cost[i, j] = value
                    phase[i, j] = ss, tt
            ii, jj = linear_sum_assignment(cost)
            if len(ii) != len(torbits):
                raise ValueError('Insufficient complete source orbits')
            core = {}
            for i, j in zip(ii, jj):
                ss, tt = phase[i, j]
                for a, b in zip(ss, tt):
                    core[a] = center + _mic_vector(source, center, target[chosen[b]])
            core_xyz = np.asarray(list(core.values()))
            radial = np.linalg.norm(core_xyz-center, axis=1)
            vertices = core_xyz[np.abs(radial-radial.max()) < 1e-6]
            return dict(top=top, xyz=xyz, center=center, center_type=option['center_type'],
                        source_mapping=smap, core=core, slip=slip, rows=rows,
                        vertices=vertices, keys=keys,
                        target_indices=[chosen[i] for i in range(len(chosen))])
        except ValueError as exc:
            failures.append(str(exc))
    raise ValueError('No complete target triangle: ' + ' | '.join(failures))


def periodic_mesh(xy, lattice2, with_triangles=False):
    """Delaunay edges touching the central cell, with exact image vectors."""
    inv = np.linalg.inv(lattice2)
    wrapped = (xy @ inv % 1.0) @ lattice2
    shifts = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]) @ lattice2
    points = (wrapped[None, :, :] + shifts[:, None, :]).reshape(-1, 2)
    mesh = Delaunay(points)
    count = len(xy)
    triangles = mesh.simplices[np.any(mesh.simplices // count == 4, axis=1)]
    edges = set()
    for triangle in triangles:
        for a, b in ((0, 1), (1, 2), (2, 0)):
            i, j = sorted((int(triangle[a] % count), int(triangle[b] % count)))
            if i != j:
                edges.add((i, j))
    edge_array = np.asarray(sorted(edges), dtype=int)
    triangle_ids = np.unique(np.sort(triangles % count, axis=1), axis=0)
    triangle_ids = triangle_ids[np.all(np.diff(triangle_ids, axis=1)>0, axis=1)]
    return (edge_array, triangle_ids) if with_triangles else edge_array


def redistribute(source, template, compression, dnn, width=2, heartbeat=None, maxiter=400,
                 corner_relaxed=False, corner_tolerance=.10):
    """Keep target triangle exact; optimize C3-bound outside coordinates."""
    lattice = np.asarray(source.lattice.matrix)
    e1 = lattice[0] / np.linalg.norm(lattice[0])
    normal = np.cross(lattice[0], lattice[1]); normal /= np.linalg.norm(normal)
    e2 = np.cross(normal, e1)
    basis = np.array([e1, e2])
    lattice2 = lattice[:2] @ basis.T
    inv = np.linalg.inv(lattice2)
    shifts = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]) @ lattice2
    original = template['xyz'] @ basis.T
    base = original.copy()
    center = template['center']
    for i, point in template['core'].items():
        base[i] = (center + (1-compression)*(point-center)) @ basis.T
    rotation = basis @ _c3_rotation(source) @ basis.T
    smap = template['source_mapping']
    orbits = [o for o in _c3_orbits(smap) if len(o)==3 and not set(o) & set(template['core'])]
    transform = np.zeros((len(base), 2, len(orbits)*2))
    for j, orbit in enumerate(orbits):
        i = orbit[0]
        for power in range(3):
            transform[i, :, 2*j:2*j+2] = np.linalg.matrix_power(rotation, power)
            i = smap[i]
    # Graph shells control the active boundary width. Farther atoms still move,
    # but their displacement penalty is stronger, absorbing cell compensation.
    initial_edges = periodic_mesh(original, lattice2)
    shells = np.full(len(base), len(base), dtype=int)
    shells[list(template['core'])] = 0
    for row in range(1, len(base)):
        for a, b in initial_edges:
            if shells[a] == row-1 and shells[b] > row: shells[b] = row
            if shells[b] == row-1 and shells[a] > row: shells[a] = row
        if not np.any(shells == row): break
    anchors = np.where(shells <= width, .0002, .003)
    corners = []
    for i in range(len(base)):
        if i not in template['core'] and min(np.linalg.norm(_mic_vector(source, template['xyz'][i], p)) for p in template['vertices']) <= 2*dnn:
            corners.append(i)
    strict_variables = transform.shape[-1]
    if corner_relaxed:
        extra = np.zeros((len(base), 2, 2*len(corners)))
        for j, i in enumerate(corners): extra[i, :, 2*j:2*j+2] = np.eye(2)
        transform = np.concatenate([transform, extra], axis=2)
    left, right = np.triu_indices(len(base), 1)
    # Fit near-side atoms to three parallel boundary bands. Corner atoms are
    # explicitly exempt; the remainder is a shape preference, not a rigid shell.
    vertices = (center+(1-compression)*(template['vertices']-center)) @ basis.T
    side_atoms, side_normals, side_origins = [], [], []
    for i in range(len(base)):
        if i in template['core'] or i in corners: continue
        point = (center + _mic_vector(source, center, template['xyz'][i])) @ basis.T
        choices=[]
        for a,b in ((0,1),(1,2),(2,0)):
            tangent=vertices[b]-vertices[a]; length=np.linalg.norm(tangent); tangent/=length
            outward=np.array([tangent[1],-tangent[0]])
            if np.dot(outward,center@basis.T-vertices[a])>0: outward=-outward
            along=np.dot(point-vertices[a],tangent); distance=np.dot(point-vertices[a],outward)
            if .5*dnn<along<length-.5*dnn and 0<distance<1.4*dnn:
                choices.append((distance,outward,vertices[a]))
        if choices:
            _, outward, origin=min(choices,key=lambda v:v[0])
            side_atoms.append(i); side_normals.append(outward)
            # Store image-consistent origin for coordinates in base's cell.
            side_origins.append(origin+(base[i]-point))
    side_atoms=np.asarray(side_atoms,dtype=int)
    side_normals=np.asarray(side_normals).reshape(-1,2)
    side_origins=np.asarray(side_origins).reshape(-1,2)
    heights=template['xyz'] @ normal
    all_heights=np.asarray(source.cart_coords) @ normal
    levels=sorted(set(np.round(all_heights,5)))
    top_height=float(np.max(heights))
    lower=[h for h in levels if h<top_height-.35]
    second_ids=[i for i,h in enumerate(all_heights) if lower and abs(h-max(lower))<.35]
    second=np.asarray(source.cart_coords)[second_ids] @ basis.T
    second_a=np.repeat(np.arange(len(base)),len(second)); second_b=np.tile(np.arange(len(second)),len(base))
    second_height=heights[second_a]-all_heights[np.asarray(second_ids)[second_b]]
    original_min=min(source.get_distance(template['top'][i],j) for i in range(len(base)) for j in second_ids)
    floors=[]
    for i,j in zip(second_a,second_b):
        radii=[getattr(source[k].specie,'covalent_radius',None) or 1.2 for k in (template['top'][i],second_ids[j])]
        floors.append(max(.75*original_min,.8*sum(radii)))
    floors=np.asarray(floors)

    def vectors(points, a, b):
        delta = points[b]-points[a]
        reduced = (delta @ inv + .5) % 1 - .5
        options = reduced @ lattice2
        images = options[:, None, :] + shifts[None, :, :]
        return images[np.arange(len(delta)), np.argmin(np.sum(images*images, axis=2), axis=1)]

    x = np.zeros(transform.shape[-1])
    reports = []
    last = time.monotonic()
    for iteration in range(5):
        points = base + np.einsum('ijk,k->ij', transform, x)
        edges, triangles = periodic_mesh(points, lattice2, with_triangles=True)
        ea, eb = edges.T
        def objective(values):
            nonlocal last
            p = base + np.einsum('ijk,k->ij', transform, values)
            grad = np.zeros_like(p)
            vec = vectors(p, ea, eb)
            length = np.maximum(np.linalg.norm(vec, axis=1), 1e-8)
            ratio = length/dnn
            error = ratio-1
            long = np.maximum(ratio-1.265, 0)
            short = np.minimum(ratio-.78, 0)
            loss = np.sum(error**2 + 100*long**2 + 100*short**2)
            slope = 2*(error + 100*long + 100*short)/dnn
            force = slope[:, None]*vec/length[:, None]
            np.add.at(grad, eb, force); np.add.at(grad, ea, -force)
            vec = vectors(p, left, right)
            length = np.maximum(np.linalg.norm(vec, axis=1), 1e-8)
            short = np.minimum(length/dnn-.78, 0)
            loss += 100*np.sum(short**2)
            force = (200*short/dnn/length)[:,None]*vec
            np.add.at(grad, right, force); np.add.at(grad, left, -force)
            # Smooth coordination barrier (four neighbors inside the hard
            # 1.30 dNN shell) uses all periodic pairs, including new connections.
            sigmoid=1/(1+np.exp(np.clip(40*(length/dnn-1.25),-60,60)))
            counts=np.zeros(len(p)); np.add.at(counts,left,sigmoid); np.add.at(counts,right,sigmoid)
            deficit=np.minimum(counts-4,0)
            loss+=10*np.sum(deficit**2)
            slope=20*(deficit[left]+deficit[right])*(-40/dnn)*sigmoid*(1-sigmoid)
            force=slope[:,None]*vec/length[:,None]
            np.add.at(grad,right,force); np.add.at(grad,left,-force)
            # Circumcircle penalty covers large holes even when no single
            # original neighbor edge crosses their interior.
            ta,tb,tc=triangles.T
            q=vectors(p,ta,tb); r=vectors(p,ta,tc); qr=r-q
            aa=np.maximum(np.linalg.norm(q,axis=1),1e-8)
            bb=np.maximum(np.linalg.norm(r,axis=1),1e-8)
            cc=np.maximum(np.linalg.norm(qr,axis=1),1e-8)
            area=q[:,0]*r[:,1]-q[:,1]*r[:,0]
            safe=np.where(np.abs(area)>1e-8,area,np.where(area>=0,1e-8,-1e-8))
            radius=aa*bb*cc/(2*np.abs(safe)*dnn)
            hole=np.maximum(radius-.82,0)
            loss+=100*np.sum(hole**2)
            ga=-q/aa[:,None]**2-r/bb[:,None]**2
            gb=q/aa[:,None]**2-qr/cc[:,None]**2
            gc=r/bb[:,None]**2+qr/cc[:,None]**2
            area_a=np.column_stack((q[:,1]-r[:,1],r[:,0]-q[:,0]))
            area_b=np.column_stack((r[:,1],-r[:,0]))
            area_c=np.column_stack((-q[:,1],q[:,0]))
            for ids,g,ar in ((ta,ga,area_a),(tb,gb,area_b),(tc,gc,area_c)):
                np.add.at(grad,ids,200*(hole*radius)[:,None]*(g-ar/safe[:,None]))
            if len(side_atoms):
                error=np.sum((p[side_atoms]-side_origins)*side_normals,axis=1)/dnn-.9
                loss+=.05*np.sum(error**2)
                np.add.at(grad,side_atoms,.1*error[:,None]*side_normals/dnn)
            delta=second[second_b]-p[second_a]
            delta=(delta@inv+.5)%1-.5
            images=(delta@lattice2)[:,None,:]+shifts[None,:,:]
            vec2=images[np.arange(len(delta)),np.argmin(np.sum(images**2,axis=2),axis=1)]
            dist=np.maximum(np.sqrt(np.sum(vec2**2,axis=1)+second_height**2),1e-8)
            short2=np.minimum((dist-floors)/dnn,0)
            loss+=100*np.sum(short2**2)
            np.add.at(grad,second_a,-200*short2[:,None]*vec2/(dnn*dist[:,None]))
            # A weak displacement penalty selects a deterministic local solution.
            displacement = p-base
            loss += np.sum(anchors[:,None]*displacement**2)/dnn**2
            grad += 2*anchors[:,None]*displacement/dnn**2
            jac = np.einsum('ijk,ij->k', transform, grad)
            if heartbeat and time.monotonic()-last >= 2:
                heartbeat(iteration=iteration, objective=float(loss)); last=time.monotonic()
            return float(loss), jac
        bounds = [(-2*dnn, 2*dnn)]*strict_variables
        corner_bound = corner_tolerance*dnn/(2*np.sqrt(2))
        bounds += [(-corner_bound, corner_bound)]*(len(x)-strict_variables)
        result = minimize(objective, x, jac=True, method='L-BFGS-B',
                          bounds=bounds,
                          options=dict(maxiter=maxiter, ftol=1e-12, gtol=1e-7))
        x = result.x
        reports.append(dict(success=bool(result.success), message=str(result.message),
                            iterations=int(result.nit), objective=float(result.fun)))
        updated = base + np.einsum('ijk,k->ij', transform, x)
        if np.array_equal(periodic_mesh(updated, lattice2), edges):
            break
    output = np.asarray(source.cart_coords).copy()
    displacement = (updated-original) @ basis
    output[template['top']] += displacement
    return output, reports
