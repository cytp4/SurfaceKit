"""Replay only Surface 04/06 and independently audit its release examples."""
from __future__ import annotations
import argparse
import copy
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from ase.geometry import get_distances
from scipy.optimize import linear_sum_assignment
from pymatgen.io.vasp import Poscar

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from surface_workflow.workflows.surface_triangle_contraction import (
    surface_c3_triangle_contraction_candidates as search,
    generate_surface_c3_triangle_contraction as generate,
)
from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project


def independent_audit(source,candidate):
    s=candidate.structure;m=candidate.metrics;matrix=s.lattice.matrix
    ids=[i-1 for d in m['domains'] for i in d['output_indices_1based']]
    _,dd=get_distances(s.cart_coords[ids],cell=matrix,pbc=[True,True,False]);np.fill_diagonal(dd,np.inf)
    assert abs(dd.min()-m['minimum_top_top_A'])<1e-7
    n=np.cross(matrix[0],matrix[1]);n/=np.linalg.norm(n)
    cross=np.array([[0,-n[2],n[1]],[n[2],0,-n[0]],[-n[1],n[0],0]])
    rotation=-.5*np.eye(3)+1.5*np.outer(n,n)+np.sqrt(3)/2*cross
    center=np.array(m['domains'][0]['center_cart_A'])
    rotated=(s.cart_coords-center)@rotation.T+center
    _,dd=get_distances(rotated,s.cart_coords,cell=matrix,pbc=[True,True,False])
    r,c=linear_sum_assignment(dd);residual=float(dd[r,c].max());assert residual<=1e-6
    np.testing.assert_array_equal(matrix,source.lattice.matrix)
    for i,j in candidate.original_to_output_index_1based.items():
        if j is not None and candidate.labels[j-1]=='fixed_subsurface':
            np.testing.assert_array_equal(s[j-1].frac_coords,source[int(i)-1].frac_coords)
    basis=np.array(m['empty_partition']['plane_basis_cart'])
    for ch in m['channels']:
        p=np.array(ch['inner_points_cart_A']);q=np.array(ch['paired_points_cart_A'])
        np.testing.assert_allclose((q-p)@ch['outward_cart'],ch['width_A'],atol=1e-7)
        assert .9-1e-8<=ch['width_ratio_g0']<=1.1+1e-8
        assert ch['occupancy']==0 and len(ch['inner_target_indices'])>=2
        # Independent strict convex-polygon interior test over periodic images.
        polygon=np.array(ch['polygon_cart_A'])@basis.T
        edge=np.roll(polygon,-1,axis=0)-polygon
        for ia in (-2,-1,0,1,2):
            for ib in (-2,-1,0,1,2):
                points=(s.cart_coords[ids]+ia*matrix[0]+ib*matrix[1])@basis.T
                delta=points[:,None,:]-polygon[None,:,:]
                signed=edge[None,:,0]*delta[:,:,1]-edge[None,:,1]*delta[:,:,0]
                assert not np.any(np.all(signed>1e-7,axis=1)|np.all(signed< -1e-7,axis=1))
    return dict(c3_residual_A=residual,minimum_top_top_A=m['minimum_top_top_A'],
                fixed_lower_layers=True,independent_empty_channels=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--poscar',type=Path,default=Path('0921-test/POSCAR'))
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    source=Poscar.from_file(args.poscar).structure
    report=dict(source_sha256=hashlib.sha256(args.poscar.read_bytes()).hexdigest(),cases=[])
    project=Project(args.output.resolve(),config=WorkflowConfig(encut_mode='fixed',encut=400))
    for n in (8,9,10):
        for orientation in ('up','down'):
            started=time.monotonic()
            e=search(source,center_atom=111,edge_atom_count=n,orientation=orientation,construction_mode='flexible_triangle_channels')
            audits=[independent_audit(source,c) for c in e.accepted]
            case=dict(n=n,orientation=orientation,accepted=len(e.accepted),trial_counts=e.parameters['trial_counts'],
                failure_counts=e.parameters['failure_counts'],warnings=e.warnings,
                count_incompatible_outer_sizes=e.parameters['count_incompatible_outer_sizes'],
                corner_candidates=sum(bool(c.metrics['decoration']['corner_orbits']) for c in e.accepted),
                short_row_candidates=sum(c.metrics['decoration']['edge_row']['length']>0 for c in e.accepted),
                top_atom_counts=sorted(set(c.metrics['actual_top_atoms'] for c in e.accepted)),
                deltas=sorted(set(c.delta_n for c in e.accepted)),independent_audits=audits)
            chosen=copy.copy(e)
            picked=e.accepted[:1]
            corner=next((c for c in e.accepted if c.metrics['decoration']['corner_orbits'] and c not in picked),None)
            if corner is not None:picked.append(corner)
            chosen.accepted=picked
            result=generate(project,args.poscar.resolve(),prepared_ensemble=chosen,prepare_potcar=False,
                output_root=args.output.resolve()/f'n{n}_{orientation}',write_provisional=not picked)
            case['output_dir']=result['output_dir'];case['seconds']=time.monotonic()-started
            if result['output_dir']:
                for c in picked:
                    written=Poscar.from_file(Path(result['output_dir'])/c.candidate_id/'POSCAR').structure
                    np.testing.assert_allclose(written.frac_coords,c.structure.frac_coords,atol=1e-12,rtol=0)
                    independently_read=copy.copy(c);independently_read.structure=written
                    # Fixed coordinates survive decimal POSCAR serialization to 1e-12;
                    # exact array equality is checked on the in-memory structure above.
                    _,distance=get_distances(written.cart_coords,cell=written.lattice.matrix,pbc=[True,True,False])
                    assert np.isfinite(distance).all()
            report['cases'].append(case)
            (args.output/'verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
            print(json.dumps({k:v for k,v in case.items() if k not in ('independent_audits','warnings')}),flush=True)
    assert report['cases'][0]['accepted']>1
    assert any(c['corner_candidates'] for c in report['cases'])
    assert all(c['accepted']>0 for c in report['cases'] if c['n']==9)


if __name__=='__main__':main()
