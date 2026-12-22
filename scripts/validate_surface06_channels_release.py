"""Reproduce the v0.1.54 Surface-06 example; no other workflows are executed."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import time

import numpy as np
from scipy.optimize import linear_sum_assignment
from ase.geometry import get_distances

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pymatgen.io.vasp import Poscar
from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.surface_triangle_contraction import (
    surface_c3_triangle_contraction_candidates as search,
    generate_surface_c3_triangle_contraction as generate,
)


def independent_audit(source, candidate, ensemble):
    """Audit the re-read POSCAR with ASE distances and a Hungarian C3 bijection."""
    output=Poscar.from_file(candidate/'POSCAR').structure
    data=json.loads((candidate/'surface_triangle_contraction_info.json').read_text(encoding='utf-8'))
    c=data['candidate'];m=c['metrics'];mapping=c['original_to_output_index_1based']
    ids=np.array([i-1 for d in m['domains'] for i in d['output_indices_1based']])
    matrix=output.lattice.matrix
    _,distance=get_distances(output.cart_coords[ids],cell=matrix,pbc=[True,True,False])
    np.fill_diagonal(distance,np.inf)
    minimum=float(distance.min())
    assert minimum>=.75*ensemble.analysis['d_nn_A']-1e-8
    n=np.cross(matrix[0],matrix[1]);n/=np.linalg.norm(n)
    cross=np.array([[0,-n[2],n[1]],[n[2],0,-n[0]],[-n[1],n[0],0]])
    rotation=-.5*np.eye(3)+1.5*np.outer(n,n)+np.sqrt(3)/2*cross
    center=np.array(m['domains'][0]['center_cart_A'])
    rotated=(output.cart_coords-center)@rotation.T+center
    _,distance=get_distances(rotated,output.cart_coords,cell=matrix,pbc=[True,True,False])
    rows,cols=linear_sum_assignment(distance)
    residual=float(distance[rows,cols].max());assert residual<1e-6
    top=set(ensemble.analysis['top_indices_1based'])
    for i in range(1,len(source)+1):
        if i not in top:
            np.testing.assert_allclose(output[mapping[str(i)]-1].frac_coords,source[i-1].frac_coords,atol=1e-14,rtol=0)
    np.testing.assert_array_equal(matrix,source.lattice.matrix)
    for domain in m['domains']:
        actual=output.cart_coords[np.array(domain['output_indices_1based'])-1]
        _,d=get_distances(actual,np.array(domain['target_cart_A']),cell=matrix,pbc=[True,True,False])
        assert np.diag(d).max()<1e-6
        assert domain['atom_count']==domain['edge_atom_count']*(domain['edge_atom_count']+1)//2
    for ch in m['channels']:
        assert ch['occupancy']==0
        assert .9-1e-8<=ch['width_ratio_g0']<=1.1+1e-8
        p=np.array(ch['inner_points_cart_A']);q=np.array(ch['paired_points_cart_A'])
        np.testing.assert_allclose((q-p)@np.array(ch['outward_cart']),ch['width_A'],atol=1e-7)
    return dict(ase_minimum_top_top_A=minimum,independent_full_slab_C3_residual_A=residual,
                fixed_lower_layers=True,written_target_grids_exact=True)


def comparison(source, old, candidate, destination):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    c=candidate;m=c.metrics;matrix=source.lattice.matrix
    basis=np.array(m['empty_partition']['plane_basis_cart']);center=np.array(m['domains'][0]['center_cart_A'])
    extent=.68*np.linalg.norm(matrix[0])
    fig,axes=plt.subplots(1,3,figsize=(17,6),layout='constrained')
    for ax,s,title in zip(axes,(source,old,c.structure),('Original top layer','v0.1.53: redistributed exterior','v0.1.54: exact triangles + empty bands')):
        normal=np.cross(matrix[0],matrix[1]);normal/=np.linalg.norm(normal)
        height=s.cart_coords@normal;top=np.where(abs(height-height.max())<.35)[0]
        points=s.cart_coords[top]
        frac=s.lattice.get_fractional_coords(points-center);points-=np.floor(frac[:,:2]+.5)@matrix[:2]
        for ia in (-1,0,1):
            for ib in (-1,0,1):
                xy=(points+ia*matrix[0]+ib*matrix[1]-center)@basis.T
                ax.scatter(xy[:,0],xy[:,1],s=24,color='#3885ab',edgecolors='white',lw=.2)
        if s is c.structure:
            for domain,color in zip(m['domains'],('#e5a22a','#3885ab')):
                shift=-np.floor(s.lattice.get_fractional_coords(np.array(domain['center_cart_A'])-center)[:2]+.5)@matrix[:2]
                for ia in (-1,0,1):
                    for ib in (-1,0,1):
                        offset=shift+ia*matrix[0]+ib*matrix[1]-center
                        xy=(np.array(domain['target_cart_A'])+offset)@basis.T
                        ax.scatter(xy[:,0],xy[:,1],s=24,color=color,edgecolors='white',lw=.2)
                        ax.add_patch(Polygon((np.array(domain['vertices_cart_A'])+offset)@basis.T,fill=False,edgecolor=color,lw=.8))
            for ch in m['channels']:
                ax.add_patch(Polygon((np.array(ch['polygon_cart_A'])-center)@basis.T,color='red',alpha=.15))
        ax.set(xlim=(-extent,extent),ylim=(-extent,extent),aspect='equal',title=title+f'\nN(top)={len(top)}',xlabel='x (angstrom)',ylabel='y (angstrom)')
    fig.suptitle('Periodic top-layer comparison; red = intentional empty channels (not accidental vacancies)')
    fig.savefig(destination/'periodic_comparison.png',dpi=160)
    fig.savefig(destination/'periodic_comparison.svg')
    plt.close(fig)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=Path('0921-test/POSCAR'))
    p.add_argument('--old-poscar',type=Path,default=Path('docs/examples/surface06_v0.1.53/POSCAR'))
    p.add_argument('--output',type=Path,default=Path('diagnostics_20260924/surface06_v0_1_54'))
    p.add_argument('--example',type=Path,default=Path('docs/examples/surface06_v0.1.54'))
    args=p.parse_args()
    if args.output.exists() or args.example.exists(): raise FileExistsError('Use fresh output/example directories; never overwrite existing results.')
    s=Poscar.from_file(args.source).structure
    digest=hashlib.sha256(args.source.read_bytes()).hexdigest()
    assert digest=='7de5f1e59fdb0f9edccf5d33a368eec3627b911b7ec7da616a01448b0035c85f'
    start=time.monotonic()
    def progress(e):
        print(f"06 {e['stage']} {e['completed']}/{e['total_upper_bound']} accepted={e['accepted']} elapsed={e['elapsed_seconds']:.1f}s",flush=True)
    up=search(s,center_atom=111,edge_atom_count=8,progress_callback=progress)
    down=search(s,center_atom=111,edge_atom_count=8,orientation='down')
    assert up.accepted and down.accepted
    args.output.mkdir(parents=True);args.example.mkdir(parents=True)
    project=Project(args.output.resolve(),config=WorkflowConfig(encut_mode='fixed',encut=400))
    out=generate(project,args.source.resolve(),prepared_ensemble=up,output_root=args.output.resolve(),prepare_potcar=False)
    best=up.accepted[0];folder=Path(out['output_dir'])/best.candidate_id
    for name in ('POSCAR','INCAR','KPOINTS','structure.cif','structure.xyz','surface_triangle_contraction_info.json',
                 'displacement_and_regions.csv','channel_geometry.json','edge_pairs.csv','top_view.png','top_view.svg','periodic_top_view.png','periodic_top_view.svg'):
        shutil.copy2(folder/name,args.example/name)
    for name in ('surface_triangle_contraction_summary.json','surface_triangle_contraction_summary.csv'):
        shutil.copy2(Path(out['output_dir'])/name,args.example/name)
    shutil.copy2(args.source,args.example/'source_POSCAR')
    Poscar(down.accepted[0].structure,sort_structure=False).write_file(args.example/'POSCAR_down')
    comparison(s,Poscar.from_file(args.old_poscar).structure,best,args.example)
    proof=independent_audit(s,args.example,up)
    report=dict(source_sha256=digest,elapsed_seconds=time.monotonic()-start,up_accepted=len(up.accepted),
        down_accepted=len(down.accepted),up_trials=up.parameters['trial_counts'],down_trials=down.parameters['trial_counts'],
        maximum_size_certificate=up.parameters['maximum_size_certificate'],candidate=best.as_dict(),
        independent_audit=proof,scope='Surface 06 only; no VASP submitted; POTCAR not redistributed')
    (args.example/'verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(dict(example=str(args.example),independent_audit=proof,elapsed_seconds=report['elapsed_seconds']),indent=2))


if __name__=='__main__': main()
