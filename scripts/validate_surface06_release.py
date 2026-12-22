"""Reproduce only Surface 06 and export the release's auditable Au example.

Run from the repository root with its Python environment. No other workflow
tests, scheduler actions, or edits to the input structures are performed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pymatgen.io.vasp import Poscar
from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.surface_slip import _mic_vector, _periodic_boundary_topology_metrics
from surface_workflow.workflows.surface_triangle_contraction import (
    surface_c3_triangle_contraction_candidates, generate_surface_c3_triangle_contraction,
)


def comparison_plot(source, old, candidate, analysis, destination):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    center=np.asarray(candidate.metrics['target_center_cart_A'])
    matrix=np.asarray(source.lattice.matrix)
    extent=.58*np.linalg.norm(matrix[0])
    fig, axes=plt.subplots(1,3,figsize=(16,5.8),layout='constrained')
    core={int(candidate.original_to_output_index_1based[str(i)])-1 for i in candidate.metrics['inner_source_indices_1based']}
    for ax, model, title, is_new in zip(axes,[source,old,candidate.structure],
        ['Original top layer','v0.1.52 diagnostic: large holes','v0.1.53: complete triangle + redistribution'],[False,False,True]):
        xyz=np.asarray(model.cart_coords)
        top=np.where(np.abs(xyz[:,2]-xyz[:,2].max())<.35)[0]
        second=np.where(np.abs(xyz[:,2]-np.sort(np.unique(np.round(xyz[:,2],5)))[-2])<.35)[0]
        audit=_periodic_boundary_topology_metrics(model,list(top),set(top),list(second),analysis['d_nn_A'],.75,1.30)
        wrapped=np.array([center+_mic_vector(model,center,p) for p in xyz])
        for i in (-1,0,1):
            for j in (-1,0,1):
                points=wrapped+matrix[0]*i+matrix[1]*j
                ax.scatter(points[top,0]-center[0],points[top,1]-center[1],s=57,
                    c=['#e89928' if is_new and k in core else '#387a9e' for k in top],edgecolors='white',linewidths=.3)
        if is_new:
            for side in candidate.metrics['boundary_frame']['sides']:
                ends=np.asarray(side['endpoints_cart_A'])-center
                ax.plot(ends[:,0],ends[:,1],color='#cc3030',lw=1.4)
            corners=[int(candidate.original_to_output_index_1based[str(i)])-1 for i in candidate.metrics['corner_source_indices_1based']]
            p=wrapped[corners]-center
            ax.scatter(p[:,0],p[:,1],s=85,facecolors='none',edgecolors='#767676',linewidths=.6)
        worst=max(audit['boundary_delaunay_triangles'],key=lambda t:t['circumradius_A'])
        indices=[i-1 for i in worst['indices_1based']]
        p=xyz[indices[0]]
        points=np.array([p,p+_mic_vector(model,p,xyz[indices[1]]),p+_mic_vector(model,p,xyz[indices[2]])])[:,:2]
        cc=np.linalg.solve(2*(points[1:]-points[0]),np.sum(points[1:]**2,axis=1)-np.sum(points[0]**2))
        wrapped_cc=center+_mic_vector(model,center,np.array([*cc,center[2]]))
        ax.add_patch(Circle(wrapped_cc[:2]-center[:2],worst['circumradius_A'],fill=False,color='#932785',lw=1.5))
        ax.set(xlim=(-extent,extent),ylim=(-extent,extent),aspect='equal',xlabel='x (angstrom)',ylabel='y (angstrom)',
               title=f"{title}\nN(top)={len(top)}; max empty radius={audit['boundary_max_void_radius_A']:.3f} A")
        ax.grid(alpha=.12)
    fig.suptitle('Periodic top-view comparison | orange: intact 36-atom triangle | red: three sides | purple: largest void')
    fig.savefig(destination/'periodic_comparison.png',dpi=180)
    fig.savefig(destination/'periodic_comparison.svg')
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=Path('0921-test/POSCAR'))
    parser.add_argument('--old-poscar',type=Path,required=True)
    parser.add_argument('--output',type=Path,default=Path('diagnostics_20260923/surface06_v0_1_53'))
    parser.add_argument('--example',type=Path,default=Path('docs/examples/surface06_v0.1.53'))
    args=parser.parse_args()
    if args.output.exists() or args.example.exists():
        raise FileExistsError('Use fresh output and example directories; prior results are preserved.')
    # Check output access before spending time on the geometry search.
    args.output.mkdir(parents=True)
    args.example.mkdir(parents=True)
    s=Poscar.from_file(args.source).structure
    started=time.monotonic()
    def progress(e):
        print(f"06 {e['stage']} {e['completed']}/{e['total_upper_bound']} accepted={e['accepted']} elapsed={e['elapsed_seconds']:.1f}s",flush=True)
    ensemble=surface_c3_triangle_contraction_candidates(s,center_atom=111,edge_atom_count=8,progress_callback=progress,
        construction_mode='boundary_redistributed')
    if not ensemble.accepted: raise AssertionError('Release gate: no accepted n=8/up geometry')
    project=Project(args.output.resolve(),config=WorkflowConfig(encut_mode='fixed',encut=400))
    result=generate_surface_c3_triangle_contraction(project,args.source.resolve(),prepared_ensemble=ensemble,
        output_root=args.output.resolve(),prepare_potcar=False)
    best=ensemble.accepted[0]
    source_dir=Path(result['output_dir'])/best.candidate_id
    for path in source_dir.iterdir():
        if path.is_file() and path.name not in ('POTCAR','vasp.lsf'): shutil.copy2(path,args.example/path.name)
    shutil.copy2(args.source,args.example/'source_POSCAR')
    comparison_plot(s,Poscar.from_file(args.old_poscar).structure,best,ensemble.analysis,args.example)
    report=dict(source_sha256=hashlib.sha256(args.source.read_bytes()).hexdigest(),accepted=len(ensemble.accepted),
                trial_counts=ensemble.parameters['trial_counts'],best_candidate=best.as_dict(),
                parameters=ensemble.parameters,elapsed_seconds=time.monotonic()-started,output=result['output_dir'],
                example=str(args.example.resolve()),potcar_included=False,
                notice='Geometry-screened initial structure; supply local licensed POTCAR before VASP. No job submitted.')
    (args.example/'verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps({k:report[k] for k in ('accepted','trial_counts','elapsed_seconds','output','example')},indent=2))


if __name__=='__main__': main()
