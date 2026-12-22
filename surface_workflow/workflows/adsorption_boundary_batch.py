"""05/03-only multi-source discovery, preview reuse and isolated output."""
import csv
from datetime import datetime
import hashlib
from pathlib import Path
import re

from ..summary import write_workflow_json


def parse_candidate_selection(text, count):
    if text.strip().lower() == 'all': return list(range(count))
    chosen=set()
    for token in text.replace(',', ' ').split():
        match=re.fullmatch(r'(\d+)(?:[-:](\d+))?',token)
        if not match:raise ValueError('Use numbers, ranges such as 1,3-6, or all.')
        low=int(match[1]);high=int(match[2] or match[1])
        if not 1<=low<=high<=count:raise ValueError(f'Choose candidate numbers in 1..{count}.')
        chosen.update(range(low-1,high))
    if not chosen:raise ValueError('Select at least one candidate.')
    return sorted(chosen)


def boundary_candidate_sources(project, source=None):
    from .adsorption import discover_registry_boundary_candidates
    from .surface import resolve_project_path
    if source is None:return discover_registry_boundary_candidates(project)
    path=resolve_project_path(project,source)
    if path.is_file():
        if path.name!='surface_slip_info.json':raise ValueError('Select surface_slip_info.json or a candidate directory.')
        path=path.parent
    records=discover_registry_boundary_candidates(project,path)
    if not records:raise ValueError(f'No audited registry-slip candidates under {path}')
    return records


def generate_boundary_adsorption_batch(project, sources, *, preview_only=False,
                                      prepared_batch=None, allow_large_output=False,
                                      output_root=None, **settings):
    from .adsorption import generate_boundary_aware_adsorption
    generate_boundary_aware_adsorption = settings.pop('_generator', generate_boundary_aware_adsorption)
    from .surface import resolve_project_path
    if prepared_batch is None:
        root=resolve_project_path(project,output_root) if output_root else project.path('generated','adsorption','boundary_aware')
        run=root/('batch_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
        entries=[]
        for source in dict.fromkeys(str(resolve_project_path(project,s)) for s in sources):
            try:
                preview=generate_boundary_aware_adsorption(project,source,preview_only=True,return_prepared_plan=True,**settings)
                prepared=preview.pop('_prepared_plan')
                digest=hashlib.sha256((source+str(prepared['loaded']['metadata'].get('source_sha256',''))).encode()).hexdigest()[:12]
                label=re.sub(r'[^\w.-]+','_',Path(source).stem)[:80]
                entry=dict(source=source,preview=preview,prepared_plan=prepared,output_root=str(run/(label+'_'+digest)))
                if not preview['combination_count']:
                    entry['error']='No valid combination: '+str((preview.get('strict_c3_audit') or {}).get('rejection_counts',{}))
                entries.append(entry)
            except (ValueError,RuntimeError,OSError) as exc:
                entries.append(dict(source=source,error=str(exc)))
        prepared_batch=dict(entries=entries,settings=settings,output_dir=str(run))
    entries=prepared_batch['entries'];settings=prepared_batch['settings']
    total=sum(e.get('preview',{}).get('combination_count',0) for e in entries if not e.get('error'))
    threshold=int(settings.get('large_output_threshold',100))
    payload=dict(task_type='adsorption.boundary_aware.batch',output_dir=prepared_batch['output_dir'],
        combination_count=total,large_output_confirmation_required=total>threshold,
        estimated_output_disk_MiB=sum(e.get('preview',{}).get('estimated_output_disk_MiB',0) for e in entries),
        sources=[{k:v for k,v in e.items() if k!='prepared_plan'} for e in entries],
        job_submitted=False,lsf_created=False)
    if preview_only:
        payload['_prepared_batch']=prepared_batch
        return payload
    if total>threshold and not allow_large_output:
        raise ValueError(f'{total} outputs exceed {threshold}; explicit allow_large_output=True is required.')
    run=Path(prepared_batch['output_dir']);run.mkdir(parents=True,exist_ok=False)
    rows=[]
    for entry in entries:
        row=dict(source=entry['source'],status='skipped',count=0,error=entry.get('error',''))
        if not row['error']:
            try:
                result=generate_boundary_aware_adsorption(project,entry['source'],
                    prepared_plan=entry['prepared_plan'],output_root=entry['output_root'],
                    allow_large_output=True,**settings)
                row.update(status='created',count=len(result['rows']),summary_csv=result['summary_csv'])
                for case in result['rows']:
                    if not (Path(case['workdir'])/'adsorption_top_view.png').exists():
                        write_adsorption_top_view(Path(case['workdir']),entry['prepared_plan']['loaded'])
            except (ValueError,RuntimeError,OSError) as exc:
                row.update(status='failed',error=str(exc))
        rows.append(row)
    payload['results']=rows
    write_workflow_json(run/'batch_summary.json',payload)
    with (run/'batch_summary.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=['source','status','count','error','summary_csv'])
        writer.writeheader();writer.writerows(rows)
    return payload


def write_adsorption_top_view(directory, loaded):
    """Output-only primary/periodic top views, using audited coordinates."""
    import json
    from itertools import product
    import shutil
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from ase.geometry import find_mic
    from pymatgen.io.vasp import Poscar
    structure=Poscar.from_file(directory/'POSCAR',check_for_potcar=False).structure
    info=json.loads((directory/'case_info.json').read_text(encoding='utf-8'))
    a,b=structure.lattice.matrix[:2]
    normal=np.cross(a,b);normal/=np.linalg.norm(normal);x=a/np.linalg.norm(a);basis=np.array([x,np.cross(normal,x)])
    ids=[i for i,l in enumerate(loaded['provenance']) if l!='deeper_layer']
    center=np.array(((info.get('strict_c3_audit') or {}).get('c3_context') or {}).get(
        'center_cart_A',np.mean(loaded['structure'].cart_coords[ids],axis=0)))
    points=find_mic(loaded['structure'].cart_coords-center,structure.lattice.matrix,pbc=(True,True,False))[0]@basis.T
    ads=find_mic(np.array([t['cart_coord'] for t in info['targets']])-center,
                 structure.lattice.matrix,pbc=(True,True,False))[0]@basis.T
    output={}
    family=info.get('adsorption_geometry_score',{}).get('candidate_family','regional')
    from .surface_slip_plots import triangle_outline
    shifted=[i for i in ids if loaded['provenance'][i] in ('shifted_interior','boundary_shifted_side')]
    outline=None
    if len(shifted)>=3:
        trial=triangle_outline(points[shifted])
        lengths=np.linalg.norm(trial-np.roll(trial,1,axis=0),axis=1)
        if np.ptp(lengths)<1e-5 and min(lengths)>1e-5:outline=trial
    for periodic,name in ((False,'top_view'),(True,'periodic_top_view')):
        fig,ax=plt.subplots(figsize=(10,10),layout='constrained')
        try:
            for ia,ib in product((-1,0,1),repeat=2):
                shift=(ia*a+ib*b)@basis.T
                primary=(ia,ib)==(0,0)
                ax.scatter(*(points[ids]+shift).T,c='#d8b850',s=20,alpha=.75,
                    label='Substrate top layer' if primary else None,zorder=1)
                if loaded.get('geometry') is not None:
                    for domain,color in zip(loaded['geometry'].domains,('#e3a22b','#378aaa')):
                        verts=(np.array(domain['vertices_cart_A'])-center)@basis.T
                        closed=np.vstack((verts,verts[0]))+shift
                        ax.plot(*closed.T,color=color,lw=1,zorder=2,
                                label=domain['domain']+' compressed core' if primary else None)
                if outline is not None:
                    closed=np.vstack((outline,outline[0]))+shift
                    ax.plot(*closed.T,color='#e3a22b',lw=1,zorder=2,label='Shifted triangle' if primary else None)
                for region,color in [('shifted_interior','#cb3c85'),('unshifted_interior','#007a9b'),('boundary','#d14900')]:
                    selected=[i for i,t in enumerate(info['targets']) if t['region']==region or
                              (region=='boundary' and t['region']=='cross_boundary')]
                    if selected:ax.scatter(*(ads[selected]+shift).T,c=color,s=65,edgecolors='black',linewidths=.4,
                        label=region+' adsorbates' if primary else None,zorder=3)
            extent=(1.05 if periodic else .65)*max(np.linalg.norm(a),np.linalg.norm(b))
            ax.set(aspect='equal',xlim=(-extent,extent),ylim=(-extent,extent),xlabel='x (angstrom)',ylabel='y (angstrom)',
                   title=f'Adsorption top view: {family}\nN(adsorbates)={len(ads)}; slab unchanged')
            ax.legend(fontsize=8,loc='upper right')
            path=directory/(name+'.png');fig.savefig(path,dpi=150);output[name+'_PNG']=str(path)
        finally:plt.close(fig)
    shutil.copyfile(directory/'top_view.png',directory/'adsorption_top_view.png')
    output['adsorption_top_view_PNG']=str(directory/'adsorption_top_view.png')
    return output
