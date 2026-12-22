from __future__ import annotations
import inspect
import json
import os
from pathlib import Path
import pickle
import sys
import threading
import time
import traceback
import hashlib

from . import tasks
from .catalog import function,validate,resolve_paths,jsonable


def fingerprint(values,root,source_allowed=None):
    from .catalog import PATH_KEYS
    paths=[Path(root)/'workflow.toml']
    def collect(v):
        if isinstance(v,(list,tuple)):
            for item in v:collect(item)
        elif isinstance(v,(str,Path)):
            p=Path(v)
            if p.is_file():paths.append(p)
            elif p.is_dir():paths.extend(p/name for name in ('POSCAR','CONTCAR','INCAR','surface_slip_info.json','surface_triangle_contraction_info.json') if (p/name).is_file())
    for k,v in values.items():
        if k in PATH_KEYS and k not in ('output_root','output_dir','archive_root','summary_root'):
            if k == 'source' and source_allowed:
                source = Path(v)
                if source.is_file() and source_allowed(source):
                    paths.append(source)
                elif source.is_dir():
                    paths.extend(p for p in (source/'POSCAR', source/'CONTCAR') if source_allowed(p) and p.is_file())
            else:
                collect(v)
    records={}
    for p in paths:
        if p.is_file():
            stat=p.stat();records[str(p.resolve())]={'size':stat.st_size,'mtime_ns':stat.st_mtime_ns,
                'sha256':hashlib.sha256(p.read_bytes()).hexdigest() if stat.st_size<=32*1024*1024 else None}
    return records


def run(path):
    request=json.loads((path/'request.json').read_text(encoding='utf-8'))
    state=json.loads((path/'status.json').read_text(encoding='utf-8'))
    state_lock=threading.Lock()
    def save(**changes):
        with state_lock:
            if state['status'] in ('succeeded','failed','cancelled','interrupted'):return False
            if changes.get('status') in ('succeeded','failed') and (path/'cancel').exists():
                changes={'status':'cancelled','finished':time.time()}
            state.update(changes);tasks.atomic(path/'status.json',state)
            return True
    def cancel_watch():
        while True:
            if (path/'cancel').exists():
                if save(status='cancelled',finished=time.time()):os._exit(130)
                return
            time.sleep(.25)
    if (path/'cancel').exists():
        save(status='cancelled',finished=time.time());return
    save(status='running',started=time.time())
    threading.Thread(target=cancel_watch,daemon=True).start()
    try:
        from surface_workflow.project import Project
        from surface_workflow.version import __version__
        project=Project(request['root']);project.ensure_layout();os.chdir(project.root)
        fn=function(request['operation']);signature=inspect.signature(fn)
        values=resolve_paths(validate(request['operation'],request['parameters']),project.root,request['allowed_roots'])
        if request['operation']=='surface_generate':
            from .files import check_public_parts
            check_public_parts(Path(values['poscar']).parts)
        source_allowed = None
        if '_source_allowed' in signature.parameters:
            from .files import check_public_parts, path_for
            source = Path(values['source'])
            check_public_parts(source.parts)
            scope = source if source.is_dir() else source.parent

            def source_allowed(candidate):
                try:
                    check_public_parts(candidate.relative_to(scope).parts)
                    path_for(scope, candidate)
                except (ValueError, OSError, RuntimeError):
                    return False
                return True

        sources=fingerprint(values,project.root,source_allowed)
        if source_allowed:
            values['_source_allowed'] = source_allowed
        save(input_fingerprints=sources,surfacekit_version=__version__)
        if 'project' in signature.parameters:values['project']=project
        if 'config' in signature.parameters:values['config']=project.config
        if request['operation']=='bulk_analyze':
            values['_visualization_dir']=path/'bulk-cells'
        if request['operation']=='surface_analyze':
            values['_visualization_dir']=path/'surface-cells'
        if request['operation']=='surface_convergence':
            values['_report_task']=path.name
        def progress(event=None,**kw):
            data={'time':time.time(),**(event if isinstance(event,dict) else {'message':str(event)}),**kw}
            with (path/'events.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(jsonable(data),ensure_ascii=False)+'\n')
        if 'progress_callback' in signature.parameters:values['progress_callback']=progress
        elif 'progress' in signature.parameters:values['progress']=progress
        elif request['operation']=='triangle_channels':values['progress_callback']=progress
        preview=bool(values.get('preview_only'))
        if preview and 'return_ensemble_object' in signature.parameters:values['return_ensemble_object']=True
        if preview and 'return_prepared_plan' in signature.parameters:values['return_prepared_plan']=True
        if preview and request['operation']=='ads_compressed':values['return_prepared_plan']=True
        prepared=request.get('preview_task')
        if prepared:
            previous=tasks.directory(project.root,prepared)
            pre_request=json.loads((previous/'request.json').read_text(encoding='utf-8'))
            old_state=json.loads((previous/'status.json').read_text(encoding='utf-8'))
            if old_state.get('input_fingerprints')!=sources or old_state.get('surfacekit_version')!=__version__:
                raise ValueError('Source files/configuration/version changed since preview; run a new preview')
            if pre_request['operation']!=request['operation']:raise ValueError('Preview operation differs')
            old=dict(pre_request['parameters']);new=dict(request['parameters'])
            for k in ('preview_only','write_provisional','prepare_potcar'):old.pop(k,None);new.pop(k,None)
            if old!=new:raise ValueError('Parameters changed since preview; generate a new preview')
            with (previous/'prepared.pkl').open('rb') as f:kind,cache=pickle.load(f)
            values[kind]=cache
        result=fn(**values)
        if isinstance(result,dict):
            for key,kind in (('_ensemble_object','prepared_ensemble'),('_prepared_plan','prepared_plan'),('_prepared_batch','prepared_batch')):
                if result.get(key) is not None:
                    with (path/'prepared.pkl').open('wb') as f:pickle.dump((kind,result[key]),f)
        tasks.atomic(path/'result.json',jsonable(result))
        save(status='succeeded',finished=time.time(),surfacekit_version=__version__,preview_reused=bool(prepared))
    except BaseException as exc:
        traceback.print_exc();save(status='failed',finished=time.time(),error=f'{type(exc).__name__}: {exc}')


if __name__=='__main__':run(Path(sys.argv[1]).resolve())
