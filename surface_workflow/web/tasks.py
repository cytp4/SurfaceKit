"""Durable detached subprocess tasks, shared locally and by the SSH bridge."""
from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid
import threading

_CHILDREN={}


def atomic(path,value):
    temporary=path.with_suffix('.'+uuid.uuid4().hex+'.tmp')
    temporary.write_text(json.dumps(value,ensure_ascii=False),encoding='utf-8');os.replace(temporary,path)


def task_root(root):
    path=Path(root).resolve()/'.surfacekit-web'/'tasks';path.mkdir(parents=True,exist_ok=True)
    return path


def validate_task_id(id):
    if not id or any(c not in 'abcdef0123456789' for c in id) or len(id)!=32:raise ValueError('Invalid task id')


def directory(root,id):
    validate_task_id(id)
    p=task_root(root)/id
    if not p.is_dir():raise ValueError('Task not found')
    return p


def bulk_cell_snapshot(root, id, record, basis):
    name = bulk_cell_filename(record,basis)
    folder = directory(root,id)
    if folder.resolve() != folder:
        raise ValueError('分析记录不属于当前项目')
    state = json.loads((folder/'status.json').read_text(encoding='utf-8'))
    if state.get('operation')!='bulk_analyze' or state.get('status')!='succeeded':
        raise ValueError('请选择已完成的晶格分析')
    snapshot = folder/name
    if snapshot.resolve() != snapshot or not snapshot.is_file():
        return {'available': False}
    return {'available': True, 'structure': json.loads(snapshot.read_text(encoding='utf-8'))}


def bulk_cell_filename(record, basis):
    if type(record) is not int or record < 0 or basis not in ('input','primitive','conventional'):
        raise ValueError('请选择有效的分析记录和晶胞')
    return f'bulk-cells/{record}-{basis}.json'


def launch(root,operation,parameters,*,key=None,approved=False,preview_task=None,allowed_roots=None):
    from .catalog import INDEX,validate,resolve_paths
    if INDEX.get(operation,('',)*6)[-1] in ('submit','terminate') and not approved:raise ValueError('Explicit approval required for submit/terminate')
    if any(parameters.get(k) for k in ('submit',)) and not approved:raise ValueError('Explicit approval required for submission')
    values=validate(operation,parameters)
    resolve_paths(values,root,allowed_roots or [root])
    identity=dict(root=str(Path(root).resolve()),operation=operation,parameters=parameters,
                  approved=approved,preview_task=preview_task)
    signature=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
    id=hashlib.sha256((str(key)+str(Path(root).resolve())).encode()).hexdigest()[:32] if key else uuid.uuid4().hex
    path=task_root(root)/id
    running=[state for p in task_root(root).glob('*/status.json')
             if (state:=json.loads(p.read_text(encoding='utf-8'))).get('status') in ('queued','running')]
    if not path.exists():
        if operation=='surface_generate' and any(state.get('operation')=='surface_generate' for state in running):
            raise ValueError('此项目正在生成另一批 slab，请等待已有任务结束。')
        if len(running)>=4:raise ValueError('This project already has four active workbench tasks; wait or cancel one before starting another')
    try:path.mkdir()
    except FileExistsError:
        previous=json.loads((path/'request.json').read_text(encoding='utf-8'))
        if previous['signature']!=signature:raise ValueError('Idempotency key was already used with different parameters')
        return status(root,id)
    request=dict(identity,signature=signature,allowed_roots=allowed_roots or [str(Path(root).resolve())])
    atomic(path/'request.json',request)
    atomic(path/'status.json',dict(id=id,operation=operation,status='queued',created=time.time(),parameters=parameters))
    options={'creationflags':subprocess.CREATE_NEW_PROCESS_GROUP|subprocess.CREATE_NO_WINDOW} if os.name=='nt' else {'start_new_session':True}
    env=dict(os.environ,PYTHONPATH=str(Path(__file__).resolve().parents[2])+os.pathsep+os.environ.get('PYTHONPATH',''),MPLBACKEND='Agg')
    with (path/'log.txt').open('wb') as log:
        proc=subprocess.Popen([sys.executable,'-B','-m','surface_workflow.web.worker',str(path)],
            stdin=subprocess.DEVNULL,stdout=log,stderr=log,env=env,**options)
    _CHILDREN[id]=proc
    def reap():
        proc.wait()
        _CHILDREN.pop(id,None)
    threading.Thread(target=reap,daemon=True).start()
    (path/'pid').write_text(str(proc.pid),encoding='ascii')
    return status(root,id)


def status(root,id):
    path=directory(root,id);data=json.loads((path/'status.json').read_text(encoding='utf-8'))
    if data['status'] in ('queued','running') and (path/'pid').exists():
        try:
            pid=int((path/'pid').read_text())
            if os.name=='nt':
                import ctypes
                kernel=ctypes.windll.kernel32
                kernel.OpenProcess.argtypes=[ctypes.c_ulong,ctypes.c_bool,ctypes.c_ulong]
                kernel.OpenProcess.restype=ctypes.c_void_p
                kernel.GetExitCodeProcess.argtypes=[ctypes.c_void_p,ctypes.POINTER(ctypes.c_ulong)]
                kernel.CloseHandle.argtypes=[ctypes.c_void_p]
                handle=kernel.OpenProcess(0x1000,False,pid)
                if not handle:raise ProcessLookupError()
                code=ctypes.c_ulong()
                try:
                    if not kernel.GetExitCodeProcess(handle,ctypes.byref(code)) or code.value!=259:raise ProcessLookupError()
                finally:kernel.CloseHandle(handle)
            else:os.kill(pid,0)
        except (ProcessLookupError,OSError):
            # The worker can finish between the initial read and the PID probe.
            # Never overwrite its freshly persisted terminal state.
            data=json.loads((path/'status.json').read_text(encoding='utf-8'))
            if data['status'] in ('queued','running'):
                data.update(status='interrupted',error='Worker stopped. Submission state may require scheduler reconciliation; automatic resubmission is disabled.')
                atomic(path/'status.json',data)
    if (path/'result.json').exists():data['result']=json.loads((path/'result.json').read_text(encoding='utf-8'))
    if (path/'log.txt').exists():
        with (path/'log.txt').open('rb') as f:f.seek(max(0,(path/'log.txt').stat().st_size-24000));data['log']=f.read().decode('utf-8',errors='replace')
    if (path/'events.jsonl').exists():
        lines=(path/'events.jsonl').read_text(encoding='utf-8').splitlines()
        data['events']=[json.loads(line) for line in lines[-120:] if line.endswith('}')]
    data['preview_reusable']=(path/'prepared.pkl').exists()
    return data


def cancel(root,id):
    path=directory(root,id);data=status(root,id)
    if data['status'] not in ('queued','running'):return data
    (path/'cancel').touch()
    return dict(data,cancel_requested=True,note='Cancels this SurfaceKit worker only; running VASP jobs require the LSF terminate tool.')


def list_tasks(root):
    return [status(root,p.name) for p in sorted(task_root(root).iterdir(),key=lambda p:p.stat().st_mtime,reverse=True)[:100]
            if p.is_dir() and (p/'status.json').exists()]
