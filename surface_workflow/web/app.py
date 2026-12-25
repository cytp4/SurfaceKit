from __future__ import annotations
import asyncio
import base64
from contextlib import asynccontextmanager
from functools import lru_cache
import hmac
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import secrets
from typing import Literal
from urllib.parse import urlparse

from fastapi import FastAPI,HTTPException,Request
from fastapi.responses import FileResponse,JSONResponse,Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel,ConfigDict,Field
from surface_workflow.workflows.bulk_followup import FollowupSelection

from . import agent,files
from .catalog import GROUPS,ROWS,INDEX,PAUSED_MESSAGE,PAUSED_WEB_OPERATIONS,spec
from .remote import Executor,scan_host,private_key_path,ssh_error,BridgeUnavailableError,MissingRuntimeError
from .runtime_install import compatible, install_runtime
from .storage import Store,Secrets
from .local_dialog import pick_private_key_path
from .mp_sources import source_roots as mp_source_roots
from .conversations import Conversations,message as conversation_message
from .bulk_visualization import BulkViewRequest, visualize_bulk_cell
from .research_runs import RunRequest
from .job_center import JobRequest, calculation_result
from .materials import MaterialRequest
from .crystal_builder import CrystalInput, build_crystal, lattice_references
from .analysis_center import AnalysisRequest, analyze
from .research import DraftTransfer, ResearchRequest, read_draft
from .node_availability import NodeDemand
from .bulk_sources import remote_location, preview_location, with_absolute_entries


class Payload(BaseModel):
    model_config=ConfigDict(extra='forbid')


class Server(Payload):
    name:str;host:str=Field(pattern=r'^[A-Za-z0-9_.:\[\]%-]+$');username:str;port:int=Field(default=22,ge=1,le=65535)
    python:str='python3';key_path:str='';host_key:str='';jump_id:str|None=None
    auth_mode:Literal['auto','password','key']='auto'
    password:str|None=None;passphrase:str|None=None;persist:bool=False
    default_project_root:str|None=None


class HostScan(Payload):
    host:str=Field(pattern=r'^[A-Za-z0-9_.:\[\]%-]+$')
    port:int=Field(default=22,ge=1,le=65535)
    jump_id:str|None=None


class RuntimeSelection(Payload):
    python: str = Field(min_length=1, max_length=1024)
    expected_python: str = Field(min_length=1, max_length=1024)


class RuntimeInstallation(RuntimeSelection):
    confirm: Literal[True]


class JobQuery(Payload):
    operation:Literal['queues','running_jobs','job_hosts','job_load','job_details','job_environment','job_modules']
    parameters:dict=Field(default_factory=dict)


class NodeAvailabilityRequest(Payload):
    demand: NodeDemand = Field(default_factory=NodeDemand)
    project_id: str | None = None


class ProjectInput(Payload):
    name:str;root:str;server_id:str|None=None;reference_roots:list[str]=Field(default_factory=list)

class MaterialFile(Payload):
    path: str
    source: str = 'project'

class MaterialInput(Payload):
    mp: dict | None = None
    file: MaterialFile | None = None
    name: str = Field(default='', max_length=80)
    sha256: str | None = Field(default=None, pattern=r'^[a-f0-9]{64}$')


class ConfigEditorSave(Payload):
    revision: str | None = Field(pattern=r'^[0-9a-f]{64}$')
    updates: dict[str, dict[str, object]] = Field(min_length=1, max_length=64)

class EditorBulkCell(Payload):
    task: str = Field(pattern=r'^[a-f0-9]{32}$')
    record: int = Field(ge=0)
    basis: Literal['input', 'primitive', 'conventional']


class EditorSurfaceView(Payload):
    task: str = Field(pattern=r'^[a-f0-9]{32}$')
    record: int = Field(ge=0)
    basis: Literal['input', 'primitive', 'conventional', 'plane', 'generated']
    plane: int | None = Field(default=None, ge=0)


class TaskInput(Payload):
    project_id:str;operation:str;parameters:dict=Field(default_factory=dict)
    idempotency_key:str=Field(min_length=8,max_length=160)
    approved:bool=False;preview_task:str|None=None;parent_task:str|None=None
    followup_preparation: str | None = Field(default=None, pattern=r'^[a-f0-9]{32}$')
    surface_generation: str | None = Field(default=None, pattern=r'^[a-f0-9]{32}$')
    adsorption_generation: str | None = Field(default=None, pattern=r'^[a-f0-9]{32}$')


class BulkFollowupPreview(Payload):
    root: str
    selection: FollowupSelection = Field(default_factory=FollowupSelection)


def create_app(state_dir=None,token=None,public_host=None,*,desktop_local=False,session_cookie='surfacekit_session'):
    from .sftp_browser import DirectorySessions
    store=Store(state_dir or Path.cwd()/'.surfacekit-web');vault=Secrets(store.root)
    executor=Executor(store,vault);access_token=token or secrets.token_urlsafe(32)
    directory_sessions=DirectorySessions(executor)
    surface_actions=asyncio.Lock()

    @asynccontextmanager
    async def lifespan(_app):
        try:
            yield
        finally:
            await directory_sessions.close()

    app=FastAPI(title='SurfaceKit Web',docs_url=None,redoc_url=None,lifespan=lifespan)
    app.state.token=access_token;app.state.store=store;app.state.executor=executor
    from .structure_editor import StructureEditors, EditorConflict
    editors = StructureEditors(store, executor, directory_sessions)
    app.state.structure_editors = editors
    conversations=Conversations(store);active_conversations=set()
    for record in store.list('conversation'):
        if record.get('status')=='generating':
            conversations.save({**record,'status':'interrupted'})
    hosts={'localhost','127.0.0.1','::1'}|({public_host} if public_host else set())

    @app.middleware('http')
    async def authenticate(request,call_next):
        host=request.url.hostname
        if host not in hosts:return JSONResponse({'detail':'Untrusted Host'},status_code=403)
        if request.method not in ('GET','HEAD','OPTIONS'):
            origin=request.headers.get('origin')
            if origin and urlparse(origin).netloc!=request.headers.get('host'):return JSONResponse({'detail':'Cross-origin request denied'},status_code=403)
        if request.url.path.startswith('/api/') and request.url.path not in ('/api/session','/api/health'):
            supplied=request.headers.get('authorization','').removeprefix('Bearer ') or request.cookies.get(session_cookie,'')
            if not supplied or not hmac.compare_digest(supplied,access_token):return JSONResponse({'detail':'Session required'},status_code=401)
        response=await call_next(request)
        response.headers['X-Content-Type-Options']='nosniff'
        response.headers['Referrer-Policy']='no-referrer'
        response.headers['X-Frame-Options']='DENY'
        response.headers['Content-Security-Policy']="default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; connect-src 'self'; worker-src 'self' blob:; frame-ancestors 'none'"
        if request.url.path.startswith('/structure-editor/'):
            response.headers['X-Frame-Options']='SAMEORIGIN'
            response.headers['Content-Security-Policy']=response.headers['Content-Security-Policy'].replace("frame-ancestors 'none'", "frame-ancestors 'self'")
        if request.url.path.endswith(('/mp-key', '/mp-key/clear')):
            response.headers['Cache-Control']='no-store'
        elif request.url.path.startswith('/structure-editor/vendor/'):
            # Static viewer libraries can be reused across files (ETag validates upgrades).
            response.headers['Cache-Control']='private, no-cache'
        elif request.url.path=='/' or request.url.path.endswith('.html') or request.url.path.startswith('/structure-editor/'):
            response.headers['Cache-Control']='no-store'
        return response

    @app.exception_handler(MissingRuntimeError)
    async def missing_runtime(request,exc):
        return JSONResponse({'detail':str(exc), 'code':'missing_runtime'},status_code=400)

    @app.exception_handler(ValueError)
    async def value_error(request,exc):return JSONResponse({'detail':str(exc)},status_code=400)

    @app.exception_handler(FileNotFoundError)
    async def file_missing(request,exc):return JSONResponse({'detail':str(exc)},status_code=404)

    import asyncssh
    @app.exception_handler(asyncssh.Error)
    async def ssh_failure(request,exc):return JSONResponse({'detail':ssh_error(exc)},status_code=400)

    @app.get('/api/health')
    def health():
        from surface_workflow.version import __version__
        return {'status':'ok','version':__version__,'mode':'local_gateway','protocol':1,'studio_version':'0.2.21',
                'native_key_picker':bool(desktop_local and os.name=='nt')}

    @app.post('/api/session')
    async def session(request:Request):
        body=await request.json()
        if not hmac.compare_digest(str(body.get('token','')),access_token):raise HTTPException(401,'Invalid access token')
        response=JSONResponse({'authenticated':True})
        response.set_cookie(session_cookie,access_token,httponly=True,samesite='strict',secure=request.url.scheme=='https')
        return response

    @app.get('/api/catalog')
    def catalog():return {'groups':GROUPS,'operations':[spec(r[0]) for r in ROWS if r[0] != 'surface_summary']}

    @app.get('/api/projects')
    def projects():return store.list('project')

    @app.post('/api/projects')
    def add_project(body:ProjectInput):
        data=body.model_dump()
        if body.server_id:
            store.get('server',body.server_id)
            if not body.root.startswith('/'):raise ValueError('Remote project root must be an absolute POSIX path')
        else:
            data['root']=str(Path(body.root).expanduser().resolve())
            Path(data['root']).mkdir(parents=True,exist_ok=True)
            data['reference_roots']=[str(Path(p).expanduser().resolve()) for p in body.reference_roots]
        return store.put('project',data)

    @app.get('/api/servers')
    def servers():return store.list('server')

    @app.post('/api/servers/scan-key')
    async def host_key(body:HostScan):
        try:return await executor.scan_host(body.host,body.port,body.jump_id)
        except (asyncssh.Error,OSError) as exc:
            raise ValueError(ssh_error(exc,host=body.host,port=body.port)) from exc

    @app.post('/api/servers/pick-private-key')
    async def pick_key(request:Request):
        if not desktop_local or os.name!='nt' or not request.client or request.client.host not in ('127.0.0.1','::1'):
            raise HTTPException(403,'Native file selection requires the local desktop session')
        return {'path':await asyncio.to_thread(pick_private_key_path)}

    def credentials(profile,body):
        mode=body.get('auth_mode',profile.get('auth_mode','auto'))
        if mode not in ('auto','password','key'):raise ValueError('请选择有效的SSH登录方式')
        profile=dict(profile,auth_mode=mode)
        if mode=='key':profile['key_path']=private_key_path(body.get('key_path') or profile.get('key_path',''))
        elif 'auth_mode' in body:profile['key_path']=''
        persist=bool(body.get('persist',profile.get('remember_credentials',False)))
        for field,prefix in (('password','ssh:'),('passphrase','ssh-passphrase:')):
            value=body.get(field) or vault.get(prefix+profile['id'])
            if value is not None:
                vault.set(prefix+profile['id'],str(value),persist,
                          clear_persisted=not persist and bool(profile.get('remember_credentials')))
        profile['remember_credentials']=persist
        return profile

    @app.post('/api/servers')
    def server(body:Server):
        if not body.host_key.strip():raise ValueError('Scan, verify and pin a host key before saving')
        if body.jump_id:store.get('server',body.jump_id)
        data=body.model_dump(exclude={'password','passphrase','persist'})
        profile, created = store.register_server(data, lambda new: credentials(new, body.model_dump()))
        if not created:
            return {**profile, 'already_saved': True}
        return profile

    @app.post('/api/servers/{id}/credential')
    async def ssh_credential(id:str,request:Request):
        profile=store.get('server',id);body=await request.json()
        updated=store.put('server',credentials(profile,body))
        executor.credentials_saved(updated)
        directory_sessions.invalidate(id)
        return {'saved':True,'persistent':updated['remember_credentials'],'server':updated}

    def save_verified_python(profile, python):
        current = store.get('server', profile['id'])
        if current != profile:
            raise HTTPException(409, '服务器配置已在其他窗口修改，请重新打开设置。')
        updated = store.put('server', {**current, 'python': python})
        directory_sessions.invalidate(profile['id'])
        return updated

    async def resolve_runtime(profile, location):
        context = {'root': location, 'server_id': profile['id']}
        python = profile.get('python', 'python3')
        try:
            return await executor.call(context, 'capabilities'), python
        except MissingRuntimeError as error:
            # A new Windows profile defaults to python3. An older managed
            # installation may also have disappeared. Never replace a custom
            # interpreter or retry a failed operation that could write data.
            if python not in ('python3', 'python') and '/.local/share/surfacekit-web/runtime/' not in python:
                raise
            for candidate in await executor.installed_runtimes(profile):
                command = candidate['python']
                if command == python:
                    continue
                try:
                    runtime = await executor.call_remote({**profile, 'python':command},
                                                         {'root':location, 'action':'capabilities'})
                except BridgeUnavailableError:
                    continue
                if compatible(runtime):
                    return runtime, command
            raise MissingRuntimeError(
                f'SSH 已登录，当前路径 {python} 无法启动 SurfaceKit。此账号下未找到兼容的远程环境。'
                '请点「运行环境」→「安装或修复」，使用服务器上已有的科学计算 Python。'
            ) from error

    @app.post('/api/servers/{id}/test')
    async def server_test(id:str,body:dict):
        profile=store.get('server',id)
        try:
            if body.get('ssh_only'):
                connection=await executor.connect(profile)
                await executor.close(connection)
                return {'authenticated':True}
            runtime, command = await resolve_runtime(profile, body.get('root','~'))
            return dict(runtime, python_command=command, discovered=command != profile.get('python','python3'))
        except (asyncssh.Error,OSError) as exc:
            raise ValueError(ssh_error(exc,host=profile['host'],port=profile.get('port',22))) from exc

    @app.get('/api/servers/{id}/runtimes')
    async def installed_server_runtimes(id: str):
        profile = store.get('server', id)
        try:
            return await executor.installed_runtimes(profile)
        except (asyncssh.Error, OSError) as exc:
            raise ValueError(ssh_error(exc, host=profile['host'], port=profile.get('port', 22))) from exc

    def runtime_settings(id, body):
        profile = store.get('server', id)
        python = body.python.strip()
        if not python or python.startswith('-') or any(ord(c) < 32 for c in python):
            raise ValueError('请填写一个服务器上的 Python 可执行文件或 SurfaceKit 启动脚本路径。')
        if profile.get('python', 'python3') != body.expected_python:
            raise HTTPException(409, '运行环境已在其他窗口修改，请重新打开设置。')
        return profile, python

    @app.post('/api/servers/{id}/runtime/install')
    async def install_server_runtime(id: str, body: RuntimeInstallation):
        profile, python = runtime_settings(id, body)
        try:
            command, runtime = await install_runtime(executor, profile, python)
        except (asyncssh.Error, OSError) as exc:
            raise ValueError(ssh_error(exc, host=profile['host'], port=profile.get('port', 22))) from exc
        return {'server': save_verified_python(profile, command), 'runtime': runtime}

    @app.post('/api/servers/{id}/runtime')
    async def select_server_runtime(id: str, body: RuntimeSelection):
        profile, python = runtime_settings(id, body)
        try:
            runtime = await executor.call_remote({**profile, 'python': python}, {'root': '~', 'action': 'capabilities'})
        except (asyncssh.Error, OSError) as exc:
            raise ValueError(ssh_error(exc, host=profile['host'], port=profile.get('port', 22))) from exc
        if not isinstance(runtime, dict) or runtime.get('protocol') != 1 or not runtime.get('version'):
            raise ValueError('该启动程序与当前 SurfaceKit 工作台的远程协议不兼容。')
        updated = save_verified_python(profile, python)
        return {'server': updated, 'runtime': runtime}

    @app.post('/api/servers/{id}/start')
    async def start_remote(id:str,body:dict):
        profile=store.get('server',id)
        chosen=store.get('project',body['project_id']) if body.get('project_id') else None
        if chosen and chosen.get('server_id')!=id:raise ValueError('所选项目不属于此服务器')
        location=chosen['root'] if chosen else profile.get('default_project_root') or '~'
        context={'root':location,'server_id':id}
        try:
            runtime, command = await resolve_runtime(profile, location)
            discovered = command != profile.get('python','python3')
            location=runtime['root'] if location=='~' else location
            context['root']=location
            if discovered:
                await executor.call_remote({**profile, 'python':command},
                    {'root':location, 'action':'list', 'arguments':{'path':'.'}})
                profile = save_verified_python(profile, command)
            else:
                await executor.call(context,'list',path='.')
        except (asyncssh.Error, OSError) as exc:
            raise ValueError(ssh_error(exc,host=profile['host'],port=profile.get('port',22))) from exc
        selected=chosen or next((p for p in store.list('project') if p.get('server_id')==id and p['root']==location),None)
        if not selected:selected=store.put('project',{'name':profile['name']+' · 工作目录','root':location,'server_id':id,'reference_roots':[]})
        runtime.update(server_name=profile['name'],host=profile['host'],port=profile.get('port',22),
                       python_command=command,project_root=location,discovered=discovered)
        return {'project':selected,'runtime':runtime}

    @app.post('/api/servers/{id}/directories')
    async def remote_directories(id:str,body:dict):
        store.get('server',id)
        context={'root':body.get('path') or '~','server_id':id}
        if body.get('new_directory') is not None:
            return await executor.call(context,'create_directory',name=body['new_directory'])
        return await executor.call(context,'directories',offset=max(0,int(body.get('offset',0))))

    @app.post('/api/servers/{id}/jobs/query')
    async def read_jobs(id:str,body:JobQuery):
        store.get('server',id)
        return await executor.call({'root':'~','server_id':id},'job_read',
                                   operation=body.operation,parameters=body.parameters)

    @app.post('/api/servers/{id}/jobs/node-availability')
    async def node_availability(id: str, body: NodeAvailabilityRequest):
        profile = store.get('server', id)
        selected = project(body.project_id) if body.project_id else None
        if selected and selected.get('server_id') != id:
            raise ValueError('作业资源配置须来自所选服务器上的项目。')
        root = selected['root'] if selected else profile.get('default_project_root') or '~'
        try:
            return await executor.call({'root': root, 'server_id': id},
                                       'node_availability', **body.demand.model_dump())
        except ValueError as exc:
            if str(exc) == 'Unknown bridge action':
                raise HTTPException(409, '服务器上的 SurfaceKit 运行环境需要更新后才能查询节点空闲。') from exc
            raise

    def project(id):return store.get('project',id)

    def studio_project(id):
        if id == 'offline':
            folder = (store.root.parent / '.surfacekit-drafts' if store.root.name == '.surfacekit-web'
                      else store.root / 'drafts')
            folder.mkdir(mode=0o700, exist_ok=True)
            return dict(id=id, name='离线草稿', root=str(folder), reference_roots=[], server_id=None)
        return project(id)

    @app.get('/api/studio/lattice-references')
    def studio_lattice_references():
        return lattice_references()

    @app.post('/api/studio/build-crystal/preview')
    async def studio_build_crystal(body: CrystalInput):
        return await asyncio.to_thread(build_crystal, body)

    @app.post('/api/studio/{id}/materials')
    async def studio_materials(id: str, body: MaterialRequest):
        src = body.source
        if id == 'offline' and src and src.library != 'project':
            raise HTTPException(400, '请先选择服务器工作目录。')
        if body.action == 'editor_copy':
            if not src or not body.base_digest:
                raise ValueError('请先选择并预览结构。')
            if src.kind == 'upload' and not src.plan:
                from .materials import _convert
                raw = await asyncio.to_thread(_convert, base64.b64decode(src.data, validate=True), src.path)
            else:
                try:
                    copy = await studio_call(id, 'materials', body)
                except ValueError as exc:
                    if 'editor_copy' in str(exc):
                        raise ValueError('请在服务器运行环境中安装或修复新版模块，或从本机导入结构。') from exc
                    raise
                raw = base64.b64decode(copy['data'], validate=True)
            return await editors.open_desk(studio_project(id), raw, body.base_digest)
        return await studio_call(id, 'materials', body)

    @app.post('/api/studio/{id}/analysis')
    async def studio_analysis(id: str, body: AnalysisRequest):
        if id == 'offline':
            return await asyncio.to_thread(analyze, None, body)
        action = 'phase_analysis' if body.action in ('phase', 'phase_catalog') else 'analysis_center'
        if body.context or body.task_filter:
            action = 'flow_catalog'
        return await studio_call(id, action, body)

    def with_job_result(row):
        if 'result_state' in row:
            return row
        state, reason = calculation_result(row, legacy=True)
        annotated = dict(row, result_state=state, result_reason=reason)
        if state == 'unverified':
            annotated['issues'] = [
                dict(issue, advice='旧版摘要只记录了 ZBRENT 关键词，需检查原始日志中是否存在明确报错。')
                if issue['code'] == 'ZBRENT' else issue
                for issue in row.get('issues', [])
            ]
        return annotated

    @app.post('/api/studio/{id}/jobs')
    async def studio_jobs(id: str, body: JobRequest):
        if id=='offline':
            raise HTTPException(400,'离线示例没有服务器作业。')
        if body.action not in ('overview','detail') and not body.approved:
            raise HTTPException(409,'请先确认作业操作。')
        result = await studio_call(id, 'job_center', body)
        # Existing remote installations return progress fields but no result.
        if body.action == 'overview':
            return {**result, 'rows': [with_job_result(row) for row in result['rows']]}
        if body.action == 'detail':
            return {**result, 'row': with_job_result(result['row'])}
        return result

    @app.post('/api/studio/{id}/runs')
    async def studio_runs(id: str, body: RunRequest):
        if id=='offline' and body.action not in ('options','preview','cell_info','cell_save','model_preview','model_save','pattern_info','pattern_pool','pattern_save'):
            raise HTTPException(400,'离线模式可建模和预览输入，生成与提交作业需要服务器课题。')
        if body.action=='submit' and not body.approved:
            raise HTTPException(409,'请确认正式提交本次 LSF 作业。')
        if body.action in ('prepare','submit','apply','cell_save','model_save','pattern_save','case_branch') and any(
                s.project_id==id and s.source.startswith(f'SurfaceKit/{body.target}/') and
                (s.gateway_lock.locked() or s.revision!=s.saved_revision and s.undo_stack)
                for s in editors.sessions.values()):
            raise HTTPException(409,'请先保存编辑器中的结构并核对输入版本。')
        try:
            return await studio_call(id,'research_run',body)
        except (RuntimeError,KeyError) as exc:
            raise HTTPException(400,'计算配置或运行环境异常。'+str(exc)[:400]) from exc

    @app.post('/api/studio/{id}')
    async def studio(id: str, body: ResearchRequest):
        if id=='offline' and body.library!='project':
            raise HTTPException(400,'离线工作区仅可从本机草稿目录导入。')
        if body.action in ('parameters', 'restore') and any(
                s.project_id==id and s.source.startswith(f'SurfaceKit/{body.target}/') and
                (s.gateway_lock.locked() or s.revision!=s.saved_revision and s.undo_stack)
                for s in editors.sessions.values()):
            raise HTTPException(409,'该任务有未保存的结构或正在进行的操作，请先核对编辑器。')
        return await studio_call(id, 'research', body)

    @app.post('/api/studio/{id}/from-draft')
    async def import_draft(id: str, body: DraftTransfer):
        if id == 'offline' or not project(id).get('server_id'):
            raise ValueError('请选择服务器工作目录。')
        data = await asyncio.to_thread(read_draft, studio_project('offline')['root'], body)
        return await studio_call(id, 'flow_transfer' if body.project_name else 'research_import', body, **data)

    async def studio_call(id, action, body, **kwargs):
        selected = studio_project(id)
        if id != 'offline' and not selected.get('server_id'):
            raise ValueError('请使用已登记的服务器目录或离线草稿区。')
        try:
            request=body.model_dump(exclude_none=True)
            if request.get('library')=='project':request.pop('library')
            if request.get('action')=='list':
                request={'action':'list'}
            result = await executor.call(selected, action, request=request, **kwargs)
            if getattr(body, 'action', None)=='list' and result.get('study_schema')!=2:
                raise HTTPException(409,'请在服务器设置的运行环境中安装或修复新版研究模块。')
            return result
        except ValueError as exc:
            if str(exc) == 'Unknown bridge action':
                raise HTTPException(409, '服务器工作模块需要更新。请在服务器设置中选择运行环境，再安装或修复。') from exc
            if '已在其他窗口更新' in str(exc):
                raise HTTPException(409, str(exc)) from exc
            raise
        except OSError as exc:
            raise HTTPException(502, ssh_error(exc) if selected.get('server_id') else str(exc)) from exc

    def scan_references(selected):
        references = list(selected.get('reference_roots', []))
        server_id = selected.get('server_id')
        if server_id:
            known = {selected['root'], *references}
            for other in store.list('project'):
                if other.get('server_id') == server_id and other['root'] not in known:
                    known.add(other['root'])
                    references.append(other['root'])
        return references

    async def bulk_scan_roots(selected):
        from .bulk_sources import roots_for
        scans = [item['path'] for item in await roots_for(selected, executor) if item['id'] == 'scans']
        return list(dict.fromkeys([selected['root'], *scan_references(selected), *scans]))

    def download_owner(selected, mp):
        owner_id = mp.get('project_id') if isinstance(mp, dict) else None
        owner = project(owner_id) if owner_id else selected
        if owner['id'] != selected['id'] and (
            not selected.get('server_id') or owner.get('server_id') != selected['server_id']
        ):
            raise ValueError('请选择同一服务器账号下的 MP 下载记录。')
        return owner

    @app.get('/api/projects/{id}/mp-recent')
    async def mp_recent(id: str):
        selected = project(id)
        owners = [selected] if not selected.get('server_id') else [
            p for p in store.list('project') if p.get('server_id') == selected['server_id']
        ]
        return await executor.call(selected, 'recent_mp', projects=[
            {key: owner[key] for key in ('id', 'name', 'root')} for owner in owners
        ])

    @app.post('/api/projects/{id}/material-workspace')
    async def material_workspace(id: str, body: MaterialInput):
        from .mp_download_files import read_source
        from .workspaces import material_formula

        selected = project(id)
        if (body.mp is None) == (body.file is None):
            raise ValueError('请选择一个源 POSCAR。')
        if body.mp is not None:
            owner = download_owner(selected, body.mp)
            source, _ = editors.downloads.source(owner, body.mp)
            data = await read_source(owner, executor, source)
            filename = source[2]
            provenance = {'project_id': owner['id'], 'task': body.mp['task'],
                          'path': '/'.join(map(str, source[:3]))}
        else:
            origin = await preview_location(selected, executor, body.file.source)
            filename = PurePosixPath(body.file.path.replace('\\', '/')).name
            if not (filename.upper().startswith(('POSCAR', 'CONTCAR')) or filename.lower().endswith('.vasp')):
                raise ValueError('请选择 POSCAR、CONTCAR 或 .vasp 结构文件。')
            original = await executor.call(origin, 'editor_read', path=body.file.path)
            data = base64.b64decode(original['data_base64'], validate=True)
            provenance = {'project_id': selected['id'], 'root': origin['root'], 'path': body.file.path}
        digest = hashlib.sha256(data).hexdigest()
        parent = project(selected['material_parent_id']) if selected.get('material_parent_id') else selected
        if body.sha256 is None:
            return {'formula': await asyncio.to_thread(material_formula, data),
                    'sha256': digest, 'parent': parent['root'], 'filename': filename}
        if not hmac.compare_digest(body.sha256, digest):
            raise HTTPException(409, '源 POSCAR 已更新，请重新选择并核对材料名称。')
        result = await executor.call(parent, 'create_material', name=body.name, sha256=digest,
                                     data_base64=base64.b64encode(data).decode('ascii'),
                                     source=provenance)
        return store.put('project', {**result, 'server_id': parent.get('server_id'),
                                    'reference_roots': parent.get('reference_roots', []),
                                    'material_parent_id': parent['id']})

    @app.get('/api/projects/{id}/bulk-recent')
    async def bulk_recent(id: str):
        return await executor.call(project(id), 'recent_bulk')

    @app.get('/api/projects/{id}/bulk-saved-analysis')
    async def bulk_saved_analysis(id: str, path: str):
        return await executor.call(project(id), 'saved_bulk_eos', path=path)

    @app.get('/api/projects/{id}/bulk-library')
    async def optimized_bulk_library(id: str):
        return await executor.call(project(id), 'bulk_library')

    @app.get('/api/projects/{id}/bulk-library/lattice')
    async def optimized_bulk_lattice(id: str, source: Literal['inputs', 'archive'], path: str):
        return await executor.call(project(id), 'bulk_library_lattice', source=source, path=path)

    @app.post('/api/projects/{id}/bulk-followup-preview')
    async def bulk_followup_preview(id: str, body: BulkFollowupPreview):
        selected = project(id)
        return await executor.call(selected, 'bulk_followup_preview', root=body.root,
                                   allowed_roots=await bulk_scan_roots(selected),
                                   selection=body.selection.model_dump())

    async def project_config_call(id, action, **arguments):
        selected = project(id)
        try:
            return await executor.call(selected, action, **arguments)
        except ValueError as exc:
            if selected.get('server_id') and str(exc) == 'Unknown bridge action':
                raise HTTPException(409, '服务器运行环境尚未同步配置编辑功能。请更新远端 SurfaceKit 后重试。') from exc
            raise

    @app.get('/api/projects/{id}/configuration')
    async def read_project_config(id: str):
        return await project_config_call(id, 'config_editor_read')

    @app.post('/api/projects/{id}/configuration')
    async def save_project_config(id: str, body: ConfigEditorSave):
        result = await project_config_call(id, 'config_editor_save', **body.model_dump())
        if result.get('conflict'):
            raise HTTPException(409, 'workflow.toml 已在其他位置修改。请重新加载配置并核对后再保存。')
        return result

    @app.post('/api/projects/{id}/mp-downloads/{task_id}/{operation}')
    async def mp_download_files(id:str,task_id:str,operation:Literal['list','preview','rename','delete'],body:dict):
        from .mp_download_files import manage
        return await manage(project(id),executor,task_id,operation,batches=editors.downloads,sessions=directory_sessions,
                            **{k:str(body.get(k,'')) for k in ('group','name','new_name','revision')})

    @app.post('/api/projects/{id}/structure-editor/{action}')
    async def structure_editor(id:str,action:str,request:Request):
        p=studio_project(id)
        raw=await request.body()
        if len(raw)>512*1024:raise HTTPException(413,'编辑请求过大')
        body=json.loads(raw)
        try:
            if action == 'open':
                compact = bool(body.get('compact'))
                if body.get('surface_view') is not None:
                    view = EditorSurfaceView.model_validate(body['surface_view'])
                    if view.basis == 'generated':
                        item = await executor.call(p, 'surface_case_view', task=view.task, record=view.record)
                    else:
                        item = await executor.call(p, 'surface_view', **view.model_dump())
                    info = item.get('surface')
                    labels = {'input':'输入晶胞', 'primitive':'标准原胞', 'conventional':'惯用晶胞', 'generated':'生成的 slab'}
                    label = '('+' '.join(map(str, info['hkl']))+')' if info else labels[view.basis]
                    session = await editors.open_snapshot(p, f'{view.task}/surface/{view.record}/{view.basis}/{view.plane}',
                                                          item['structure'], label, compact)
                    return {**session, 'surface': info}
                if body.get('cell') is not None:
                    from .sftp_browser import bulk_cell_snapshot
                    cell = EditorBulkCell.model_validate(body['cell'])
                    item = await bulk_cell_snapshot(p, executor, directory_sessions, cell.task, cell.record, cell.basis)
                    snapshot = item.get('structure')
                    if snapshot is None:
                        task = await executor.call(p, 'task_status', id=cell.task)
                        records = task['result'].get('records', [])
                        if cell.record >= len(records):
                            raise ValueError('该记录没有可查看的晶胞。')
                        vectors = (records[cell.record].get(cell.basis + '_cell') or {}).get('lattice_vectors')
                        if not vectors:
                            raise ValueError('该记录没有可查看的晶胞。')
                        snapshot = {'lattice': [vectors[axis] for axis in 'abc'], 'atoms': []}
                    labels = {'input':'输入晶胞', 'primitive':'原胞', 'conventional':'惯用晶胞'}
                    return await editors.open_snapshot(p, f'{cell.task}/{cell.record}/{cell.basis}', snapshot,
                                                       labels[cell.basis], compact)
                mp = body.get('mp')
                return await editors.open(p, body.get('path',''), mp, compact,
                                          body.get('source','project'), download_owner(p, mp), expected_digest=body.get('expected_digest'))
            return await editors.handle(p,action,body)
        except EditorConflict as exc:raise HTTPException(409,str(exc)) from exc
        except (asyncssh.Error,OSError,BridgeUnavailableError) as exc:
            raise HTTPException(502,'文件连接或原子保存失败；草稿保留，可重试。'+str(exc)) from exc

    @app.get('/api/projects/{id}/files')
    async def list_files(id:str,path:str='.',offset:int=0,source:Literal['project','home','surfacekit','inputs','archive','slabs']='project'):
        from .sftp_browser import project_listing
        origin = await preview_location(studio_project(id),executor,source)
        listing = await project_listing(origin,executor,directory_sessions,path,max(0,offset))
        paths = PurePosixPath if origin.get('server_id') else Path
        return with_absolute_entries(listing, paths) if source != 'project' else listing

    @app.get('/api/projects/{id}/file')
    async def read_file(id:str,path:str,offset:int=0,limit:int=262144,
                        source:Literal['project','home','surfacekit','inputs','archive']='project'):
        return await executor.call(await preview_location(project(id),executor,source),'read',
                                   path=path,offset=offset,limit=min(limit,2*1024*1024))

    @app.post('/api/projects/{id}/file')
    async def write_file(id:str,body:dict):
        return await executor.call(project(id),'write',path=body['path'],data_base64=body['data_base64'],
                                   overwrite=bool(body.get('overwrite')),expected_sha256=body.get('expected_sha256'))

    @app.get('/api/projects/{id}/structure')
    async def preview_structure(id:str,path:str,source:str='project'):
        return await executor.call(await preview_location(project(id),executor,source),'structure',path=path)

    @app.get('/api/projects/{id}/surface-input-path')
    async def surface_input_path(id: str, path: str, source: str = 'project'):
        from .sftp_browser import select_surface_file
        name = PurePosixPath(path.replace('\\', '/')).name.upper()
        if not name.startswith(('POSCAR', 'CONTCAR')) and not name.endswith('.VASP'):
            raise ValueError('请选择 POSCAR、CONTCAR 或 .vasp 文件。')
        return await select_surface_file(project(id), executor, directory_sessions, source, path)

    async def mp_key_call(id, action, **arguments):
        try:
            return await executor.call(studio_project(id), action, **arguments)
        except ValueError as exc:
            if str(exc) == 'Unknown bridge action':
                raise HTTPException(409, '请先同步服务器的 SurfaceKit 运行环境，再设置此项目的 MP 密钥。') from exc
            raise

    @app.get('/api/projects/{id}/mp-key')
    async def mp_key_status(id: str):
        return await mp_key_call(id, 'mp_key_status')

    @app.post('/api/projects/{id}/mp-key')
    async def mp_key(id: str, request: Request):
        body = await request.json()
        if not isinstance(body, dict) or set(body) != {'api_key'} or not isinstance(body['api_key'], str):
            raise ValueError('请单独提交 Materials Project API 密钥。')
        return await mp_key_call(id, 'mp_key_store', api_key=body['api_key'])

    @app.post('/api/projects/{id}/mp-key/clear')
    async def clear_project_mp_key(id: str):
        return await mp_key_call(id, 'mp_key_clear')

    @app.get('/api/projects/{id}/mp-sources')
    async def mp_sources(id:str):
        p=project(id)
        roots=await mp_source_roots(p,executor)
        library=roots[0]['path']
        if p.get('server_id'):
            try:
                await executor.call({**p,'root':library},'list',limit=1)
                exists=True
            except (ValueError,FileNotFoundError):
                exists=False
        else:
            exists=Path(library).is_dir()
        return {'sources':roots,'summary_default':library if exists else None}

    @app.get('/api/projects/{id}/mp-directories')
    async def mp_directories(id:str,source:int,path:str='.',offset:int=0):
        p=project(id)
        roots=await mp_source_roots(p,executor)
        if not 0 <= source < len(roots):raise ValueError('请选择列表中的来源目录。')
        listing=await executor.call({**p,'root':roots[source]['path']},'list',path=path,offset=max(0,offset))
        return {**listing,'next_offset':max(0,offset)+len(listing['entries']),
                'entries':[item for item in listing['entries'] if item['directory']]}

    @app.get('/api/projects/{id}/bulk-sources')
    async def bulk_sources(id: str):
        from .bulk_sources import roots_for
        return await roots_for(project(id), executor)

    @app.get('/api/projects/{id}/bulk-files')
    async def bulk_files(id: str, source: str, path: str = '.', offset: int = 0, include_sources: bool = False,
                         recent: str | None = None, scan: bool = False):
        from .sftp_browser import bulk_listing
        selected = project(id)
        if scan:
            selected = {**selected, 'reference_roots': scan_references(selected)}
        return await bulk_listing(selected, executor, directory_sessions, source, path, max(0, offset), include_sources, recent)

    @app.get('/api/projects/{id}/download')
    async def download(id:str,path:str,source:Literal['project','home','surfacekit','inputs','archive']='project'):
        p=await preview_location(project(id),executor,source)
        if not p.get('server_id'):return FileResponse(files.path_for(p['root'],path),filename=Path(path).name)
        # Stream bounded reads over SSH instead of loading large remote files.
        from starlette.responses import StreamingResponse
        async def chunks():
            offset=0
            while True:
                result=await executor.call(p,'read',path=path,offset=offset,limit=1024*1024)
                data=base64.b64decode(result['data_base64'])
                if not data:break
                yield data;offset+=len(data)
                if offset>=result['size']:break
        from urllib.parse import quote
        return StreamingResponse(chunks(),media_type='application/octet-stream',headers={'Content-Disposition':"attachment; filename*=UTF-8''"+quote(Path(path).name)})

    @app.post('/api/tasks')
    async def launch_task(body:TaskInput):
        if body.operation in PAUSED_WEB_OPERATIONS:
            raise HTTPException(status_code=409, detail=PAUSED_MESSAGE)
        if body.surface_generation or body.adsorption_generation or body.operation in {'jobs_submit', 'job_submit', 'surface_generate'}:
            async with surface_actions:
                return await launch_registered_task(body)
        return await launch_registered_task(body)

    async def launch_registered_task(body:TaskInput):
        from .bulk_sources import SCAN_OPERATIONS, STRUCTURE_OPERATIONS, roots_for
        p=project(body.project_id)
        if body.operation not in INDEX:raise ValueError('Unknown operation')
        roots=[p['root'],*p.get('reference_roots',[])]
        key = body.idempotency_key
        if body.surface_generation or body.adsorption_generation:
            if not body.approved or body.operation != 'jobs_submit' or body.followup_preparation:
                raise ValueError('请确认该批表面结构的提交方式。')
            if body.surface_generation and body.adsorption_generation:
                raise ValueError('请选择一个生成批次。')
            review = await executor.call(p, 'adsorption_review' if body.adsorption_generation else 'surface_review',
                                         task=body.adsorption_generation or body.surface_generation)
            ready = {row['workdir'] for row in review['rows'] if row['submit_ready']}
            requested = body.parameters.get('workdirs')
            if (not isinstance(requested, list) or not requested or
                any(not isinstance(path, str) or path not in ready for path in requested) or len(set(requested)) != len(requested)):
                raise ValueError('部分算例已移除、已计算或已提交。请刷新表面结果后重新选择。')
            if body.adsorption_generation:
                paths = {(path + '/POSCAR').replace('\\', '/') for path in requested}
                if any(session.project_id == p['id'] and session.source in paths and session.undo_stack
                       for session in editors.sessions.values()):
                    raise ValueError('所选算例还有草稿修改，请先另存并应用编辑，或关闭草稿。')
            if body.parameters.get('surface_inputs') not in {'verify', 'complete'}:
                raise ValueError('请选择表面输入文件的检查方式。')
            body.parameters.update(refresh_lsf=True, allow_resubmit_converged=False,
                                   allow_submit_existing_unconverged=False)
            roots.append(review['output_root'])
        if body.followup_preparation:
            if not body.approved:
                raise ValueError('请先确认本批作业的提交方式。')
            origin = store.get('task_reference', p['id'] + ':' + body.followup_preparation)
            if body.operation != 'jobs_submit' or origin['operation'] != 'bulk_followup':
                raise ValueError('请选择本项目已准备的晶格扫描批次进行提交。')
            prepared = await executor.call(p, 'task_status', id=body.followup_preparation)
            if prepared['operation'] != 'bulk_followup' or prepared['status'] != 'succeeded':
                raise ValueError('请等待扫描点的计算文件准备完成。')
            ready = [row['workdir'] for row in prepared['result']['rows'] if row['status'] == 'created'
                     and row.get('input_complete') and row.get('lsf_prepared') and not row.get('submission')]
            requested = body.parameters.get('workdirs')
            if (not ready or not isinstance(requested, list) or not all(isinstance(path, str) for path in requested)
                or sorted(requested) != sorted(ready)):
                raise ValueError('提交目录必须与这批已准备的扫描算例一致。')
            mode = body.parameters.get('dry_run')
            if mode is not None and not isinstance(mode, bool):
                raise ValueError('请选择模拟提交或正式提交。')
            for ref in store.list('task_reference'):
                if (ref['project_id'] != p['id'] or ref['operation'] != 'jobs_submit'
                    or ref.get('parent_task') != body.followup_preparation):
                    continue
                previous = await executor.call(p, 'task_status', id=ref['remote_task_id'])
                previous_mode = (previous.get('parameters') or {}).get('dry_run')
                attempts = (previous.get('result') or {}).get('submitted')
                never_submitted = (previous['status'] == 'succeeded' and isinstance(attempts, list)
                                   and all(row.get('status') == 'dry_run' for row in attempts))
                if mode is False and (never_submitted or (previous_mode is True
                                       and previous['status'] not in ('queued', 'running'))):
                    continue
                return previous
            roots = await bulk_scan_roots(p)
            kind = 'live' if mode is False else 'simulate' if mode is True else 'submit'
            key = f'bulk-followup-{kind}:' + body.followup_preparation
        if body.operation in ('mp_import','mp_summary') and body.parameters.get('source_dir'):
            roots.extend(item['path'] for item in await mp_source_roots(p,executor))
        if body.operation == 'surface_convergence' and body.parameters.get('bulk_reference'):
            roots.extend(item['path'] for item in await roots_for(p, executor) if item['id'] == 'archive')
        if body.operation == 'ads_models':
            if body.parameters.get('model') == 'dimer':
                raise HTTPException(status_code=409, detail=PAUSED_MESSAGE)
            roots.append((await preview_location(p, executor, 'slabs'))['root'])
        structure_fields = {'surface_analyze':'source', 'surface_generate':'poscar'}
        if body.operation in STRUCTURE_OPERATIONS | SCAN_OPERATIONS or body.operation in structure_fields:
            field = structure_fields.get(body.operation, 'source' if body.operation in STRUCTURE_OPERATIONS else 'root')
            selected = body.parameters.get(field)
            if selected:  # Relative paths stay project-scoped unless a library path was chosen.
                from pathlib import PurePosixPath
                paths = PurePosixPath if p.get('server_id') else Path
                if isinstance(selected, str) and (paths(selected).is_absolute() or selected.startswith('~/')):
                    if field == 'root':
                        roots = await bulk_scan_roots(p)
                    else:
                        permitted = {'mp','imported','inputs','archive','scans','home','surfacekit'}
                        roots.extend(item['path'] for item in await roots_for(p, executor) if item['id'] in permitted)
        value=await executor.call(p,'task_launch',operation=body.operation,parameters=body.parameters,key=key,
            approved=body.approved,preview_task=body.preview_task,allowed_roots=roots)
        store.put('task_reference',{'project_id':p['id'],'remote_task_id':value['id'],'operation':body.operation,
                                  'parent_task':body.followup_preparation or body.surface_generation or body.adsorption_generation or body.parent_task},id=p['id']+':'+value['id'])
        return value

    @app.get('/api/projects/{id}/surface-runs/{task}')
    async def review_surface_run(id: str, task: str):
        return await executor.call(project(id), 'surface_review', task=task)

    @app.post('/api/projects/{id}/surface-runs/{task}/remove')
    async def remove_surface_case(id: str, task: str, index: int):
        async with surface_actions:
            return await executor.call(project(id), 'surface_review', task=task, remove=index)

    @app.get('/api/projects/{id}/adsorption-recent-slabs')
    async def recent_adsorption_slabs(id: str):
        return await executor.call(project(id), 'recent_slabs')

    @app.get('/api/projects/{id}/adsorption-runs/{task}')
    async def review_adsorption_run(id: str, task: str):
        return await executor.call(project(id), 'adsorption_review', task=task)

    @app.post('/api/projects/{id}/adsorption-runs/{task}/remove')
    async def remove_adsorption_case(id: str, task: str, index: int):
        async with surface_actions:
            return await executor.call(project(id), 'adsorption_review', task=task, remove=index)

    @app.post('/api/projects/{id}/adsorption-runs/{task}/apply')
    async def apply_adsorption_case(id: str, task: str, index: int, edited_poscar: str):
        async with surface_actions:
            result = await executor.call(project(id), 'adsorption_review', task=task, apply=index, edited_poscar=edited_poscar)
            path = (result['rows'][index]['workdir'] + '/POSCAR').replace('\\', '/')
            async with editors.lock:
                for session in list(editors.sessions.values()):
                    if session.project_id == id and session.source == path and session.revision == session.saved_revision:
                        async with session.gateway_lock:
                            if session.revision == session.saved_revision:
                                editors.sessions.pop(session.id, None)
            return result

    @app.get('/api/projects/{id}/tasks')
    async def task_list(id:str):return await executor.call(project(id),'tasks')

    @app.get('/api/projects/{id}/tasks/{task}')
    async def task_status(id:str,task:str):return await executor.call(project(id),'task_status',id=task)

    @app.get('/api/projects/{id}/tasks/{task}/bulk-cell')
    async def task_bulk_cell(id: str, task: str, record: int, basis: Literal['input','primitive','conventional']):
        from .sftp_browser import bulk_cell_snapshot
        return await bulk_cell_snapshot(project(id), executor, directory_sessions, task, record, basis)

    @app.post('/api/projects/{id}/tasks/{task}/bulk-cell')
    async def task_bulk_visualization(id: str, task: str, record: int,
                                      basis: Literal['input','primitive','conventional'], body: BulkViewRequest):
        result = await task_bulk_cell(id, task, record, basis)
        if not result['available']:
            if body.action == 'scene':
                return result
            raise ValueError('该晶胞未保存原子坐标快照')
        return await asyncio.to_thread(visualize_bulk_cell, result['structure'], basis, body)

    @app.post('/api/projects/{id}/tasks/{task}/cancel')
    async def task_cancel(id:str,task:str):return await executor.call(project(id),'task_cancel',id=task)

    @app.get('/api/lineage')
    def lineage():return store.list('task_reference')

    @app.get('/api/agent/settings')
    def agent_settings():
        values=store.list('agent_settings')
        defaults = {'base_url':agent.DEFAULT_URL, 'model':agent.DEFAULT_MODEL, 'persist':False,
                    'thinking_depth':'off' if values else 'high'}
        return {**defaults, **(values[0] if values else {}),
                'has_key':bool(vault.get('deepseek') or os.getenv('DEEPSEEK_API_KEY'))}

    def agent_config(body):
        saved=agent_settings()
        try:
            url=agent.normalize_base_url(body.get('base_url',saved['base_url']))
            model=str(body.get('model',saved['model'])).strip()
            if not model:raise ValueError('请填写模型名称')
            depth=agent.validate_thinking_depth(body.get('thinking_depth',saved['thinking_depth']))
        except (ValueError,AttributeError) as exc:raise HTTPException(422,str(exc)) from exc
        return {'base_url':url,'model':model,'thinking_depth':depth,'persist':bool(body.get('persist',saved.get('persist',False)))}

    @app.post('/api/agent/settings')
    async def agent_save(request:Request):
        body=await request.json();config=agent_config(body)
        key=body.get('api_key') or vault.get('deepseek') or os.getenv('DEEPSEEK_API_KEY')
        if key:vault.set('deepseek',key,config['persist'],clear_persisted=not config['persist'])
        store.put('agent_settings',config,id='default')
        return agent_settings()

    @app.post('/api/agent/test')
    async def agent_test(request:Request):
        body=await request.json();config=agent_config(body)
        key=body.get('api_key') or vault.get('deepseek') or os.getenv('DEEPSEEK_API_KEY')
        return await agent.test_connection(config,key)

    @app.get('/api/agent/conversations')
    def conversation_list(project_id:str|None=None,group:str|None=None,q:str='',offset:int=0,limit:int=20):
        return conversations.listing(project_id,group,q,offset,limit)

    @app.post('/api/agent/conversations')
    async def conversation_create(request:Request):
        body=await request.json();project(body['project_id'])
        if body.get('group') not in GROUPS:raise ValueError('Unknown module')
        return conversations.create(body['project_id'],body['group'])

    @app.post('/api/agent/conversations/delete')
    async def conversation_delete(request:Request):
        body=await request.json();ids=list(dict.fromkeys(body.get('ids',[])))
        if len(ids)>100:raise ValueError('一次最多删除100条对话')
        for identifier in ids:
            if conversations.get(identifier).get('status')=='generating':raise ValueError('对话正在生成，暂时不能删除')
        return conversations.delete(ids)

    @app.get('/api/agent/conversations/{identifier}')
    def conversation_get(identifier:str):return conversations.get(identifier)

    @app.post('/api/agent/conversations/{identifier}/rename')
    async def conversation_rename(identifier:str,request:Request):
        body=await request.json();record=conversations.get(identifier)
        title=str(body.get('title','')).strip()
        if not title or len(title)>120:raise ValueError('标题应为1–120个字符')
        if record.get('status')=='generating':raise ValueError('对话正在生成，请稍后修改标题')
        return conversations.save({**record,'title':title})

    @app.post('/api/agent/conversations/{identifier}/action-task')
    async def action_link(identifier:str,request:Request):
        body=await request.json();record=conversations.get(identifier)
        reference=store.get('task_reference',record['project_id']+':'+str(body['task_id']))
        try:
            index=int(body['message_index']);action_index=int(body['action_index'])
            if index<0 or action_index<0:raise ValueError('Invalid action index')
            action=record['messages'][index]['actions'][action_index]
        except (IndexError,KeyError,TypeError) as exc:raise ValueError('操作卡不存在') from exc
        if action['operation']!=reference['operation']:raise ValueError('任务与操作卡不符')
        action['task_id']=body['task_id']
        return conversations.save(record)

    @app.post('/api/agent/chat')
    async def agent_chat(request:Request):
        body=await request.json();p=project(body['project_id']);group=body.get('group','04')
        if group not in GROUPS:raise ValueError('Unknown module')
        record=conversations.get(body['conversation_id']) if body.get('conversation_id') else conversations.create(p['id'],group)
        if record['project_id']!=p['id'] or record['group']!=group:raise ValueError('对话与当前项目或模块不符')
        if record['id'] in active_conversations or record.get('status')=='generating':raise ValueError('该对话正在生成回复，请稍候')
        incoming=[m for m in body.get('messages',[]) if m.get('role')=='user' and str(m.get('content','')).strip()]
        if not incoming:raise ValueError('请输入问题')
        record['messages'].append(conversation_message('user',incoming[-1]['content']))
        if len(record['messages'])==1:record['title']=conversations.title(record['messages'])
        record['status']='generating';record=conversations.save(record)
        active_conversations.add(record['id'])
        try:
            history=[{'role':m['role'],'content':m['content']} for m in record['messages'] if m['role'] in ('user','assistant')]
            response=await agent.chat(agent_settings(),vault.get('deepseek') or os.getenv('DEEPSEEK_API_KEY'),
                                      history,p,group,executor,context=body.get('context'))
            record['messages'].append(conversation_message('assistant',response.get('content',''),response))
            record['status']='ready';conversations.save(record)
            return {**{k:v for k,v in response.items() if k in ('content','runtime','events','actions')},'conversation_id':record['id']}
        except Exception as exc:
            record['messages'].append(conversation_message('error',str(exc)))
            record['status']='error';conversations.save(record)
            raise
        finally:active_conversations.discard(record['id'])

    @app.get('/api/conversations')
    def legacy_conversations():return store.list('conversation')

    static=Path(__file__).parent/'static'
    if static.exists():app.mount('/',StaticFiles(directory=static,html=True),name='frontend')
    return app
