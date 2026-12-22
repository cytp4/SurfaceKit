"""Fixed JSON-over-SSH protocol; never executes client shell snippets."""
from __future__ import annotations
import json
from pathlib import Path
import sys
from . import files
from .json_data import jsonable


def dispatch(request):
    from surface_workflow.version import __version__
    action=request['action'];root=str(Path(request['root']).expanduser().resolve());args=request.get('arguments',{})
    files.check_credential_directory(root)
    if action=='capabilities':
        return {'version':__version__,'protocol':1,'root':root,'python':sys.version.split()[0],
                'research_io':1,'research_runs_io':1,'research_bulk_io':1,'research_models_io':1,'research_symmetry_io':1,'research_cluster_io':1,'job_center_io':1,'analysis_center_io':1,'phase_io':1,'materials_io':1,'structure_editor_io':1,'structure_editor_max_bytes':files.EDITOR_MAX_BYTES,
                'config_editor_io':1,'mp_key_store':1,'node_availability_io':1,'material_workspaces':1,'bulk_followup':1,
                'python_executable':sys.executable,
                'package_path':str(Path(__file__).resolve().parents[1])}
    if action=='materials':
        from .materials import materials
        return materials(root,args['request'])
    if action in ('analysis_center', 'phase_analysis', 'flow_catalog'):
        from .analysis_center import analyze
        return analyze(root,args['request'])
    if action=='job_center':
        from .job_center import job_center
        return job_center(root,args['request'])
    if action == 'research_run':
        from .research_runs import research_run
        return research_run(root,args['request'])
    if action == 'research':
        from .research import research
        return research(root, request=args['request'])
    if action in ('research_import','flow_transfer'):
        import base64
        import hashlib
        from .research import DraftTransfer, research
        body = DraftTransfer.model_validate(args['request'])
        data = base64.b64decode(args['data_base64'], validate=True)
        if hashlib.sha256(data).hexdigest() != args['sha256']:
            raise ValueError('草稿传输校验失败。')
        request = dict(action='create', target=body.target, expected=body.expected,
                       name=body.name, note=body.note)
        origin = dict(id=body.offline_task, version=body.version, offline=True)
        from .research_parameters import Settings
        draft=dict(origin=origin,settings=Settings.model_validate(args.get('settings') or {}).model_dump(),
                   template=args.get('template'), model_kind=args.get('model_kind'),
                   pattern_settings=args.get('pattern_settings'),cluster_settings=args.get('cluster_settings'))
        return research(root, request, edited=data, draft=draft, new_project=body.project_name)
    if action == 'research_save':
        import base64
        from .research import research
        request = dict(action='apply', target=args['target'], source=args['source'], digest=args['digest'])
        result = research(root, request, edited=base64.b64decode(args['data_base64'], validate=True),
                          operations=args.get('operations', []))
        record = next(r for r in result['records'] if r['id'] == args['target'])
        latest = record['versions'][-1]
        return dict(path=latest['path'], sha256=latest['digest'], record=record)
    if action == 'node_availability':
        from surface_workflow.project import Project
        from .node_availability import NodeDemand, query_node_availability
        return query_node_availability(Project(root).config, NodeDemand.model_validate(args))
    if action == 'job_read':
        from surface_workflow.project import Project
        from .catalog import function, validate
        allowed = {'queues', 'running_jobs', 'job_hosts', 'job_load', 'job_details', 'job_environment', 'job_modules'}
        operation = args['operation']
        if operation not in allowed:
            raise ValueError('This endpoint accepts registered cluster read operations only')
        values = validate(operation, args.get('parameters', {}))
        if operation == 'queues':
            values['config'] = Project(root).config
        return jsonable(function(operation)(**values))
    if action=='list':return files.listing(root,**args)
    if action=='bulk_browser':
        from .bulk_sources import browse_on_host
        return browse_on_host(root, **args)
    if action=='surface_view':
        from .surface_visualization import surface_view
        return surface_view(root, **args)
    if action in ('surface_review', 'surface_case_view'):
        from . import surface_review
        return getattr(surface_review, action)(root, **args)
    if action in ('adsorption_review', 'recent_slabs'):
        from . import adsorption_review
        return getattr(adsorption_review, action)(root, **args)
    if action in ('bulk_library', 'bulk_library_lattice'):
        from . import bulk_library
        return getattr(bulk_library, action)(root, **args)
    if action=='bulk_followup_preview':
        from surface_workflow.workflows.bulk_followup import FollowupSelection, preview_bulk_followup
        from .catalog import resolve_paths
        scan = resolve_paths({'root': args['root']}, root, args['allowed_roots'])['root']
        return preview_bulk_followup(scan, FollowupSelection.model_validate(args['selection']))
    if action in ('create_material', 'recent_mp', 'recent_bulk', 'saved_bulk_eos'):
        from . import workspaces
        return getattr(workspaces, action)(root, **args)
    if action=='source_paths':
        from .mp_sources import paths_on_host
        return paths_on_host(root)
    if action=='directories':return files.directories(root,**args)
    if action=='create_directory':
        name = args['name']
        if not name or name in {'.', '..'} or any(c in name for c in '/\\'):
            raise ValueError('新目录名称不能包含路径分隔符或使用 . / ..。')
        directory = files.path_for(root, name)
        try:
            directory.mkdir()
        except FileExistsError as exc:
            raise ValueError('该名称已经存在，请选择现有目录或换一个名称。') from exc
        return {'path': str(directory)}
    if action=='read':return files.read(root,**args)
    if action=='editor_read':return files.editor_read(root,**args)
    if action=='editor_save':return files.editor_save(root,**args)
    if action in ('config_editor_read', 'config_editor_save'):
        from .config_editor import read_config, save_config
        return read_config(root) if action == 'config_editor_read' else save_config(root, **args)
    if action=='write':return files.write(root,**args)
    if action=='structure':return files.structure(root,**args)
    if action in ('mp_key_status', 'mp_key_store', 'mp_key_clear'):
        from surface_workflow.workflows.mp import clear_mp_api_key, get_mp_api_status, save_mp_api_key
        from surface_workflow.project import Project
        project = Project(root)
        if action == 'mp_key_status':
            return get_mp_api_status(project)
        if action == 'mp_key_clear':
            clear_mp_api_key(project)
            return {'configured': False, 'source': ''}
        save_mp_api_key(project, args.get('api_key'))
        return {'configured': True, 'source': 'project-user-store'}
    if action=='mkdir':
        p=files.path_for(root,args['path']);p.mkdir(parents=True,exist_ok=True);return {'path':str(p)}
    if action in ('task_launch','task_status','task_cancel','task_bulk_cell','tasks'):
        from . import tasks
        handlers = {'task_launch':tasks.launch, 'task_status':tasks.status,
                    'task_cancel':tasks.cancel, 'task_bulk_cell':tasks.bulk_cell_snapshot, 'tasks':tasks.list_tasks}
        return handlers[action](root, **args)
    raise ValueError('Unknown bridge action')


def main():
    try:
        raw=sys.stdin.buffer.read(24*1024*1024+1)
        if len(raw)>24*1024*1024:raise ValueError('Request too large')
        result=dispatch(json.loads(raw))
        print(json.dumps({'ok':True,'result':jsonable(result)},ensure_ascii=False))
    except Exception as exc:
        print(json.dumps({'ok':False,'error':str(exc)},ensure_ascii=False));sys.exit(1)


if __name__=='__main__':main()
