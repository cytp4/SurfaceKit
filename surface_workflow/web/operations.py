from __future__ import annotations
from pathlib import Path
from surface_workflow.project import Project
from surface_workflow.config import update_config_values,load_config
from .catalog import jsonable


def project_info(project:Project):
    return {'root':str(project.root),'database':str(project.db_path),
            'directories':{n:str(project.path(n)) for n in ('inputs','generated','runs','analysis')}}


def config_read(project:Project):
    path=project.root/'workflow.toml'
    return {'path':str(path),'text':path.read_text(encoding='utf-8') if path.exists() else '',
            'effective':jsonable(project.config)}


def profiles(project:Project):return jsonable(project.config.vasp_profiles)


def config_update(project:Project,updates:dict[str,dict]):
    blocked={'api_key','password','token','secret'}
    entries={}
    for section,values in updates.items():
        for k,v in values.items():
            if any(x in k.lower() for x in blocked):raise ValueError('Use the credential settings for secrets')
            entries[(section,k)]=v
    path=project.root/'workflow.toml'
    if not path.exists():
        from surface_workflow.config import write_default_config
        write_default_config(path)
    update_config_values(path,entries)
    return {'path':str(path),'status':'updated'}
