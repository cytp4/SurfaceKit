"""Locate MP input directories on the machine running the selected project."""
from pathlib import Path, PurePosixPath
import tomllib

from surface_workflow.config import DEFAULT_MATERIAL_LIBRARY
from surface_workflow.project import Project
from .files import path_for


def paths_on_host(root):
    path_for(root, 'workflow.toml')
    local = Project(root)
    return (local.root, local.mp_library_root, local.inputs_root, local.generated_root,
            (Path.home() / 'surfacekit_data' / 'opt_bulk').resolve())


def configured_remote_paths(root, home, directories):
    root, home = PurePosixPath(root), PurePosixPath(home)

    def resolve(value):
        path = PurePosixPath(value)
        if path.parts[:1] == ('~',):
            return home.joinpath(*path.parts[1:])
        return root / path

    materials = PurePosixPath(directories.get('material_library', DEFAULT_MATERIAL_LIBRARY.as_posix()))
    return (root, resolve(directories.get('mp_library', materials / 'mp')),
            resolve(directories.get('inputs_root', 'inputs')),
            resolve(directories.get('generated_root', 'generated')),
            resolve('~/surfacekit_data/opt_bulk'))


async def project_source_paths(project, executor, *, use_bridge=True):
    if project.get('server_id'):
        if use_bridge:
            try:
                return tuple(PurePosixPath(path) for path in await executor.call(project, 'source_paths'))
            except ValueError as exc:
                if str(exc) != 'Unknown bridge action':
                    raise
        # Use the existing SSH bridge, including on installations predating the form.
        try:
            data = await executor.call(project, 'read', path='workflow.toml')
        except (ValueError, FileNotFoundError) as exc:
            if not isinstance(exc, FileNotFoundError) and 'No such file or directory' not in str(exc):
                raise
            directories = {}
        else:
            if data['truncated']:
                raise ValueError('workflow.toml 超出读取范围，请检查配置文件。')
            directories = tomllib.loads(data['text']).get('directories', {})
        home = await executor.call({**project, 'root':'~'}, 'capabilities')
        return configured_remote_paths(project['root'], home['root'], directories)
    return paths_on_host(project['root'])


async def source_roots(project, executor):
    root, library, inputs, _, _ = await project_source_paths(project, executor)
    return [
        {'label':'MP 下载库', 'path':str(library)},
        {'label':'项目输入目录', 'path':str(inputs)},
        {'label':'已导入的 MP 结构', 'path':str(inputs / 'bulk' / 'from_mp')},
        {'label':'项目目录', 'path':str(root)},
        *({'label':'附加参考目录', 'path':path} for path in project.get('reference_roots', [])),
    ]
