"""Scoped structure and calculation directories for the Bulk workspace."""
from pathlib import Path, PurePosixPath

from . import files
from .mp_sources import paths_on_host, project_source_paths

STRUCTURE_OPERATIONS = {'bulk_analyze', 'bulk_scan'}
SCAN_OPERATIONS = {'bulk_eos', 'bulk_optimize', 'bulk_refine', 'bulk_followup', 'bulk_export', 'bulk_summary'}
REMOTE_LOCATIONS = (
    {'id': 'surfacekit', 'label': 'SurfaceKit 数据目录', 'path': '~/surfacekit_data'},
    {'id': 'home', 'label': '服务器用户目录', 'path': '~'},
)


async def roots_for(project, executor):
    return source_options(await project_source_paths(project, executor), project.get('reference_roots', []),
                          remote=bool(project.get('server_id')))


def source_options(paths, reference_roots, *, remote=False):
    root, mp, inputs, generated, archive = paths
    roots = [
        ('mp', 'MP 下载库', mp),
        ('imported', '已导入的 MP 结构', inputs / 'bulk' / 'from_mp'),
        ('inputs', '项目体相输入及优化结果', inputs / 'bulk'),
        ('archive', '用户优化体相库', archive),
        ('scans', '项目体相计算', generated / 'bulk'),
        ('project', '项目目录', root),
        *((f'reference-{i}', '附加参考目录', path) for i, path in enumerate(reference_roots)),
    ]
    options = [{'id': key, 'label': label, 'path': str(path)} for key, label, path in roots]
    return options + list(REMOTE_LOCATIONS) if remote else options


def remote_location(project, source):
    if source == 'project':
        return project
    option = next((entry for entry in REMOTE_LOCATIONS if entry['id'] == source), None)
    if not option or not project.get('server_id'):
        raise ValueError('请选择计算服务器上的文件位置。')
    return {**project, 'root': option['path']}


async def preview_location(project, executor, source):
    if source == 'project' or any(option['id'] == source for option in REMOTE_LOCATIONS):
        return remote_location(project, source)
    if source == 'slabs':
        _, _, _, generated, _ = await project_source_paths(project, executor)
        return {**project, 'root': str(generated / 'surface')}
    option = next((entry for entry in await roots_for(project, executor) if entry['id'] == source), None)
    if option is None:
        raise ValueError('请选择已登记的结构来源目录。')
    return {**project, 'root': option['path']}


def browse_root(roots, source, path, recent, paths):
    if recent and source == 'mp' and path == '.':
        candidate = paths(recent)
        for root in roots:
            base = paths(root['path'])
            if root['id'] in {'mp', 'project'} and '..' not in candidate.parts and candidate.is_relative_to(base):
                return root, str(candidate.relative_to(base))
    root = next((r for r in roots if r['id'] == source), None)
    if root is None:
        raise ValueError('请选择已登记的体相来源目录。')
    return root, path


def with_absolute_entries(result, paths):
    # Build absolute selections from the server's canonical root, including ~ and realpaths.
    canonical = paths(result['path'])
    for _ in paths(result['relative']).parts:
        canonical = canonical.parent
    return {**result, 'entries': [{**item, 'absolute': str(canonical / item['path'])}
                                  for item in result['entries']]}


def browse_result(root, result, offset, paths):
    entries = [item for item in with_absolute_entries(result, paths)['entries']
               if (item['directory'] or item['name'].upper().startswith(('POSCAR', 'CONTCAR'))
                   or item['name'].lower().endswith(('.vasp', '.cif')))]
    return {**result, 'entries': entries, 'source': root['id'], 'next_offset': offset + len(result['entries'])}


def browse_on_host(project_root, reference_roots, source, path, offset, include_sources=False, recent=None):
    roots = source_options(paths_on_host(project_root), reference_roots)
    root, path = browse_root(roots, source, path, recent, Path)
    try:
        result = browse_result(root, files.listing(root['path'], path, offset), offset, Path)
    except (ValueError, OSError) as exc:
        if not include_sources:
            raise
        result = {'source': root['id'], 'listing_error': str(exc)}
    return {**result, 'sources': roots} if include_sources else result


async def listing(project, executor, source, path, offset, include_sources=False, recent=None):
    references = project.get('reference_roots', [])
    remote = bool(project.get('server_id'))
    external = remote and any(option['id'] == source for option in REMOTE_LOCATIONS)
    if not external:
        try:
            result = await executor.call(project, 'bulk_browser', reference_roots=references,
                                         source=source, path=path, offset=offset,
                                         include_sources=include_sources, recent=recent)
            if remote and include_sources:
                known = {item['id'] for item in result['sources']}
                result['sources'] += [item for item in REMOTE_LOCATIONS if item['id'] not in known]
            return result
        except ValueError as exc:
            if str(exc) != 'Unknown bridge action':
                raise
    # Use the ordinary list protocol for the new roots and installations predating bulk_browser.
    roots = source_options(await project_source_paths(project, executor, use_bridge=external),
                           references, remote=remote)
    root, path = browse_root(roots, source, path, recent, PurePosixPath)
    try:
        result = await executor.call({**project, 'root': root['path']}, 'list', path=path, offset=offset)
        result = browse_result(root, result, offset, PurePosixPath)
    except (ValueError, OSError) as exc:
        if not include_sources:
            raise
        result = {'source': root['id'], 'listing_error': str(exc)}
    return {**result, 'sources': roots} if include_sources else result
