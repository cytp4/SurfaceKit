"""Browse and manage grouped POSCARs from a project's completed MP download."""
import asyncio
import base64
import hashlib
import os
import re
import stat
import uuid
from collections import OrderedDict
from contextlib import asynccontextmanager
from pathlib import Path, PurePosixPath

import asyncssh

from . import files
from .mp_sources import source_roots
from .sftp_browser import ListingUnavailable, canonical, project_paths, read_task_json


def poscar_name(name):
    return bool(re.fullmatch(r'POSCAR[^<>:"/\\|?*\x00-\x1f]*', name)) and not name.endswith(('.', ' '))


def group_name(name):
    return bool(re.fullmatch(r'[A-Z][a-z]?(?:-[A-Z][a-z]?)*_only', name))


def entry(group, name, size, modified):
    return {'group':group, 'name':name, 'size':size, 'revision':f'{size}:{int(modified)}'}


def check_revision(row, revision):
    if row['revision'] != revision:
        raise ValueError('文件已变更，请刷新列表后重试。')


def local_action(root, operation, group, name, new_name, revision):
    if operation == 'list':
        return [entry(d.name, p.name, s.st_size, s.st_mtime)
                for d in sorted(root.glob('*_only')) if group_name(d.name) and d.resolve()==d and d.is_dir()
                for p in sorted(d.glob('POSCAR*')) if poscar_name(p.name) and p.resolve()==p
                for s in [p.stat()] if stat.S_ISREG(s.st_mode)]
    path = root/group/name
    if path.resolve()!=path or not path.is_file():
        raise ValueError('所选 POSCAR 已移动或删除。')
    s = path.stat()
    check_revision(entry(group,name,s.st_size,s.st_mtime),revision)
    if operation == 'read':
        return base64.b64decode(files.editor_read(root, path)['data_base64'])
    if operation == 'preview':
        return files.structure(root,path)
    if operation == 'delete':
        path.unlink()
    elif os.name == 'nt':
        path.rename(path.with_name(new_name))  # Windows refuses an existing destination.
    else:
        target=path.with_name(new_name)
        os.link(path,target)  # Exclusive publication also under simultaneous renames.
        try:
            path.unlink()
        except OSError:
            target.unlink()
            raise


async def remote_action(sftp,root,operation,group,name,new_name,revision):
    if operation == 'list':
        rows=[]
        async for directory in sftp.scandir(str(root)):
            if group_name(directory.filename) and directory.attrs.type==asyncssh.FILEXFER_TYPE_DIRECTORY:
                async for item in sftp.scandir(str(root/directory.filename)):
                    if poscar_name(item.filename) and item.attrs.type==asyncssh.FILEXFER_TYPE_REGULAR:
                        rows.append(entry(directory.filename,item.filename,item.attrs.size,item.attrs.mtime))
        return sorted(rows,key=lambda r:(r['group'],r['name']))
    path=str(root/group/name)
    if await sftp.realpath(path)!=path:
        raise ValueError('请选择下载目录中的普通文件。')
    attrs=await sftp.lstat(path)
    if attrs.type!=asyncssh.FILEXFER_TYPE_REGULAR:
        raise ValueError('请选择普通 POSCAR 文件。')
    check_revision(entry(group,name,attrs.size,attrs.mtime),revision)
    if operation=='read':
        if attrs.size > files.EDITOR_MAX_BYTES:
            raise ValueError('结构编辑文件上限为16 MiB')
        async with sftp.open(path, 'rb') as handle:
            data = await handle.read(attrs.size + 1)
            after = await handle.stat()
        check_revision(entry(group, name, after.size, after.mtime), revision)
        if len(data) != attrs.size:
            raise ValueError('文件读取期间发生变化，请刷新列表')
        return data
    if operation=='delete':
        await sftp.remove(path)
    elif operation=='rename':
        await sftp.rename(path,str(root/group/new_name))  # Standard SFTP rename never overwrites.


@asynccontextmanager
async def connection(project, executor):
    conn = await executor.connect(executor.store.get('server', project['server_id']))
    try:
        async with conn.start_sftp_client() as sftp:
            yield sftp
    finally:
        await executor.close(conn)


class DownloadBatches:
    """Only roots authorized by a successful project-scoped listing can be opened."""
    def __init__(self):
        self.recent = OrderedDict()

    def remember(self, project, task, root, snapshots):
        key = (project['id'], task)
        self.recent[key] = root, snapshots
        self.recent.move_to_end(key)
        if len(self.recent) > 32:
            self.recent.popitem(last=False)

    def source(self, project, request):
        if not isinstance(request, dict) or not all(isinstance(request.get(k), str)
                                                   for k in ('task','group','name','revision')):
            raise ValueError('请选择下载列表中的 POSCAR')
        group, name, revision = (request[k] for k in ('group', 'name', 'revision'))
        if not group_name(group) or not poscar_name(name):
            raise ValueError('请选择元素目录中的 POSCAR')
        batch = self.recent.get((project['id'], request['task']))
        if batch is None:
            raise ValueError('请刷新 MP 下载文件列表后重新选择')
        root, snapshots = batch
        key = (group, name, revision)
        return (root, *key), snapshots.get(key)


async def read_source(project, executor, source):
    root, group, name, revision = source
    if project.get('server_id'):
        async with connection(project, executor) as sftp:
            return await remote_action(sftp, root, 'read', group, name, '', revision)
    return await asyncio.to_thread(local_action, root, 'read', group, name, '', revision)


async def save_project_copy(project, executor, source, digest, target, data):
    def verify(raw):
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError('MP 源文件已变化，请刷新列表并核对草稿')

    root, group, name, revision = source
    if not project.get('server_id'):
        return await asyncio.to_thread(files.publish_editor_copy, project['root'], target, data,
            lambda: verify(local_action(root, 'read', group, name, '', revision)))
    relative = PurePosixPath(target)
    if relative.is_absolute() or '..' in relative.parts or not relative.name:
        raise ValueError('请输入项目内的相对文件名')
    files.check_public_parts(relative.parts)
    async with connection(project, executor) as sftp:
        base = PurePosixPath(await sftp.realpath(project['root']))
        dest = base / relative
        # Check ancestors before mkdir, including existing symlinks on older SFTP servers.
        parent = base
        for part in relative.parts[:-1]:
            parent /= part
            if not await sftp.lexists(str(parent)):
                await sftp.makedirs(str(parent), exist_ok=True)
            if await sftp.realpath(str(parent)) != str(parent):
                raise ValueError('请选择项目内的普通目录')
        temp = str(parent / ('.surfacekit-editor-' + uuid.uuid4().hex))
        try:
            async with sftp.open(temp, 'xb') as handle:
                await handle.write(data)
            verify(await remote_action(sftp, root, 'read', group, name, '', revision))
            await sftp.rename(temp, str(dest))  # Standard rename is exclusive.
        finally:
            if await sftp.lexists(temp):
                await sftp.remove(temp)
    return {'path':relative.as_posix(), 'size':len(data), 'sha256':hashlib.sha256(data).hexdigest()}


async def batch_snapshots(sftp, root, rows):
    # Prime small batches on the listing connection. Large batches read on demand.
    if len(rows) > 12 or sum(row['size'] for row in rows) > 65536:
        return {}
    keys = [(r['group'], r['name'], r['revision']) for r in rows]
    reads = await asyncio.gather(*(remote_action(sftp, root, 'read', g, n, '', v)
                                  for g, n, v in keys), return_exceptions=True)
    return {key: raw for key, raw in zip(keys, reads) if isinstance(raw, bytes)}


async def completed_batch_list(sftp, project, task_id, batches):
    project_root = await canonical(sftp, PurePosixPath(project['root']))
    status = await read_task_json(sftp, project_root, task_id, 'status.json')
    if status.get('operation') != 'mp_download' or status.get('status') != 'succeeded':
        raise ValueError('请选择本项目已完成的 MP 下载任务。')
    result = await read_task_json(sftp, project_root, task_id, 'result.json')
    output = result.get('output_dir')
    if not isinstance(output, str) or not output:
        raise ListingUnavailable
    root = await canonical(sftp, PurePosixPath(output))
    if not root.is_relative_to(project_root):
        _, library, _, _, _ = await project_paths(sftp, project_root)
        if not root.is_relative_to(await canonical(sftp, library)):
            raise ValueError('下载目录超出本项目或配置的 MP 库。')
    rows = await remote_action(sftp, root, 'list', '', '', '', '')
    if batches:
        batches.remember(project, task_id, root, await batch_snapshots(sftp, root, rows))
    return {'directory': str(root), 'entries': rows}


async def manage(project,executor,task_id,operation,group='',name='',new_name='',revision='',batches=None,sessions=None):
    if operation == 'list' and sessions is not None and project.get('server_id'):
        try:
            async with sessions.session(project) as sftp:
                return await completed_batch_list(sftp, project, task_id, batches)
        except ListingUnavailable:
            pass
    task=await executor.call(project,'task_status',id=task_id)
    if task.get('operation')!='mp_download' or task.get('status')!='succeeded':
        raise ValueError('请选择本项目已完成的 MP 下载任务。')
    if operation not in ('list','preview','rename','delete'):
        raise ValueError('未知文件操作。')
    if operation!='list' and not (group_name(group) and poscar_name(name)):
        raise ValueError('请选择元素目录中的 POSCAR。')
    if operation=='rename' and (not poscar_name(new_name) or new_name==name):
        raise ValueError('请使用以 POSCAR 开头的新文件名，不含路径或特殊字符。')
    locations=await source_roots(project,executor)
    bases=[project['root'],locations[0]['path']]
    output=task['result']['output_dir']
    snapshots = {}
    if project.get('server_id'):
        conn=await executor.connect(executor.store.get('server',project['server_id']))
        try:
            async with conn.start_sftp_client() as sftp:
                root=PurePosixPath(await sftp.realpath(output))
                allowed=[PurePosixPath(await sftp.realpath(p)) for p in bases]
                if not any(root.is_relative_to(p) for p in allowed):
                    raise ValueError('下载目录超出本项目或配置的 MP 库。')
                result=await remote_action(sftp,root,operation,group,name,new_name,revision)
                if batches and operation == 'list':
                    snapshots = await batch_snapshots(sftp, root, result)
        finally:
            await executor.close(conn)
        if operation=='preview':
            return await executor.call({**project,'root':str(root)},'structure',path=f'{group}/{name}')
    else:
        root=Path(output).resolve()
        if not any(root.is_relative_to(Path(p).resolve()) for p in bases):
            raise ValueError('下载目录超出本项目或配置的 MP 库。')
        if not root.is_dir():
            raise ValueError('下载目录已移动或删除。')
        try:
            result=await asyncio.to_thread(local_action,root,operation,group,name,new_name,revision)
        except FileExistsError as exc:
            raise ValueError('目标名称已存在，请换一个名称。') from exc
        if operation=='preview':
            return result
    if batches:
        if operation == 'list':
            batches.remember(project, task_id, root, snapshots)
        elif operation in ('rename','delete'):
            batches.recent.pop((project['id'], task_id), None)
    return {'directory':str(root),'entries':result} if operation=='list' else {'ok':True}
