"""Read directory metadata via the existing authenticated SFTP transport."""
import asyncio
import json
from contextlib import asynccontextmanager
from collections import defaultdict
from dataclasses import dataclass
from pathlib import PurePosixPath
import tomllib

import asyncssh

from . import bulk_sources, files, tasks
from .mp_sources import configured_remote_paths


class ListingUnavailable(Exception):
    """Use the existing Python bridge when SFTP cannot represent a listing."""


@dataclass
class Channel:
    profile: dict
    jump: dict | None
    connection: asyncssh.SSHClientConnection
    sftp: asyncssh.SFTPClient
    timeout: asyncio.TimerHandle | None = None


class DirectorySessions:
    """One short-lived SFTP channel per saved profile for read-only browsing."""
    def __init__(self, executor):
        self.executor = executor
        self.idle = {}
        self.locks = defaultdict(asyncio.Lock)
        self.generations = defaultdict(int)

    def expire(self, server_id):
        channel = self.idle.pop(server_id, None)
        if channel:
            channel.timeout.cancel()
            channel.connection.close()
            tunnel = getattr(channel.connection, '_surfacekit_tunnel', None)
            if tunnel:
                tunnel.close()
        return channel

    def invalidate(self, server_id):
        self.generations[server_id] += 1
        for key, channel in list(self.idle.items()):
            if key == server_id or channel.profile.get('jump_id') == server_id:
                self.expire(key)

    async def close(self):
        channels = [self.expire(key) for key in list(self.idle)]
        await asyncio.gather(*(self.executor.close(ch.connection) for ch in channels), return_exceptions=True)

    @asynccontextmanager
    async def session(self, project):
        server_id = project['server_id']
        async with self.locks[server_id]:
            profile = self.executor.store.get('server', server_id)
            jump_id = profile.get('jump_id')
            jump = self.executor.store.get('server', jump_id) if jump_id else None
            generation = self.generations[server_id], self.generations[jump_id]
            channel = self.idle.pop(server_id, None)
            if channel:
                channel.timeout.cancel()
                if channel.connection.is_closed() or channel.profile != profile or channel.jump != jump:
                    await self.executor.close(channel.connection)
                    channel = None
            if channel is None:
                conn = await self.executor.connect(profile)
                try:
                    sftp = await conn.start_sftp_client()
                except (asyncssh.ChannelOpenError, asyncssh.SFTPError) as exc:
                    await self.executor.close(conn)
                    raise ListingUnavailable from exc
                except BaseException:
                    await self.executor.close(conn)
                    raise
                channel = Channel(profile,jump,conn,sftp)
            try:
                yield channel.sftp
            except (asyncssh.ConnectionLost, asyncssh.ChannelOpenError,
                    asyncssh.SFTPConnectionLost, asyncssh.SFTPNoConnection) as exc:
                await self.executor.close(channel.connection)
                channel = None
                raise ListingUnavailable from exc
            except asyncssh.SFTPError as exc:
                raise ListingUnavailable from exc
            finally:
                if channel:
                    self.park(server_id, jump_id, generation, channel)

    def park(self, server_id, jump_id, generation, channel):
        if generation != (self.generations[server_id], self.generations[jump_id]):
            channel.connection.close()
            if hasattr(channel.connection, '_surfacekit_tunnel'):
                channel.connection._surfacekit_tunnel.close()
            return
        channel.timeout = asyncio.get_running_loop().call_later(30, self.expire, server_id)
        self.idle[server_id] = channel


async def canonical(sftp, path):
    if str(path).startswith('~'):
        if path.parts[0] != '~':
            raise ListingUnavailable
        path = PurePosixPath(await sftp.realpath('.')).joinpath(*path.parts[1:])
    resolved = PurePosixPath(await sftp.realpath(str(path)))
    files.check_credential_directory(resolved)
    return resolved


async def scoped(sftp, root, path):
    target = await canonical(sftp, root / path if not str(path).startswith('~') else path)
    if not target.is_relative_to(root):
        raise ValueError('Path outside this project')
    files.check_public_parts(target.parts)
    return target


async def project_paths(sftp, root):
    try:
        config = await scoped(sftp, root, PurePosixPath('workflow.toml'))
        async with sftp.open(str(config), 'rb') as handle:
            data = await handle.read(262145)
        if len(data) > 262144:
            raise ListingUnavailable
        directories = tomllib.loads(data.decode('utf-8')).get('directories', {})
    except asyncssh.SFTPNoSuchFile:
        directories = {}
    return configured_remote_paths(root, await sftp.realpath('.'), directories)


async def editor_target(project, sftp, source, path):
    if source in {'project', 'surfacekit', 'home'}:
        root = await canonical(sftp, PurePosixPath(bulk_sources.remote_location(project, source)['root']))
    else:
        base = await canonical(sftp, PurePosixPath(project['root']))
        known_paths = await project_paths(sftp, base)
        choices = bulk_sources.source_options(known_paths, project.get('reference_roots', []))
        choices.append({'id':'slabs', 'path':str(known_paths[3] / 'surface')})
        option, _ = bulk_sources.browse_root(choices, source, path, None, PurePosixPath)
        root = await canonical(sftp, PurePosixPath(option['path']))
    return await scoped(sftp, root, PurePosixPath(path))


async def editor_snapshot(project, sessions, source, path):
    """Read an entire structure in the directory browser's existing SSH session."""
    async with sessions.session(project) as sftp:
        target = await editor_target(project, sftp, source, path)
        async with sftp.open(str(target), 'rb') as handle:
            before = await handle.stat()
            if before.type != asyncssh.FILEXFER_TYPE_REGULAR or before.size is None or before.mtime is None:
                raise ListingUnavailable
            if before.size > files.EDITOR_MAX_BYTES:
                raise ValueError('结构编辑文件上限为16 MiB')
            data = await handle.read(files.EDITOR_MAX_BYTES + 1)
            after = await handle.stat()
        if len(data) != before.size or (before.size, before.mtime, before.mtime_ns) != (after.size, after.mtime, after.mtime_ns):
            raise ValueError('源文件读取期间发生变化，请重新打开')
        return data


async def select_surface_file(project, executor, sessions, source, path):
    if project.get('server_id'):
        try:
            async with sessions.session(project) as sftp:
                try:
                    target = await editor_target(project, sftp, source, path)
                    if (await sftp.stat(str(target))).type == asyncssh.FILEXFER_TYPE_REGULAR:
                        return {'path': str(target)}
                except (asyncssh.SFTPNoSuchFile, asyncssh.SFTPNoSuchPath):
                    pass
                raise ValueError('找不到该结构文件。请检查文件名和目录。')
        except ListingUnavailable:
            pass
    origin = await bulk_sources.preview_location(project, executor, source)
    await executor.call(origin, 'editor_read', path=path)
    return {'path': path}


async def read_task_json(sftp, root, task_id, name):
    tasks.validate_task_id(task_id)
    path = root / '.surfacekit-web' / 'tasks' / task_id / name
    if await sftp.realpath(str(path)) != str(path):
        raise ValueError('任务记录应位于当前项目内。')
    attrs = await sftp.lstat(str(path))
    limit = 2 * 1024 * 1024
    if attrs.type != asyncssh.FILEXFER_TYPE_REGULAR or attrs.size is None or attrs.size > limit:
        raise ListingUnavailable
    async with sftp.open(str(path), 'rb') as handle:
        raw = await handle.read(limit + 1)
    if len(raw) > limit:
        raise ListingUnavailable
    value = json.loads(raw)
    if not isinstance(value, dict):
        raise ListingUnavailable
    return value


async def bulk_cell_snapshot(project, executor, sessions, task, record, basis):
    name = tasks.bulk_cell_filename(record,basis)
    if project.get('server_id'):
        try:
            async with sessions.session(project) as sftp:
                root = await canonical(sftp, PurePosixPath(project['root']))
                state = await read_task_json(sftp, root, task, 'status.json')
                if state.get('operation')!='bulk_analyze' or state.get('status')!='succeeded':
                    raise ValueError('请选择已完成的晶格分析')
                try:
                    return {'available': True, 'structure': await read_task_json(sftp, root, task, name)}
                except asyncssh.SFTPNoSuchFile:
                    return {'available': False}
        except ListingUnavailable:
            pass
    return await executor.call(project, 'task_bulk_cell', id=task, record=record, basis=basis)


async def directory_listing(sftp, root, path, offset):
    target = await scoped(sftp, root, PurePosixPath(path))
    entries = []
    symlinks = []
    async for row in sftp.scandir(str(target)):
        if row.filename in ('.','..'):
            continue
        child = target / row.filename
        if row.attrs.type == asyncssh.FILEXFER_TYPE_SYMLINK:
            symlinks.append(child)
            continue
        add_entry(entries, root, child, row.attrs)
    # A directory full of links is cheaper to resolve on the server.
    if len(symlinks) > 8:
        raise ListingUnavailable
    for child in symlinks:
        try:
            resolved = await scoped(sftp, root, child)
            add_entry(entries, root, resolved, await sftp.stat(str(resolved)))
        except (ValueError, asyncssh.SFTPError):
            continue
    entries.sort(key=lambda row: (not row['directory'], row['name'].lower()))
    return {'path': str(target), 'relative': str(target.relative_to(root)),
            'entries': entries[offset:offset + 150], 'total': len(entries)}


def add_entry(entries, root, path, attrs):
    relative = path.relative_to(root)
    try:
        files.check_credential_directory(path)
        files.check_public_parts(relative.parts)
    except ValueError:
        return
    if attrs.size is None or attrs.mtime is None or attrs.type == asyncssh.FILEXFER_TYPE_UNKNOWN:
        raise ListingUnavailable
    entries.append({'name': path.name, 'path': str(relative),
                    'directory': attrs.type == asyncssh.FILEXFER_TYPE_DIRECTORY,
                    'size': attrs.size, 'modified': attrs.mtime + (attrs.mtime_ns or 0) / 1e9})


async def project_listing(project, executor, sessions, path, offset):
    if project.get('server_id'):
        try:
            async with sessions.session(project) as sftp:
                root = await canonical(sftp, PurePosixPath(project['root']))
                return await directory_listing(sftp, root, path, offset)
        except ListingUnavailable:
            pass
    return await executor.call(project, 'list', path=path, offset=offset)


async def bulk_listing(project, executor, sessions, source, path, offset, include_sources, recent):
    if project.get('server_id'):
        try:
            async with sessions.session(project) as sftp:
                root = await canonical(sftp, PurePosixPath(project['root']))
                roots = bulk_sources.source_options(await project_paths(sftp, root),
                                                   project.get('reference_roots', []), remote=True)
                option, path = bulk_sources.browse_root(roots, source, path, recent, PurePosixPath)
                try:
                    selected = await canonical(sftp, PurePosixPath(option['path']))
                    page = await directory_listing(sftp, selected, path, offset)
                except (asyncssh.SFTPNoSuchFile, asyncssh.SFTPNoSuchPath, asyncssh.SFTPNotADirectory):
                    if not include_sources:
                        raise
                    return {'source': option['id'], 'sources': roots, 'listing_error': '该目录不存在，请切换来源目录。'}
                result = bulk_sources.browse_result({**option, 'path': str(selected)}, page, offset, PurePosixPath)
                return {**result, 'sources': roots} if include_sources else result
        except ListingUnavailable:
            pass
    return await bulk_sources.listing(project, executor, source, path, offset, include_sources, recent)
