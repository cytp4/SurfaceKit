from __future__ import annotations
import asyncio
from collections import defaultdict
import json
from pathlib import Path, PurePosixPath
import re
import shlex
import socket
import errno
from . import bridge
from .storage import server_endpoint


def private_key_path(value):
    path = Path(value.strip().strip('"')).expanduser()
    if not path.is_absolute() or not path.is_file():
        raise ValueError('请填写本机可读取的 SSH 私钥文件绝对路径，例如 C:\\Users\\你\\.ssh\\id_ed25519。')
    if path.suffix.lower() == '.pub':
        raise ValueError('请选择私钥文件，扩展名 .pub 的文件是公钥。')
    return str(path)


def ssh_error(exc, *, host=None, port=None):
    import asyncssh
    target = f'服务器 {host} 的 SSH 端口 {port}：' if host else ''
    if isinstance(exc, asyncssh.HostKeyNotVerifiable):
        return '服务器主机密钥与已确认的指纹不符。请向管理员核对后重新添加连接。'
    if isinstance(exc, asyncssh.PermissionDenied):
        return 'SSH 身份验证失败。请检查用户名、密码或私钥，并确认服务器允许所选登录方式。'
    if isinstance(exc, (asyncssh.KeyImportError, asyncssh.KeyEncryptionError)):
        return '无法读取 SSH 私钥。请检查文件格式和私钥口令。'
    if isinstance(exc, TimeoutError):
        return target + '网络连接超时，尚未完成 SSH 登录。请核对 SSH 端口及当前 VPN/网络是否与平时登录时一致。'
    if isinstance(exc, socket.gaierror):
        return target + '服务器地址解析失败。请检查主机名和当前网络/VPN 的 DNS 设置。'
    if isinstance(exc, ConnectionRefusedError) or (
        isinstance(exc, OSError) and (
            exc.errno in (errno.ECONNREFUSED, 10061, 1225) or getattr(exc, 'winerror', None) in (10061, 1225)
        )
    ):
        return target + ('网络连接被拒绝，尚未开始用户名和密码验证。'
                         '请核对平时 SSH 软件实际使用的端口（默认 22），并确认 SSH 服务已开启、当前网络允许访问。')
    if isinstance(exc, OSError):
        return target + f'SSH 网络连接失败。请检查地址、端口、网络或跳板设置。系统信息：{exc}'
    return target + f'SSH 握手或连接失败：{exc}'


class BridgeUnavailableError(ValueError):
    """The SSH channel did not return a usable bridge response."""


class MissingRuntimeError(BridgeUnavailableError):
    """The requested Python is missing or cannot import SurfaceKit."""


async def run_bridge(connection, python, request):
    command = shlex.quote(python) + ' -B -m surface_workflow.web.bridge'
    try:
        result = await connection.run(command, input=json.dumps(request), check=False, timeout=90)
    except TimeoutError as exc:
        raise BridgeUnavailableError(f'SSH 已登录，但远程 SurfaceKit 调用超时。使用的启动路径为 {python}。') from exc
    try:
        response = json.loads(result.stdout)
    except ValueError:
        response = None
    if isinstance(response, dict):
        if response.get('ok') is False:
            raise ValueError(response.get('error', '远程 SurfaceKit 操作失败'))
        if response.get('ok') is True and 'result' in response:
            return response['result']

    diagnostic = result.stderr or result.stdout or ''
    missing = re.search(r"""No module named ['"]?([\w.]+)""", diagnostic)
    if missing and missing[1] in ('surface_workflow', 'surface_workflow.web', 'surface_workflow.web.bridge'):
        reason = '所选 Python 找不到 SurfaceKit 的远程工作模块 surface_workflow.web.bridge。'
    elif missing:
        reason = f'所选运行环境缺少 Python 模块 {missing[1]}。'
    elif result.exit_status in (126, 127):
        reason = '找不到该启动文件，或该文件没有执行权限。'
    else:
        reason = '远程启动程序未返回有效的 SurfaceKit 响应。'
    error = MissingRuntimeError if missing or result.exit_status in (126, 127) else BridgeUnavailableError
    raise error(
        f'SSH 已登录，但 SurfaceKit 启动失败。{reason}当前路径为 {python}。'
        '请在「运行环境」中选择已安装的启动脚本，或点击「安装或修复」。'
    )


class Executor:
    def __init__(self, store, secrets):
        self.store = store
        self.secrets = secrets
        self._login_locks = defaultdict(asyncio.Lock)
        self._resumed_profiles = {}

    def credentials_saved(self, profile):
        # Keep old aliases with stale credentials paused after an explicit edit.
        resumed = self._resumed_profiles.get(server_endpoint(profile))
        if resumed is not None:
            resumed.add(profile['id'])

    async def connect(self, profile):
        import asyncssh
        endpoint = server_endpoint(profile)
        name = profile.get('name') or profile['host']
        # Concurrent tabs and refresh timers must not all try a rejected login.
        # Serialize the handshake only. Commands run outside this lock.
        async with self._login_locks[endpoint]:
            resumed = self._resumed_profiles.get(endpoint)
            if resumed is not None and profile['id'] not in resumed:
                raise ValueError(f"已暂停「{name}」的 SSH 登录，请核对并保存「登录设置」。")
            try:
                return await self._connect(profile)
            except asyncssh.PermissionDenied as exc:
                self._resumed_profiles[endpoint] = set()
                raise ValueError(
                    f"「{name}」SSH 身份验证失败，已暂停登录以免锁定账号。请核对并保存「登录设置」。"
                ) from exc

    async def _connect(self,profile):
        import asyncssh
        if not profile.get('host_key'):raise ValueError('Verify and pin the SSH host key first')
        options=dict(host=profile['host'],port=profile.get('port',22),username=profile['username'],
                     known_hosts=([asyncssh.import_public_key(profile['host_key'])],[],[]),
                     login_timeout=20,connect_timeout=15,
                     password=self.secrets.get('ssh:'+profile['id']),
                     passphrase=self.secrets.get('ssh-passphrase:'+profile['id']))
        mode = profile.get('auth_mode', 'auto')
        if mode == 'password':
            if not options['password']:
                raise ValueError('缺少 SSH 密码，请先在「登录设置」中填写并保存。')
            options.update(client_keys=None, agent_path=None, preferred_auth=['keyboard-interactive', 'password'])
        elif mode == 'key':
            options.update(client_keys=[private_key_path(profile['key_path'])], agent_path=None,
                           password=None, preferred_auth=['publickey'])
        elif profile.get('key_path'):
            options['client_keys'] = [profile['key_path']]
        if profile.get('jump_id'):
            jump=self.store.get('server',profile['jump_id'])
            if jump.get('jump_id'):raise ValueError('At most one jump host is supported')
            tunnel=await self.connect(jump)
            try:connection=await asyncssh.connect(**options,tunnel=tunnel)
            except BaseException:
                tunnel.close()
                await tunnel.wait_closed()
                raise
            connection._surfacekit_tunnel=tunnel
            return connection
        return await asyncssh.connect(**options)

    async def scan_host(self, host, port=22, jump_id=None):
        if not jump_id:
            return await scan_host(host, port)
        import asyncssh
        jump = self.store.get('server', jump_id)
        if jump.get('jump_id'):
            raise ValueError('当前支持一级跳板，请选择直接连接的跳板服务器。')
        try:
            tunnel = await self.connect(jump)
        except (asyncssh.Error, OSError, ValueError) as exc:
            detail = str(exc) if isinstance(exc, ValueError) else ssh_error(exc, host=jump['host'], port=jump.get('port', 22))
            raise ValueError(f'无法登录跳板服务器 {jump["name"]}。{detail}') from exc
        try:
            return await scan_host(host, port, tunnel=tunnel)
        finally:
            tunnel.close()
            await tunnel.wait_closed()

    async def call(self,project,action,**arguments):
        request={'root':project['root'],'action':action,'arguments':arguments}
        if not project.get('server_id'):return await asyncio.to_thread(bridge.dispatch,request)
        profile = self.store.get('server', project['server_id'])
        return await self.call_remote(profile, request)

    async def call_remote(self, profile, request):
        connection = await self.connect(profile)
        try:
            return await run_bridge(connection, profile.get('python', 'python3'), request)
        finally:
            await self.close(connection)

    async def installed_runtimes(self, profile):
        """List this account's managed launch scripts via SFTP, without running them."""
        import asyncssh

        connection = await self.connect(profile)
        try:
            async with connection.start_sftp_client() as sftp:
                home = PurePosixPath(await sftp.realpath('.'))
                directory = home / '.local/share/surfacekit-web/runtime'
                try:
                    entries = await sftp.readdir(str(directory))
                except asyncssh.SFTPNoSuchFile:
                    return []
                releases = sorted((entry for entry in entries if re.fullmatch('[0-9a-f]{16}', entry.filename)),
                                  key=lambda entry: (entry.attrs.mtime or 0, entry.filename), reverse=True)
                candidates = []
                for entry in releases:
                    path = str(directory / entry.filename / 'python')
                    try:
                        info = await sftp.lstat(path)
                    except asyncssh.SFTPNoSuchFile:
                        continue
                    if (info.type == asyncssh.FILEXFER_TYPE_REGULAR and (info.permissions or 0) & 0o100
                            and not info.permissions & 0o022):
                        candidates.append({'python': path, 'runtime_id': entry.filename})
                        if len(candidates) == 20:
                            break
                return candidates
        finally:
            await self.close(connection)

    @staticmethod
    async def close(conn):
        conn.close()
        try:
            await conn.wait_closed()
        finally:
            if hasattr(conn, '_surfacekit_tunnel'):
                conn._surfacekit_tunnel.close()
                await conn._surfacekit_tunnel.wait_closed()


async def scan_host(host,port=22,*,tunnel=None):
    import asyncssh
    key=await asyncio.wait_for(asyncssh.get_server_host_key(host,port,tunnel=tunnel),20)
    if key is None:raise ValueError('服务器未返回 SSH 主机公钥，请检查 SSH 端口及连接路径。')
    return {'host_key':key.export_public_key().decode().strip(),'fingerprint':key.get_fingerprint(),
            'algorithm':key.get_algorithm(),
            'note':'Compare this fingerprint with the administrator or an existing trusted SSH connection before saving.'}
