"""Windowless Windows launcher with authenticated, instance-checked reuse.

The saved token is DPAPI-encrypted on Windows. The launcher never kills a PID;
shutdown targets an authenticated endpoint on its own verified instance.
"""
from __future__ import annotations

import argparse
import base64
from contextlib import contextmanager
import ctypes
import hmac
import json
import os
from pathlib import Path
import secrets
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.request
import webbrowser


APPLICATION = 'surfacekit.web.desktop'


def protect(value: str, decrypt: bool = False) -> str:
    """Protect the launch credential for the current Windows logon user."""
    if os.name != 'nt':
        raise RuntimeError('The desktop launcher requires Windows; use python -m surface_workflow.web on Linux/macOS.')
    from ctypes import wintypes
    class Blob(ctypes.Structure):
        _fields_ = [('size', wintypes.DWORD), ('data', ctypes.POINTER(ctypes.c_ubyte))]
    raw = base64.b64decode(value) if decrypt else value.encode('utf-8')
    buffer = (ctypes.c_ubyte * len(raw)).from_buffer_copy(raw)
    incoming = Blob(len(raw), buffer)
    outgoing = Blob()
    crypt = ctypes.windll.crypt32
    function = crypt.CryptUnprotectData if decrypt else crypt.CryptProtectData
    # CRYPTPROTECT_UI_FORBIDDEN: no OS credential prompt during a click launch.
    if not function(ctypes.byref(incoming), None, None, None, None, 1, ctypes.byref(outgoing)):
        raise ctypes.WinError()
    try:
        result = ctypes.string_at(outgoing.data, outgoing.size)
    finally:
        local_free = ctypes.windll.kernel32.LocalFree
        local_free.argtypes = [ctypes.c_void_p]
        local_free.restype = ctypes.c_void_p
        local_free(ctypes.cast(outgoing.data, ctypes.c_void_p))
    return result.decode('utf-8') if decrypt else base64.b64encode(result).decode('ascii')


def request(port: int, path: str, *, token: str | None = None, post: bool = False):
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    headers = {'Authorization': 'Bearer ' + token} if token else {}
    if post: headers['Content-Type'] = 'application/json'
    req = urllib.request.Request(f'http://127.0.0.1:{port}{path}',
        data=b'{}' if post else None, headers=headers)
    with opener.open(req, timeout=1.5) as response:
        return json.load(response)


def is_own_instance(state: dict) -> bool:
    try:
        identity = request(int(state['port']), '/surfacekit-launcher-identity')
        return (isinstance(identity, dict) and identity.get('application') == APPLICATION
                and hmac.compare_digest(str(identity.get('instance', '')), str(state['instance'])))
    except (OSError, ValueError, KeyError, TypeError):
        return False


def free_port(start: int = 8765) -> int:
    for port in range(start, start + 30):
        with socket.socket() as sock:
            if os.name == 'nt': sock.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
            try: sock.bind(('127.0.0.1', port))
            except OSError: continue
            return port
    raise RuntimeError('No free local port in 8765–8794; close unused local services and retry.')


@contextmanager
def launch_lock(directory: Path):
    """Serialize simultaneous double-clicks, including while dependencies load."""
    import msvcrt
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / 'launcher.lock').open('a+b') as handle:
        if handle.seek(0, os.SEEK_END) == 0:
            handle.write(b'0'); handle.flush()
        started = time.monotonic()
        while True:
            handle.seek(0)
            try:
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
                break
            except OSError:
                if time.monotonic() - started > 55: raise RuntimeError('Another launcher is still starting. Please retry shortly.')
                time.sleep(.2)
        try: yield
        finally:
            handle.seek(0); msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)


def read_state(directory: Path) -> dict | None:
    try:
        return json.loads((directory / 'launcher.json').read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return None


def save_state(directory: Path, state: dict):
    temporary = directory / 'launcher.json.tmp'
    temporary.write_text(json.dumps(state, indent=2), encoding='utf-8')
    os.replace(temporary, directory / 'launcher.json')


def open_workbench(root: Path, *, open_browser=True) -> tuple[dict, bool]:
    directory = root / '.surfacekit-web'
    with launch_lock(directory):
        state = read_state(directory)
        reused = bool(state and is_own_instance(state))
        if not reused:
            # Detect a missing optional installation before starting silently.
            import importlib.util
            missing = [m for m in ('fastapi', 'uvicorn', 'pydantic', 'asyncssh') if importlib.util.find_spec(m) is None]
            if missing:
                raise RuntimeError('网页依赖尚未安装：' + ', '.join(missing) + '\n请按 README_WEB.md 完成一次安装，再双击打开。')
            state = {'application': APPLICATION, 'instance': secrets.token_hex(24),
                     'port': free_port(), 'protected_token': protect(secrets.token_urlsafe(32))}
            save_state(directory, state)
            script = root / 'scripts' / 'launch_web.pyw'
            env = dict(os.environ, MPLBACKEND='Agg',
                PYTHONPATH=str(Path(__file__).resolve().parents[2]) + os.pathsep + os.environ.get('PYTHONPATH', ''))
            with (directory / 'launcher.log').open('ab') as log:
                child = subprocess.Popen([sys.executable, '-B', str(script), '--service', '--root', str(root)], cwd=root,
                    stdin=subprocess.DEVNULL, stdout=log, stderr=log, env=env,
                    creationflags=subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW)
            state['pid'] = child.pid
            import threading
            threading.Thread(target=child.wait, daemon=True).start()
            save_state(directory, state)
            started = time.monotonic()
            while not is_own_instance(state):
                if child.poll() is not None:
                    raise RuntimeError('网页服务启动失败。请查看 ' + str(directory / 'launcher.log'))
                if time.monotonic() - started > 45:
                    raise RuntimeError('网页仍在启动，请稍后再次双击。日志：' + str(directory / 'launcher.log'))
                time.sleep(.2)
        token = protect(state['protected_token'], decrypt=True)
        if open_browser:
            if not webbrowser.open(f"http://127.0.0.1:{state['port']}/#token={token}"):
                raise RuntimeError('服务已启动，但未能打开默认浏览器。请检查Windows默认浏览器设置。')
        return state, reused


def stop_workbench(root: Path) -> bool:
    with launch_lock(root / '.surfacekit-web'):
        state = read_state(root / '.surfacekit-web')
        if not state or not is_own_instance(state): return False
        token = protect(state['protected_token'], decrypt=True)
        request(state['port'], '/api/launcher/stop', token=token, post=True)
        for _ in range(60):
            if not is_own_instance(state): return True
            time.sleep(.1)
        raise RuntimeError('服务正在退出，请稍候。后台科学任务仍独立运行。')


def serve(root: Path):
    from starlette.responses import JSONResponse
    from starlette.routing import Route
    from .app import create_app
    import uvicorn
    state = read_state(root / '.surfacekit-web')
    if not state: raise RuntimeError('Missing launcher state')
    token = protect(state['protected_token'], decrypt=True)
    app = create_app(root / '.surfacekit-web', token, desktop_local=True)
    server = uvicorn.Server(uvicorn.Config(app, host='127.0.0.1', port=state['port'],
                                         log_level='warning', access_log=False))
    async def identity(request):
        return JSONResponse({'application': APPLICATION, 'instance': state['instance']})
    async def stop(request):
        server.should_exit = True
        return JSONResponse({'stopping': True})
    # Insert before the static root mount. Existing Host/Origin/token middleware
    # protects the stop route; identity exposes only the non-secret instance id.
    app.router.routes[:0] = [Route('/surfacekit-launcher-identity', identity),
                            Route('/api/launcher/stop', stop, methods=['POST'])]
    server.run()


def notify(text: str, error=False):
    if os.name == 'nt': ctypes.windll.user32.MessageBoxW(None, text, 'SurfaceKit Web', 0x10 if error else 0x40)
    else: print(text)


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument('--service', action='store_true')
    parser.add_argument('--stop', action='store_true')
    parser.add_argument('--root', type=Path)
    args = parser.parse_args(argv)
    root = (args.root or Path(__file__).resolve().parents[2]).resolve()
    try:
        if args.service: serve(root)
        elif args.stop:
            stopped = stop_workbench(root)
            notify('本地网页服务已关闭。独立科学任务和已提交的VASP任务不受影响。' if stopped else '当前没有由双击入口启动的本地服务。')
        else: open_workbench(root)
    except Exception as exc:
        directory = root / '.surfacekit-web'
        directory.mkdir(parents=True, exist_ok=True)
        with (directory / 'launcher.log').open('a', encoding='utf-8') as log:
            log.write(time.strftime('%Y-%m-%d %H:%M:%S') + ' ' + str(exc) + '\n')
        if args.service: raise
        notify(str(exc), error=True)


if __name__ == '__main__': main()
