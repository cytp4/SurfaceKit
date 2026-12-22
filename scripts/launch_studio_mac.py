"""Open a local browser only once this process has reserved the service port."""

import json
import socket
import threading
import webbrowser
from urllib.error import URLError
from urllib.request import ProxyHandler, build_opener
from time import sleep

import uvicorn

from surface_workflow.web.app import create_app


def main():
    host, port = '127.0.0.1', 8765
    origin = f'http://{host}:{port}/'
    with socket.socket() as sock:
        sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        for port in (8765, 8766, 8767, 8768, 8769, 8770, 8771, 8772, 8773, 8774, 8775, 8776, 8777):
            hostname = 'localhost' if port == 8766 else host
            origin = f'http://{hostname}:{port}/'
            try:
                sock.bind((host, port))
                sock.listen()
                break
            except OSError:
                # Do not stop older gateways. They may own unsaved editor sessions.
                try:
                    with build_opener(ProxyHandler({})).open(origin + 'api/health', timeout=1) as reply:
                        old = json.load(reply)
                except (OSError, URLError, ValueError):
                    old = {}
                if (
                    not isinstance(old, dict)
                    or old.get('mode') != 'local_gateway'
                    or old.get('studio_version')
                    not in ('0.2.1', '0.2.2', '0.2.3', '0.2.4', '0.2.7', '0.2.10', '0.2.11', '0.2.12', '0.2.13', '0.2.14', '0.2.15', '0.2.16', '0.2.17', '0.2.18', '0.2.19', '0.2.20')
                ):
                    print(f'端口 {port} 已占用。如果工作台正在运行，请在原浏览器打开 {origin}')
                    return
        else:
            print('没有可用的工作台端口。请先保存旧窗口的编辑，再关闭不需要的服务。')
            return
        if port != 8765:
            print('已保留旧版本，请先在原窗口保存未完成的结构。新版将另外打开。')
        # Loopback cookies share a host across ports. Keep pre-upgrade sessions usable.
        app = create_app(session_cookie=f'surfacekit_session_{port}')
        url = origin + '#token=' + app.state.token

        def open_when_ready():
            opener = build_opener(ProxyHandler({}))
            for _ in range(40):
                try:
                    with opener.open(origin + 'api/health', timeout=1):
                        pass
                except (OSError, URLError):
                    sleep(0.25)
                    continue
                print('已启动。请保留本窗口，按 Control + C 可停止服务。')
                print('本机访问链接含临时令牌，请勿分享。', url, flush=True)
                webbrowser.open(url)
                return

        threading.Thread(target=open_when_ready, daemon=True).start()
        uvicorn.Server(uvicorn.Config(app, host=host, port=port, log_level='warning')).run(sockets=[sock])


if __name__ == '__main__':
    main()
