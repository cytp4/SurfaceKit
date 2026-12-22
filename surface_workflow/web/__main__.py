from __future__ import annotations
import argparse
import os
from pathlib import Path
import webbrowser
import threading
import time
from .app import create_app


def main(argv=None):
    p=argparse.ArgumentParser(description='SurfaceKit local-first web workbench')
    p.add_argument('--state-dir',default=str(Path.cwd()/'.surfacekit-web'))
    p.add_argument('--host',default='127.0.0.1');p.add_argument('--port',type=int,default=8765)
    p.add_argument('--public-host',help='Explicit trusted hostname for an authenticated reverse proxy')
    p.add_argument('--no-browser',action='store_true')
    args=p.parse_args(argv)
    token=os.getenv('SURFACEKIT_WEB_TOKEN')
    if args.host not in ('127.0.0.1','localhost','::1') and (not token or not args.public_host):
        p.error('Non-loopback deployment requires SURFACEKIT_WEB_TOKEN and --public-host; use an HTTPS reverse proxy')
    app=create_app(args.state_dir,token,args.public_host)
    url=f'http://127.0.0.1:{args.port}/#token={app.state.token}'
    print('SurfaceKit Web local access URL (keep private): '+url,flush=True)
    if not args.no_browser:
        def open_when_ready():
            import urllib.request
            for _ in range(60):
                try:
                    opener=urllib.request.build_opener(urllib.request.ProxyHandler({}))
                    with opener.open(f'http://127.0.0.1:{args.port}/api/health',timeout=1):pass
                    webbrowser.open(url);return
                except OSError:time.sleep(.25)
        threading.Thread(target=open_when_ready,daemon=True).start()
    import uvicorn
    uvicorn.run(app,host=args.host,port=args.port,log_level='warning')


if __name__=='__main__':main()
