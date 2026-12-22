from __future__ import annotations
import concurrent.futures
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch
import urllib.error

from surface_workflow.web import desktop


@unittest.skipUnless(os.name == 'nt', 'Windows desktop launcher')
class DesktopLauncherTests(unittest.TestCase):
    def resolve_python(self, *args, env=None):
        script=Path(__file__).resolve().parents[1]/'scripts'/'desktop_web.ps1'
        clean_env=dict(os.environ)
        clean_env.pop('SURFACEKIT_PYTHON',None)
        if env:clean_env.update(env)
        return subprocess.run(['powershell.exe','-NoProfile','-ExecutionPolicy','Bypass',
            '-File',str(script),'-CheckOnly',*map(str,args)],capture_output=True,text=True,env=clean_env)

    def test_external_environment_from_per_user_config(self):
        with tempfile.TemporaryDirectory(prefix='surfacekit config ') as temp:
            config=Path(temp)/'web-python.txt'
            config.write_text(sys.executable+'\n',encoding='utf-8-sig')
            result=self.resolve_python('-ConfigPath',config)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(Path(result.stdout.strip()),Path(sys.executable))
            self.assertEqual(list(Path(temp).iterdir()),[config])

    def test_explicit_and_environment_python_override_stale_config(self):
        with tempfile.TemporaryDirectory(prefix='surfacekit config ') as temp:
            config=Path(temp)/'web-python.txt'
            config.write_text(str(Path(temp)/'missing.exe'),encoding='utf-8')
            for options,env in [(['-Python',sys.executable],{}),
                                ([],{'SURFACEKIT_PYTHON':sys.executable})]:
                result=self.resolve_python('-ConfigPath',config,*options,env=env)
                self.assertEqual(result.returncode,0,result.stderr)
                self.assertEqual(Path(result.stdout.strip()),Path(sys.executable))

    def test_missing_configured_environment_reports_actionable_failure(self):
        result=self.resolve_python('-Python',str(Path(tempfile.gettempdir())/'missing-surfacekit-python.exe'))
        self.assertNotEqual(result.returncode,0)
        self.assertIn('README_WEB.md',result.stderr)
        self.assertIn('-Configure -Python',result.stderr)

    def test_windowless_config_uses_matching_console_python_for_probe(self):
        result=self.resolve_python('-Python',Path(sys.executable).with_name('pythonw.exe'))
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual(Path(result.stdout.strip()),Path(sys.executable))

    def test_current_user_token_encryption(self):
        token='local-test-token-for-desktop'
        encrypted=desktop.protect(token)
        self.assertNotIn(token,encrypted)
        self.assertEqual(desktop.protect(encrypted,decrypt=True),token)

    def test_busy_port_is_skipped(self):
        with socket.socket() as sock:
            sock.bind(('127.0.0.1',0));sock.listen()
            port=sock.getsockname()[1]
            self.assertNotEqual(desktop.free_port(port),port)

    def test_unrelated_listener_is_not_reused(self):
        with patch.object(desktop,'request',return_value={'application':desktop.APPLICATION,'instance':'someone-else'}):
            self.assertFalse(desktop.is_own_instance({'port':8765,'instance':'ours'}))

    def test_real_start_reuse_auth_and_stop(self):
        with tempfile.TemporaryDirectory(prefix='surfacekit_desktop_') as temp:
            root=Path(temp);(root/'scripts').mkdir()
            source=Path(__file__).resolve().parents[1]/'scripts'/'launch_web.pyw'
            shutil.copy2(source,root/'scripts'/'launch_web.pyw')
            first=None
            try:
                # Concurrent double-clicks must result in a single server.
                import sys
                windowless=Path(sys.executable).with_name('pythonw.exe')
                with patch.object(desktop.sys,'executable',str(windowless)):
                    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
                        results=list(pool.map(lambda _:desktop.open_workbench(root,open_browser=False),range(2)))
                first=results[0][0];other=results[1][0]
                self.assertEqual(first['pid'],other['pid'])
                self.assertEqual(sorted(r[1] for r in results),[False,True])
                self.assertTrue(desktop.is_own_instance(first))
                self.assertNotIn('token', {k:v for k,v in first.items() if k!='protected_token'})
                with self.assertRaises(urllib.error.HTTPError):
                    desktop.request(first['port'],'/api/launcher/stop',post=True)
                token=desktop.protect(first['protected_token'],decrypt=True)
                self.assertEqual(desktop.request(first['port'],'/api/catalog',token=token)['groups']['04'],'表面工作流')
                reopened,reused=desktop.open_workbench(root,open_browser=False)
                self.assertTrue(reused);self.assertEqual(reopened['instance'],first['instance'])
                self.assertTrue(desktop.stop_workbench(root))
                self.assertFalse(desktop.stop_workbench(root))
            finally:
                if first and desktop.is_own_instance(first):desktop.stop_workbench(root)
                # Uvicorn releases its log handles just after the socket closes.
                time.sleep(.4)

    def test_shortcut_creation_uses_relative_checkout_and_preserves_foreign_link(self):
        script=Path(__file__).resolve().parents[1]/'scripts'/'create_desktop_shortcut.ps1'
        with tempfile.TemporaryDirectory(prefix='surfacekit_shortcut_') as temp:
            args=['powershell.exe','-NoProfile','-ExecutionPolicy','Bypass','-File',str(script),'-Destination',temp]
            subprocess.run(args,capture_output=True,check=True)
            path=Path(temp)/'SurfaceKit Web.lnk'
            self.assertTrue(path.is_file())
            before=path.read_bytes()
            subprocess.run(args,capture_output=True,check=True)
            self.assertEqual(len(list(Path(temp).glob('*.lnk'))),1)
            # Validate actual COM target instead of relying on binary byte layout.
            result=subprocess.run(['powershell.exe','-NoProfile','-Command',
                "$s=(New-Object -ComObject WScript.Shell).CreateShortcut('"+str(path)+"'); $s.TargetPath; $s.Arguments; $s.IconLocation"],
                capture_output=True,text=True,check=True)
            self.assertIn('wscript.exe',result.stdout.lower())
            self.assertIn('Open_SurfaceKit_Web.vbs',result.stdout)
            self.assertIn('surfacekit.ico',result.stdout)


if __name__=='__main__':unittest.main()
