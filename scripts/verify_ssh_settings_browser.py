"""Exercise SSH setup in Edge against disposable local HTTP and SSH servers."""
from __future__ import annotations

import asyncio
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import asyncssh
import uvicorn

from surface_workflow.web.app import create_app


BROWSER_CHECK = r"""
const {spawn}=require('node:child_process');
const fs=require('node:fs/promises'),os=require('node:os'),path=require('node:path');
const fixture=JSON.parse(process.env.SURFACEKIT_SSH_TEST);
const pause=ms=>new Promise(resolve=>setTimeout(resolve,ms));
(async()=>{
 const profile=await fs.mkdtemp(path.join(os.tmpdir(),'surfacekit-ssh-browser-'));
 const edge=spawn('C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',
   ['--headless=new','--remote-debugging-port=0','--no-first-run','--disable-gpu',
    '--no-proxy-server','--user-data-dir='+profile,'about:blank'],
   {windowsHide:true,stdio:'ignore'});
 let ws;
 try{
  let port;
  for(let i=0;i<80&&!port;i++){
   try{port=(await fs.readFile(path.join(profile,'DevToolsActivePort'),'utf8')).split(/\r?\n/)[0]}
   catch{await pause(100)}
  }
  const pages=await(await fetch('http://127.0.0.1:'+port+'/json/list')).json();
  ws=new WebSocket(pages.find(page=>page.type==='page').webSocketDebuggerUrl);
  await new Promise((resolve,reject)=>{ws.onopen=resolve;ws.onerror=reject});
  let serial=0;const pending=new Map();
  ws.onmessage=event=>{
   const reply=JSON.parse(event.data);
   if(pending.has(reply.id)){pending.get(reply.id)(reply.result);pending.delete(reply.id)}
  };
  const command=(method,params)=>new Promise(resolve=>{
   const id=++serial;pending.set(id,resolve);ws.send(JSON.stringify({id,method,params}));
  });
  const evaluate=async expression=>(await command('Runtime.evaluate',
   {expression,returnByValue:true}))?.result?.value;
  const until=async(expression,label)=>{
   for(let i=0;i<120;i++){if(await evaluate(expression))return;await pause(100)}
   const errors=await evaluate("[...document.querySelectorAll('.ant-alert-message,.ant-form-item-explain-error')].map(x=>x.textContent)");
   throw Error(label+': '+JSON.stringify(errors));
  };
  const button=text=>`[...document.querySelectorAll('button')].find(x=>x.textContent.replace(/\\s/g,'')===${JSON.stringify(text)})`;
  const fill=async(selector,text)=>{
   await evaluate(`document.querySelector(${JSON.stringify(selector)}).focus()`);
   await command('Input.insertText',{text});
  };
  await command('Page.navigate',{url:fixture.url+'/#token='+fixture.token});
  await until('!!'+button('服务器'),'workbench');
  await evaluate(button('服务器')+'.click()');
  await until('!!'+button('读取服务器身份'),'server form');
  await fill('#name','Local SSH test');await fill('#username','tester');
  await fill('#host','127.0.0.1');
  await evaluate("document.querySelector('#port').focus();document.querySelector('#port').select()");
  await command('Input.insertText',{text:String(fixture.port)});
  await fill('#password',fixture.password);
  await evaluate("document.querySelector('#persist').click()");
  await evaluate(button('读取服务器身份')+'.click()');
  await until("document.body.innerText.includes("+JSON.stringify(fixture.fingerprint)+")",'real server fingerprint');
  await evaluate(button('确认身份并保存')+'.click()');
  await until('!!'+button('登录设置'),'saved server');
  await evaluate(button('测试连接')+'.click()');
  await until("document.body.innerText.includes('SSH 登录与远程 SurfaceKit 均已验证')",'password authentication');
  await evaluate(button('登录设置')+'.click()');
  await until("document.querySelector('#persist')?.checked===true",'remember checkbox restored');
  await evaluate(button('保存登录设置')+'.click()');
  await until("document.body.innerText.includes('登录方式已更新')",'blank password retained');
  await evaluate(button('登录设置')+'.click()');
  await evaluate("document.querySelector('#auth_mode').focus()");
  await command('Input.dispatchKeyEvent',{type:'keyDown',key:'ArrowDown',code:'ArrowDown',windowsVirtualKeyCode:40});
  await until("!!document.querySelector('[title=私钥文件].ant-select-item-option')",'key mode');
  await evaluate("document.querySelector('[title=私钥文件].ant-select-item-option').click()");
  await until('!!'+button('浏览文件'),'key picker button');
  await evaluate(button('浏览文件')+'.click()');
  await until("document.querySelector('#key_path')?.value==="+JSON.stringify(fixture.key_path),'selected key path');
  await fill('#passphrase',fixture.passphrase);
  await evaluate(button('保存登录设置')+'.click()');
  await until('!!'+button('读取服务器身份'),'key credentials saved');
  await evaluate(button('测试连接')+'.click()');
  await until("document.body.innerText.includes('SSH 登录与远程 SurfaceKit 均已验证')",'encrypted key authentication');
  console.log('PASS: real Edge password save/login, remember-state edit, path selection, and encrypted-key save/login');
 }finally{
  if(ws)ws.close();
  edge.kill();
 }
})().catch(error=>{console.error(error.message);process.exitCode=1});
"""


async def main():
    password = 'local-test-password'
    passphrase = 'local-test-key-passphrase'
    host_key = asyncssh.generate_private_key('ssh-ed25519')
    client_key = asyncssh.generate_private_key('ssh-ed25519')

    class SSHServer(asyncssh.SSHServer):
        def password_auth_supported(self):
            return True

        def validate_password(self, username, value):
            return username == 'tester' and value == password

        def public_key_auth_supported(self):
            return True

        def validate_public_key(self, username, key):
            return username == 'tester' and key == client_key.convert_to_public()

    async def process(channel):
        await channel.stdin.read()
        channel.stdout.write(json.dumps({'ok': True, 'result': {'version': 'test', 'python': 'test'}}))
        channel.exit(0)

    with tempfile.TemporaryDirectory(prefix='surfacekit-ssh-qa-') as temporary:
        root = Path(temporary)
        private_key = root / 'local private key'
        client_key.write_private_key(private_key, passphrase=passphrase)
        stored = {}
        with patch('keyring.set_password', side_effect=lambda service, key, value: stored.__setitem__((service, key), value)), \
                patch('keyring.get_password', side_effect=lambda service, key: stored.get((service, key))), \
                patch('surface_workflow.web.app.pick_private_key_path', return_value=str(private_key)):
            token = 'local-browser-test-token'
            app = create_app(root / 'state', token, desktop_local=True)
            async with await asyncssh.create_server(
                SSHServer, '127.0.0.1', 0, server_host_keys=[host_key], process_factory=process,
            ) as ssh:
                server = uvicorn.Server(uvicorn.Config(app, host='127.0.0.1', port=0, log_level='error'))
                running = asyncio.create_task(server.serve())
                try:
                    while not server.started:
                        if running.done():
                            await running
                        await asyncio.sleep(.05)
                    port = server.servers[0].sockets[0].getsockname()[1]
                    fixture = dict(url=f'http://127.0.0.1:{port}', token=token, port=ssh.get_port(),
                                   fingerprint=host_key.get_fingerprint(), password=password,
                                   passphrase=passphrase, key_path=str(private_key))
                    env = dict(os.environ, SURFACEKIT_SSH_TEST=json.dumps(fixture))
                    completed = await asyncio.to_thread(
                        subprocess.run, ['node', '-'], input=BROWSER_CHECK, text=True, encoding='utf-8',
                        env=env, timeout=90, check=True, creationflags=subprocess.CREATE_NO_WINDOW,
                    )
                    assert completed.returncode == 0
                    profiles = app.state.store.list('server')
                    assert len(profiles) == 1 and profiles[0]['auth_mode'] == 'key'
                    assert password not in json.dumps(profiles) and passphrase not in json.dumps(profiles)
                finally:
                    server.should_exit = True
                    await running


if __name__ == '__main__':
    asyncio.run(main())
