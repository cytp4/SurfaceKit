"""Install an isolated source runtime using an existing saved SSH profile."""
from __future__ import annotations

import argparse
import asyncio
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import shlex
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from surface_workflow.web.remote import Executor
from surface_workflow.web.storage import Secrets, Store


async def configure(server_id: str, python: str):
    store = Store(ROOT / '.surfacekit-web')
    profile = store.get('server', server_id)
    executor = Executor(store, Secrets(store.root))
    connection = await executor.connect(profile)
    try:
        probe = await connection.run(shlex.quote(python) + " -c " + shlex.quote(
            "import json,os,sys,pydantic; print(json.dumps({'home':os.path.expanduser('~'),"
            "'python':sys.executable,'pydantic':pydantic.__version__}))"), check=True)
        environment = json.loads(probe.stdout)
        if int(environment['pydantic'].split('.')[0]) < 2:
            raise RuntimeError('Remote Python needs Pydantic 2 or newer.')
        archive = io.BytesIO()
        with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED) as bundle:
            for source in sorted((ROOT / 'surface_workflow').rglob('*')):
                relative = source.relative_to(ROOT)
                if (source.suffix not in {'.py', '.json'} or
                        set(relative.parts) & {'__pycache__', '.swf', '.surfacekit-web', '.surfacekit-credentials', 'credentials'} or
                        source.name.lower().startswith(('.env', 'mp_api_key', 'credentials.'))):
                    continue
                bundle.write(source, relative.as_posix())
        data = archive.getvalue()
        digest = hashlib.sha256(data).hexdigest()[:16]
        runtime = PurePosixPath(environment['home']) / '.local/share/surfacekit-web/runtime' / digest
        async with connection.start_sftp_client() as sftp:
            await sftp.makedirs(str(runtime), exist_ok=True)
            async with sftp.open(str(runtime / 'source.zip'), 'wb') as remote:
                await remote.write(data)
        install = ("import zipfile; from pathlib import Path; "
                   f"root=Path({str(runtime)!r}); "
                   "zipfile.ZipFile(root/'source.zip').extractall(root)")
        await connection.run(shlex.quote(environment['python']) + ' -c ' + shlex.quote(install), check=True)
        wrapper = runtime / 'python'
        content = ("#!/bin/sh\n"
                   f"PYTHONPATH={shlex.quote(str(runtime))}${{PYTHONPATH:+:$PYTHONPATH}}\n"
                   "export PYTHONPATH\n"
                   f"exec {shlex.quote(environment['python'])} \"$@\"\n")
        async with connection.start_sftp_client() as sftp:
            async with sftp.open(str(wrapper), 'w') as remote:
                await remote.write(content)
            await sftp.chmod(str(wrapper), 0o700)
        verification = await connection.run(shlex.quote(str(wrapper)) + ' -B -m surface_workflow.web.bridge',
                                          input=json.dumps({'root': '~', 'action': 'capabilities'}), check=True)
        result = json.loads(verification.stdout)
        if not result.get('ok'):
            raise RuntimeError(result)
        store.put('server', {**profile, 'python': str(wrapper)})
        print(json.dumps({'configured': profile['name'], 'python': str(wrapper),
                          'capabilities': result['result']}, ensure_ascii=True))
    finally:
        await executor.close(connection)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--server-id', required=True)
    parser.add_argument('--python', required=True, help='Existing remote Python with scientific dependencies')
    args = parser.parse_args()
    asyncio.run(configure(args.server_id, args.python))
