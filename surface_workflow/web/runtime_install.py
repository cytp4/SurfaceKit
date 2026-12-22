"""Install the bundled bridge in a fresh directory of the signed-in SSH account."""
from __future__ import annotations

import asyncio
import base64
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import shlex
import zipfile

from surface_workflow.legacy import LEGACY_SCRIPTS, runtime_resource_root
from .remote import run_bridge


def source_bundle() -> bytes:
    root = runtime_resource_root()
    package = root / 'surface_workflow'
    files = list(package.glob('*.py'))
    for directory in ('core', 'data', 'interface', 'workflows', 'web/editor_backend'):
        files.extend((package / directory).glob('*.py'))
    modules = ('__init__', 'bridge', 'files', 'tasks', 'worker', 'operations', 'workspaces', 'research', 'research_parameters', 'research_runs', 'research_bulk', 'research_models', 'research_symmetry', 'research_cluster', 'job_center', 'analysis_center', 'analysis_samples', 'phase_analysis', 'materials', 'desk_models',
               'adsorption_models', 'adsorption_review', 'bulk_library', 'bulk_sources',
               'bulk_visualization', 'catalog', 'config_editor', 'jobs', 'json_data', 'mp_sources',
               'node_availability', 'surface_review', 'surface_visualization')
    files.extend(package / 'web' / (name + '.py') for name in modules)
    files.extend((package / 'data').glob('*.json'))
    files.extend(root / script for script in LEGACY_SCRIPTS.values())
    output = io.BytesIO()
    with zipfile.ZipFile(output, 'w', compression=zipfile.ZIP_DEFLATED) as bundle:
        for file in sorted(files):
            if file.is_symlink() or not file.resolve().is_relative_to(root.resolve()):
                raise ValueError('安装源文件路径异常，请重新安装 Windows 版。')
            bundle.write(file, file.relative_to(root).as_posix())
    return output.getvalue()


# Only fixed Python code is executed. Neither the local project nor any SSH
# credentials are uploaded. The launcher is published after a real bridge probe.
INSTALL = r'''
import base64, hashlib, importlib.util, io, json, os, secrets, shlex, sys, zipfile
from pathlib import Path
def fail(message):
    print(json.dumps({"error": message}))
    sys.exit(1)
if sys.version_info < (3, 11):
    fail("服务器需要 Python 3.11 或更高版本。")
missing = [name for name in ("pydantic", "ase", "numpy", "scipy", "pymatgen", "networkx", "matplotlib", "mp_api")
           if importlib.util.find_spec(name) is None]
if missing:
    fail("服务器 Python 缺少依赖 " + ", ".join(missing) + "。请指定已有科学计算环境，或使用安装指引中的 Linux 安装脚本。")
import pydantic
if int(pydantic.__version__.split(".")[0]) < 2:
    fail("服务器 Python 需要 Pydantic 2 或更高版本。")
data = base64.b64decode(sys.stdin.buffer.read(), validate=True)
if hashlib.sha256(data).hexdigest() != sys.argv[1]:
    fail("远程安装包校验失败。")
os.umask(0o077)
directory = Path.home() / ".local/share/surfacekit-web/runtime" / secrets.token_hex(8)
directory.mkdir(parents=True, exist_ok=False)
with zipfile.ZipFile(io.BytesIO(data)) as archive:
    archive.extractall(directory)
wrapper = directory / ".pending"
wrapper.write_text("#!/bin/sh\nexport PYTHONPATH=" + shlex.quote(str(directory)) +
                   '\nexec ' + shlex.quote(sys.executable) + ' -P "$@"\n', encoding="utf-8")
wrapper.chmod(0o700)
print(json.dumps({"directory": str(directory)}))
'''


async def install_runtime(executor, profile, python):
    data = await asyncio.to_thread(source_bundle)
    connection = await executor.connect(profile)
    try:
        command = shlex.join([python, '-B', '-c', INSTALL, hashlib.sha256(data).hexdigest()])
        result = await connection.run(command, input=base64.b64encode(data).decode('ascii'), timeout=120)
        try:
            info = json.loads(result.stdout)
        except ValueError:
            info = {}
        if not isinstance(info, dict) or result.exit_status != 0 or not info.get('directory'):
            reason = info.get('error') if isinstance(info, dict) else None
            raise ValueError(reason or '无法安装远程 SurfaceKit。请检查服务器 Python 路径、主目录写权限和磁盘配额。')
        directory = PurePosixPath(info['directory'])
        launcher = directory / 'python'
        runtime = await run_bridge(connection, str(directory / '.pending'), {'action':'capabilities', 'root':'~'})
        if not compatible(runtime) or runtime.get('package_path') != str(directory / 'surface_workflow'):
            raise ValueError('新环境未能加载本次安装的 SurfaceKit，原配置未更改。')
        async with connection.start_sftp_client() as sftp:
            await sftp.rename(str(directory / '.pending'), str(launcher))
        return str(launcher), runtime
    finally:
        await executor.close(connection)


def compatible(runtime):
    return (isinstance(runtime, dict) and runtime.get('protocol') == 1 and bool(runtime.get('version'))
            and isinstance(runtime.get('root'), str) and runtime['root'].startswith('/')
            and all(runtime.get(key) for key in ('structure_editor_io', 'node_availability_io',
                                                  'material_workspaces', 'bulk_followup')))
