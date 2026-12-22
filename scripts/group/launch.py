"""Personal, local-only gateway for the group distribution. Bootstrap uses stdlib only."""

import hashlib
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import threading
import time
import webbrowser
from urllib.request import ProxyHandler, build_opener

ROOT = Path(__file__).resolve().parent
HOME = (
    Path(os.environ["LOCALAPPDATA"]) / "SurfaceKitGroup"
    if os.name == "nt"
    else Path.home() / ".surfacekit-group"
)
HOST = "127.0.0.1"
PORT = 8790


def install(tool):
    lock = ROOT / (
        "intel.lock"
        if sys.platform == "darwin" and platform.machine() == "x86_64"
        else "requirements.lock"
    )
    key = hashlib.sha256(lock.read_bytes()).hexdigest()[:16]
    env = HOME / ("py312-" + key)
    python = env / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    ready = env / "installed"
    if not (python.is_file() and ready.is_file()):
        print("正在安装到个人目录，首次安装可能需要几分钟。", flush=True)
        if not python.is_file():
            subprocess.run(
                [
                    tool,
                    "venv",
                    "--no-config",
                    "--no-project",
                    "--python",
                    sys.executable,
                    env,
                ],
                check=True,
            )
        subprocess.run(
            [
                tool,
                "pip",
                "install",
                "--no-config",
                "--python",
                python,
                "--only-binary",
                ":all:",
                "--require-hashes",
                "--strict",
                "--default-index",
                "https://pypi.org/simple",
                "-r",
                lock,
            ],
            check=True,
        )
        subprocess.run([python, "-IB", __file__, "--check"], check=True)
        ready.touch()
    return python


def run(check):
    sys.path.insert(0, str(ROOT))
    os.chdir(HOME)
    import uvicorn
    from surface_workflow.web.app import create_app

    if check:
        from importlib import import_module
        from surface_workflow.web.runtime_install import source_bundle

        for module in (
            "pymatgen.io.vasp",
            "ase",
            "asyncssh",
            "keyring",
            "matplotlib",
            "mp_api",
            "scipy",
            "spglib",
        ):
            import_module(module)

        if (
            not source_bundle()
            or not (ROOT / "surface_workflow/web/static/index.html").is_file()
        ):
            raise RuntimeError("缺少工作台文件，请重新完整解压。")
        print("工作台和远程模块检查通过。", flush=True)
        return

    app = create_app(
        HOME / ".surfacekit-web",
        desktop_local=True,
        session_cookie=f"surfacekit_group_{PORT}",
    )
    origin = f"http://{HOST}:{PORT}/"
    private_url = origin + "#token=" + app.state.token

    def open_browser():
        opener = build_opener(ProxyHandler({}))
        for _ in range(60):
            try:
                with opener.open(origin + "api/health", timeout=1):
                    pass
            except OSError:
                time.sleep(0.25)
                continue
            print(
                "工作台已启动。按 Ctrl+C 停止本机服务。请勿转发含令牌的链接。",
                flush=True,
            )
            try:
                if webbrowser.open(private_url):
                    return
            except webbrowser.Error:
                pass
            print(
                "浏览器未自动打开，请在本机使用以下私密链接：", private_url, flush=True
            )
            return

    with socket.socket() as sock:
        if os.name == "nt":
            sock.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        else:
            sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        try:
            sock.bind((HOST, PORT))
            sock.listen()
        except OSError:
            print(
                f"端口 {PORT} 已占用。若已打开组内版，请使用原窗口。否则请先检查端口占用。"
            )
            return 1
        threading.Thread(target=open_browser, daemon=True).start()
        try:
            uvicorn.Server(
                uvicorn.Config(app, host=HOST, port=PORT, log_level="warning")
            ).run(sockets=[sock])
        except KeyboardInterrupt:
            print("本机工作台已停止。服务器上的计算仍按队列状态运行。", flush=True)
    return 0


if __name__ == "__main__":
    if os.name != "nt":
        os.umask(0o077)
    if len(sys.argv) < 2:
        sys.exit("请通过压缩包内的启动文件打开。")
    if len(sys.argv) == 4 and sys.argv[2] == "--check":
        HOME = Path(sys.argv[3]).resolve()
    os.environ.setdefault("MPLCONFIGDIR", str(HOME / "mpl"))
    if sys.argv[1] == "--check":
        HOME = ROOT
    else:
        HOME.mkdir(mode=0o700, parents=True, exist_ok=True)
    if sys.argv[1] in ("--check", "--serve"):
        sys.exit(run(sys.argv[1] == "--check"))
    tool = Path(sys.argv[1]).resolve()
    if not tool.is_relative_to(ROOT / "tools") or tool.name not in ("uv", "uv.exe"):
        raise ValueError("请通过压缩包内的启动文件打开。")
    try:
        py = install(tool)
        action = "--check" if "--check" in sys.argv[2:] else "--serve"
        # A second terminal interrupt must not leave an orphaned local service.
        with subprocess.Popen([py, "-IB", __file__, action]) as child:
            try:
                sys.exit(child.wait())
            except KeyboardInterrupt:
                sys.exit(child.wait(timeout=30))
    except subprocess.CalledProcessError as exc:
        sys.exit(exc.returncode)
    except KeyboardInterrupt:
        sys.exit(0)
