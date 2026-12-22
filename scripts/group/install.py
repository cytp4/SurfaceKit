"""Install only locked dependencies, in a fresh directory of the SSH user's own home."""

from pathlib import Path
import hashlib
import os
import platform
import re
import subprocess
import sys
import tempfile


def main():
    if (
        sys.platform != "linux"
        or platform.machine() != "x86_64"
        or sys.version_info[:2] != (3, 14)
        or sys.implementation.name != "cpython"
        or "t" in sys.abiflags
    ):
        raise SystemExit("需要 Linux x86_64 和标准 CPython 3.14。未开始安装。")
    libc, version = platform.libc_ver()
    if libc != "glibc" or tuple(map(int, version.split(".")[:2])) < (2, 28):
        raise SystemExit("需要 glibc 2.28 或以上。未开始安装。")
    root = Path(__file__).resolve().parent
    lock = root / "pinned.txt"
    lines = lock.read_text().splitlines()
    if not lines or any(
        not re.fullmatch(r"[\w.-]+==[\w.+-]+ --hash=sha256:[a-f0-9]{64}", x)
        for x in lines
    ):
        raise SystemExit("离线依赖清单格式有误。")
    hashes = {line.split(":")[-1] for line in lines}
    downloaded = {
        hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (root / "wheels").glob("*.whl")
    }
    if downloaded != hashes or len(lines) != len(hashes):
        raise SystemExit("离线依赖不完整，请核对原始压缩包。")
    os.umask(0o077)
    base = Path.home() / ".local/share/surfacekit-web"
    base.mkdir(mode=0o700, parents=True, exist_ok=True)
    env = Path(tempfile.mkdtemp(prefix="group-py314-", dir=base))
    python = env / "bin/python"
    subprocess.run([sys.executable, "-I", "-m", "venv", env], check=True)
    pip = [python, "-I", "-m", "pip", "--isolated", "--disable-pip-version-check"]
    subprocess.run(
        [
            *pip,
            "install",
            "--no-index",
            "--require-hashes",
            "--only-binary=:all:",
            "--find-links",
            root / "wheels",
            "-r",
            lock,
        ],
        check=True,
    )
    subprocess.run([*pip, "check"], check=True)
    subprocess.run(
        [
            python,
            "-I",
            "-c",
            "import pydantic,mp_api,ase,numpy,networkx,scipy,matplotlib,pymatgen.core",
        ],
        check=True,
        env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
    )
    print("请在电脑端「运行环境」填写以下路径，再点「安装或修复」。")
    print(python)


if __name__ == "__main__":
    main()
