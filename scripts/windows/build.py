"""Build the offline x64 desktop installer from the tested Windows environment.

Use the web venv with packaging installed. Supply a clean Vite build directory
and the staging directory as arguments. Never archive the checkout or user data.
"""
import hashlib
import importlib.metadata as metadata
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tomllib
import zipfile

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from surface_workflow.legacy import LEGACY_SCRIPTS
from surface_workflow.version import __version__

WEB, WORK = (Path(p).resolve() for p in sys.argv[1:3])
BASE = Path(sys.base_prefix)
SITE = Path(sys.prefix) / "Lib/site-packages"
CRT = Path(os.environ.get("SURFACEKIT_CRT", r"C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE"))
OUT = ROOT / "dist" / ("SurfaceKit-Web-" + __version__ + "-R2-Windows-x64")
CSC = Path(os.environ["WINDIR"]) / "Microsoft.NET/Framework64/v4.0.30319/csc.exe"
ICON = ROOT / "docs/web_workbench/surfacekit.ico"
VERSION = (ROOT / "VERSION").read_text().strip()
assert VERSION == __version__ == tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
assert sys.version_info[:2] == (3, 11) and sys.maxsize > 2**32 and SITE.is_dir()
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)


def dependencies():
    todo = ["setuptools", "bcrypt"]
    for name in ("requirements-web.txt", "requirements-linux.txt"):
        todo += [s.strip() for s in (ROOT / name).read_text().splitlines()
                 if s.strip() and not s.startswith(("#", "-r"))]
    result, seen = {}, set()
    while todo:
        req = Requirement(todo.pop())
        key = canonicalize_name(req.name)
        dist = metadata.distribution(key)
        assert req.specifier.contains(dist.version, prereleases=True), (req, dist.version)
        result[key] = dist
        for extra in req.extras | {""}:
            if (key, extra) in seen:
                continue
            seen.add((key, extra))
            for raw in dist.requires or ():
                marker = Requirement(raw).marker
                if not marker or marker.evaluate({"extra": extra}):
                    todo.append(raw)
    return result


def collect():
    entries = {}
    def add(name, source):
        name = Path(name).as_posix()
        assert not name.startswith("/") and ".." not in name.split("/") and ":" not in name
        assert name not in entries or entries[name] == source, name
        entries[name] = source

    for filename in ("python.exe", "pythonw.exe", "python3.dll", "python311.dll", "LICENSE.txt"):
        add("runtime/" + filename, BASE / filename)
    for filename in ("vcruntime140", "vcruntime140_1", "msvcp140", "msvcp140_1", "msvcp140_atomic_wait", "concrt140"):
        add("runtime/" + filename + ".dll", CRT / (filename + ".dll"))
    add("runtime/python311._pth", b".\nLib\nDLLs\npackages\n..\nimport site\n")
    for directory in ("DLLs", "Lib", "tcl"):
        for source in (BASE / directory).rglob("*"):
            rel = source.relative_to(BASE)
            if (source.is_file() and not set(rel.parts) & {
                "site-packages", "__pycache__", "test", "tests", "idlelib", "ensurepip", "turtledemo"
            } and source.suffix not in {".pyc", ".cat"}):
                add("runtime/" + rel.as_posix(), source)
    deps = dependencies()
    print("Python", sys.version.split()[0], len(deps), "distributions", flush=True)
    lock = ["Python " + sys.version.split()[0]] + [f"{k}=={deps[k].version}" for k in sorted(deps)]
    add("dependencies.txt", ("\n".join(lock) + "\n").encode())
    for dist in deps.values():
        assert dist.files
        # Legacy egg-info SOURCES lists source paths instead of the installed
        # metadata directory. Retain the actual version and requirements too.
        if dist.read_text("PKG-INFO"):
            for egg in SITE.glob(f"{dist.name}-{dist.version}-*.egg-info"):
                for file in ("PKG-INFO", "requires.txt", "top_level.txt"):
                    if (egg / file).is_file():
                        add(f"runtime/packages/{egg.name}/{file}", egg / file)
        for item in dist.files:
            src = Path(dist.locate_file(item)).resolve()
            if not src.is_relative_to(SITE):
                continue
            rel = src.relative_to(SITE)
            # ase.build is a scientific API. Only the top-level build directory
            # contains build artifacts from the package installer.
            if (rel.parts[0] == "build" or set(rel.parts) & {"__pycache__", "tests", "test"} or
                    src.suffix.lower() in {".pth", ".pyc", ".whl", ".lib", ".pdb"} or
                    src.name in {"direct_url.json", "RECORD", "installed-files.txt"}):
                continue
            if src.is_file():
                add("runtime/packages/" + rel.as_posix(), src)
    package = ROOT / "surface_workflow"
    for path in package.rglob("*"):
        if path.is_file() and (path.suffix == ".py" or path.parent == package / "data" and path.suffix == ".json"):
            add(path.relative_to(ROOT), path)
    for name in [*LEGACY_SCRIPTS.values(), "VERSION", "requirements-web.txt", "requirements-linux.txt",
                 "pyproject.toml", "workflow.toml.example"]:
        add(name, ROOT / name)
    # Ship the same source for accounts without the server bridge. No Windows
    # packages, credentials or project files belong in the Linux archive.
    server = io.BytesIO()
    with tarfile.open(fileobj=server, mode="w:gz") as tar:
        for name, path in sorted(entries.items()):
            if not name.startswith("runtime/") and isinstance(path, Path):
                tar.add(path, "SurfaceKit-server/" + name)
        shell = (HERE / "install-server.sh").read_text(encoding="utf-8").encode()
        script = tarfile.TarInfo("SurfaceKit-server/install-server.sh")
        script.size, script.mode = len(shell), 0o755
        tar.addfile(script, io.BytesIO(shell))
    add("SurfaceKit-server.tar.gz", server.getvalue())
    for path in WEB.rglob("*"):
        if path.is_file():
            rel = path.relative_to(WEB)
            assert path.read_bytes() == (package / "web/static" / rel).read_bytes(), rel
            add(Path("surface_workflow/web/static") / rel, path)
    assert (WEB / "structure-editor/editor-frame.html").is_file()
    add("scripts/launch_web.pyw", ROOT / "scripts/launch_web.pyw")
    add("scripts/check_install.py", HERE / "check_install.py")
    add("SurfaceKit.ico", ICON)
    add("Guide.txt", (HERE / "Guide.txt").read_text(encoding="utf-8").encode("utf-8-sig"))
    notices = []
    packages = json.loads((ROOT / "web/package-lock.json").read_text())["packages"]
    for name, info in sorted(packages.items()):
        if name and not info.get("dev"):
            for path in (ROOT / "web" / name).glob("*"):
                if path.is_file() and path.stem.upper() in {"LICENSE", "LICENCE", "NOTICE", "COPYING"}:
                    notices.append(name + " " + info.get("version", "") + "\n" + path.read_text("utf-8", errors="replace"))
    add("Web-Licenses.txt", "\n\n".join(notices).encode())
    return entries


def payload():
    entries = collect()
    manifest = []
    assert len({s.lower() for s in entries}) == len(entries)
    with zipfile.ZipFile(WORK / "payload.zip", "w", compression=zipfile.ZIP_DEFLATED, compresslevel=5) as archive:
        for name, source in sorted(entries.items()):
            data = source.read_bytes() if isinstance(source, Path) else source
            manifest.append(hashlib.sha256(data).hexdigest() + "  " + name)
            archive.writestr(name, data)
        archive.writestr("files.sha256", "\n".join(manifest) + "\n")
    print(len(entries), "files, max path", max(map(len, entries)), flush=True)


def compile_setup():
    dest = OUT / f"SurfaceKit-Web-{VERSION}-R2-Setup-x64.exe"
    with (WORK / "payload.zip").open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    (WORK / "Release.cs").write_text('static class Release { public const string Sha = "' + digest +
                                     '"; public const string Version = "' + VERSION + '"; }')
    subprocess.run([str(CSC), "/nologo", "/target:winexe", "/platform:x64", "/optimize+", "/codepage:65001",
                    "/win32icon:" + str(ICON), "/out:" + str(dest), "/r:System.IO.Compression.dll",
                    "/resource:" + str(WORK / "payload.zip") + ",payload", str(HERE / "Setup.cs"),
                    str(WORK / "Release.cs")], check=True)
    (OUT / "安装指引.txt").write_text((HERE / "Guide.txt").read_text(encoding="utf-8"), encoding="utf-8-sig")
    with dest.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    (OUT / "SHA256.txt").write_text(sha + "  " + dest.name + "\n", encoding="ascii")
    print(dest, dest.stat().st_size, sha)


if "--compile-only" not in sys.argv:
    payload()
if "--payload-only" not in sys.argv:
    compile_setup()
