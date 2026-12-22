"""Build user-facing Studio archives from explicit runtime inputs. Run as a module."""

import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED, ZIP_STORED

from surface_workflow.legacy import LEGACY_SCRIPTS

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "scripts/group"
BUILD = ROOT / "build/group"
OUT = ROOT / "releases"
VERSION = "0.2.21"
NAME = f"SurfaceKit-{VERSION}-Beta-1"
# The previous distribution can supply immutable third-party files only.
BASE_ZIP_SHA256 = "e28d44b627d2084b27f957c06655dfad52692293b65690fc8a5e847c247d5812"
BASE_NPM_SHA256 = "7440c34f914b8e436b5adc9e410c5305e5bcb21ca544fdaaa02d1451425d1cfd"
SERVER = "SurfaceKit-Server-Linux-x64-py314-Group-1"
BINARIES = {
    "macosx_11_0_arm64": "mac-arm64",
    "macosx_10_12_x86_64": "mac-intel",
    "win_amd64": "windows-x64",
    "manylinux2014_x86_64.manylinux_2_17_x86_64": "linux-x64",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    if path.resolve() != path or not path.is_relative_to(ROOT) or not path.is_file():
        raise ValueError(f"Not a regular release input: {path}")
    return path.read_bytes()


def notices():
    web = ROOT / "web"
    packages = json.loads(read(web / "package-lock.json"))["packages"]
    sections = []
    for rel, pkg in sorted(packages.items()):
        if not rel or pkg.get("dev") or pkg.get("optional"):
            continue
        base = web / rel
        name = rel.rsplit("node_modules/", 1)[-1]
        if json.loads(read(base / "package.json"))["version"] != pkg["version"]:
            raise ValueError(f"npm ci required for {name}")
        parts = [
            read(f).decode("utf8")
            for f in sorted(base.iterdir())
            if f.is_file()
            and f.name.lower().startswith(("license", "licence", "copying", "notice"))
        ]
        if name == "is-mobile" and not parts:
            parts.append(read(base / "README.md").decode().split("## License")[-1])
        if name == "@ant-design/icons-svg" and not parts:
            parts.append(read(web / "node_modules/@ant-design/icons/LICENSE").decode())
        if not parts:
            raise ValueError(f"Missing notice for {name}")
        sections.append(f"{name} {pkg['version']}\n" + "\n".join(parts))
    return "\n\n-----\n".join(sections).encode()


def bootstrap_files(archive):
    if archive:
        payload = archive.read_bytes()
        if sha(payload) != BASE_ZIP_SHA256:
            raise ValueError("Unexpected bootstrap archive")
        if sha(read(ROOT / "web/package-lock.json")) != BASE_NPM_SHA256:
            raise ValueError("Frontend dependencies changed. Regenerate licenses.")
        with ZipFile(BytesIO(payload)) as base:
            names = ["requirements.lock", "intel.lock", "licenses/frontend.txt",
                     "licenses/uv-0.13.16/LICENSE-MIT", "licenses/uv-0.13.16/LICENSE-APACHE"]
            for platform in BINARIES.values():
                exe = "uv.exe" if platform == "windows-x64" else "uv"
                names.append(f"tools/{platform}/{exe}")
            for name in names:
                yield name, base.read("SurfaceKit-0.2.16-Group-1/" + name)
        return
    for name in ("requirements.lock", "intel.lock"):
        yield name, read(BUILD / name)
    yield "licenses/frontend.txt", notices()
    yield from uv_tools()


def desktop(archive=None):
    if f"'studio_version':'{VERSION}'" not in read(ROOT / "surface_workflow/web/app.py").decode():
        raise ValueError("Studio and package versions do not match")
    for file in ("Start.command", "Start.cmd", "launch.py", "先读我.txt"):
        data = read(SRC / file)
        if file == "先读我.txt":
            data = b"\xef\xbb\xbf" + data
        if file.endswith(".cmd"):
            data = data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        yield file, data
    yield from bootstrap_files(archive)
    for filename in sorted(LEGACY_SCRIPTS.values()):
        yield filename, read(ROOT / filename)
    pkg = ROOT / "surface_workflow"
    for sub in (
        "",
        "core",
        "data",
        "interface",
        "workflows",
        "web",
        "web/editor_backend",
    ):
        for f in sorted((pkg / sub).glob("*.py")):
            yield f.relative_to(ROOT).as_posix(), read(f)
    for name in ("pbe_potcar_recommended_64.json", "studio_samples.json"):
        yield "surface_workflow/data/" + name, read(pkg / "data" / name)
    static = pkg / "web/static"
    index = read(static / "index.html")
    yield "surface_workflow/web/static/index.html", index
    for source in sorted((ROOT / "web/public/structure-editor").rglob("*")):
        if source.is_dir():
            continue
        target = static / source.relative_to(ROOT / "web/public")
        data = read(target)
        if data != read(source):
            raise ValueError(f"Rebuild the editor: {source}")
        yield target.relative_to(ROOT).as_posix(), data
    # Follow the built entry and lazy imports, so old hashed chunks cannot leak in.
    pending = [index]
    assets = set()
    while pending:
        for name in re.findall(
            rb'["\x27](?:\./|/?assets/)([\w-]+-[\w-]{8}\.(?:js|css))["\x27]',
            pending.pop(),
        ):
            if name in assets:
                continue
            assets.add(name)
            target = static / "assets" / name.decode()
            data = read(target)
            yield target.relative_to(ROOT).as_posix(), data
            pending.append(data)
    for key in (b"Studio-", b"StructureDesk-", b"main-", b"JobCenter-", b"AnalysisCenter-", b"Materials-"):
        if not any(n.startswith(key) and n.endswith(b".js") for n in assets):
            raise ValueError(f"Missing lazy bundle: {key}")
    # Vite can emit a placeholder containing just a newline for React.
    for target in (static / "assets").iterdir():
        if target.name.encode() not in assets and read(target).strip():
            raise ValueError(f"Unreferenced static asset: {target.name}")


def uv_tools():
    hashes = {
        u["filename"]: u["digests"]["sha256"]
        for u in json.loads(read(BUILD / "uv.json"))["urls"]
    }
    for tag, folder in BINARIES.items():
        wheel = BUILD / "uv" / f"uv-0.13.16-py3-none-{tag}.whl"
        if sha(read(wheel)) != hashes[wheel.name]:
            raise ValueError("uv wheel checksum mismatch")
        with ZipFile(wheel) as z:
            exe = "uv.exe" if tag == "win_amd64" else "uv"
            yield f"tools/{folder}/{exe}", z.read("uv-0.13.16.data/scripts/" + exe)
            if folder == "mac-arm64":
                for license in ("LICENSE-MIT", "LICENSE-APACHE"):
                    yield (
                        "licenses/uv-0.13.16/" + license,
                        z.read("uv-0.13.16.dist-info/licenses/" + license),
                    )


def server():
    yield "先读我.txt", read(SRC / "server_readme.txt")
    yield "install.py", read(SRC / "install.py")
    lock = read(ROOT / "build/round18/pinned.txt")
    yield "pinned.txt", lock
    allowed = {line.split(":")[-1] for line in lock.decode().splitlines()}
    for f in sorted((ROOT / "build/round18/wheels").glob("*.whl")):
        data = read(f)
        allowed.remove(sha(data))
        yield "wheels/" + f.name, data
    if allowed:
        raise ValueError("Incomplete offline kit")


def pack(name, entries):
    path = OUT / (name + ".zip")
    tmp = path.with_suffix(".part")
    checks = {}

    def put(file, data):
        if (
            file in checks
            or Path(file).is_absolute()
            or ".." in Path(file).parts
            or re.search(
                r"(^|/)(?:\.|POTCAR$|CONTCAR$|POSCAR$|workflow\.toml|.*\.(?:key|db|pem|sqlite|log|pyc)$)",
                file,
                re.I,
            )
        ):
            raise ValueError(f"Unexpected file: {file}")
        if not file.startswith(("tools/", "wheels/")):
            if re.search(
                rb"/(?:Users|share/home)/(?!USER/)[^/\s]+/|-----BEGIN (?:\w+ )?PRIVATE KEY-----|\b172\.18\.\d+\.\d+\b",
                data,
            ):
                raise ValueError(f"Check for personal data: {file}")
        checks[file] = sha(data)
        info = ZipInfo(name + "/" + file, (2026, 12, 22, 0, 0, 0))
        info.create_system = 3
        info.external_attr = (
            0o100755 if file.endswith(("/uv", ".command", ".exe")) else 0o100644
        ) << 16
        z.writestr(
            info,
            data,
            compress_type=ZIP_STORED if file.endswith(".whl") else ZIP_DEFLATED,
        )

    with ZipFile(tmp, "w") as z:
        for file, data in entries:
            put(file, data)
        put(
            "SHA256SUMS.txt",
            "".join(f"{v}  {k}\n" for k, v in sorted(checks.items())).encode(),
        )
    with ZipFile(tmp) as z:
        for file, digest in checks.items():
            if sha(z.read(name + "/" + file)) != digest:
                raise ValueError(f"Archive verification failed: {file}")
    tmp.replace(path)
    with path.open("rb") as f:
        checksum = hashlib.file_digest(f, "sha256").hexdigest()
    OUT.joinpath(name + ".sha256").write_text(checksum + "  " + path.name + "\n")
    print(path.name, len(checks), "files", path.stat().st_size, "bytes", checksum)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", type=Path,
                        help="Reuse only checked tools, dependency locks and licenses from the 0.2.16 beta ZIP")
    parser.add_argument(
        "--server",
        action="store_true",
        help="Also package the optional Linux wheelhouse",
    )
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    pack(NAME, desktop(args.bootstrap.resolve() if args.bootstrap else None))
    if args.server:
        pack(SERVER, server())
