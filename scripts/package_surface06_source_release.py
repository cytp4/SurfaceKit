"""Package the Surface-06 source update without user examples or runtime data.

Uses the existing deployment manifest; never rewrites source/version files or
overwrites an existing release. Only packaging artifacts are created.
"""
from __future__ import annotations
import hashlib
import sys
from pathlib import Path
import zipfile


def main():
    root=Path(__file__).resolve().parents[1]
    version=(root/'VERSION').read_text(encoding='utf-8').strip()
    release_date=sys.argv[1] if len(sys.argv)>1 else '20260925'
    archive=root/'releases'/f'surfacekit-linux-deploy-{release_date}-simatkit-v{version}.zip'
    if archive.exists() or Path(str(archive)+'.sha256').exists():
        raise FileExistsError(f'Release already exists: {archive}')
    excluded={'__pycache__','.pytest_cache','.venv','.git','.swf','node_modules','examples',
              '0921-test','0829-test','generated','runs','inputs','analysis','backup'}
    suffixes={'.pyc','.pyo','.db','.sqlite','.sqlite3','.pem','.key','.aux','.log','.out','.toc'}
    files={}
    for line in (root/'MANIFEST_DEPLOY.txt').read_text(encoding='utf-8-sig').splitlines():
        line=line.strip()
        if not line or line.startswith('#'): continue
        path=root/line
        entries=path.rglob('*') if path.is_dir() else [path]
        for entry in entries:
            if not entry.is_file() or entry.is_symlink():continue
            relative=entry.relative_to(root)
            if set(relative.parts)&excluded or any(p.startswith('diagnostics_') for p in relative.parts):continue
            if entry.suffix.lower() in suffixes:continue
            if entry.name.lower() in {'.env','credentials','credentials.json','potcar','vasp.lsf','id_rsa','id_ed25519'}:continue
            # Do not ship a stale pre-v0.1.55 generated manual PDF. Updated
            # Markdown and TeX sources are included; no document rebuild is implied.
            if entry.name=='simatkit_v0.1_user_manual_zh.pdf':continue
            files['surfacekit/'+relative.as_posix()]=entry
    files['surfacekit/workflow.toml']=root/'workflow.toml.example'
    archive.parent.mkdir(exist_ok=True)
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,path in sorted(files.items()): z.write(path,name)
    digest=hashlib.sha256(archive.read_bytes()).hexdigest()
    Path(str(archive)+'.sha256').write_text(f'{digest}  {archive.name}\n',encoding='utf-8')
    print(archive);print(digest)


if __name__=='__main__':main()
