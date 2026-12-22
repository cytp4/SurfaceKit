from __future__ import annotations
import base64
import hashlib
import mimetypes
import os
import stat
import tempfile
from pathlib import Path

PRIVATE={'.swf','.surfacekit-web','.ssh','.aws','.git','.env','credentials','platform.sqlite','mp_api_key.txt'}
EDITOR_MAX_BYTES = 16 * 1024 * 1024


def editor_read(root, path):
    """A complete, bounded byte snapshot; preview decoding is never used."""
    p = path_for(root, path)
    with p.open('rb') as handle:
        before = os.fstat(handle.fileno())
        if before.st_size > EDITOR_MAX_BYTES:
            raise ValueError('结构编辑文件上限为16 MiB')
        data = handle.read(EDITOR_MAX_BYTES + 1)
        after = os.fstat(handle.fileno())
    if len(data) > EDITOR_MAX_BYTES or (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError('源文件读取期间发生变化，请重新打开')
    return {'data_base64': base64.b64encode(data).decode(), 'size': len(data),
            'sha256': hashlib.sha256(data).hexdigest()}


def editor_save(root, source, source_sha256, target, data_base64):
    """Publish complete bytes exclusively, on the filesystem owning the project."""
    p = path_for(root, target)
    original = path_for(root, source)
    if p == original:
        raise ValueError('请另存为新文件，不能覆盖源文件')
    def verify():
        if editor_read(root, source)['sha256'] != source_sha256:
            raise ValueError('源文件已变化；草稿保留，请重新打开源文件后核对')
    return publish_editor_copy(root, target, base64.b64decode(data_base64, validate=True), verify)


def publish_editor_copy(root, target, data, verify):
    p = path_for(root, target)
    if len(data) > EDITOR_MAX_BYTES:
        raise ValueError('结构编辑文件上限为16 MiB')
    verify()
    p.parent.mkdir(parents=True, exist_ok=True)
    p = path_for(root, target)  # Recheck symlink resolution after mkdir.
    descriptor, temporary = tempfile.mkstemp(prefix='.surfacekit-editor-', dir=p.parent)
    try:
        with os.fdopen(descriptor, 'wb') as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        verify()
        # Hard-link publication is atomic and never replaces an existing name.
        # Fail closed on filesystems which cannot provide this guarantee.
        try:
            os.link(temporary, p)
        except FileExistsError as exc:
            raise ValueError('目标文件已存在；草稿保留，请选择新名称') from exc
    finally:
        os.unlink(temporary)
    return {'path': p.relative_to(Path(root).resolve()).as_posix(), 'size': len(data),
            'sha256': hashlib.sha256(data).hexdigest()}


def path_for(root,path='.',allow_private=False):
    root=Path(root).expanduser().resolve();p=Path(path).expanduser()
    p=(root/p if not p.is_absolute() else p).resolve()
    if not p.is_relative_to(root):raise ValueError('Path outside this project')
    check_credential_directory(p)
    if not allow_private:
        check_public_parts(p.parts)
    return p


def check_credential_directory(path):
    if any(part.casefold() == '.surfacekit-credentials' for part in Path(path).parts):
        raise ValueError('The private credential directory is not accessible through project tools')


def check_public_parts(parts):
    if any(part in PRIVATE or part.startswith(('.surfacekit-editor-', '.surface-case-')) or 'api_key' in part or part.endswith(('.pem','.key'))
           for part in (value.casefold() for value in parts)):
        raise ValueError('Credential/internal file is not available in the project browser')


def listing(root,path='.',offset=0,limit=150):
    root = Path(root).expanduser().resolve()
    p=path_for(root,path)
    if not p.is_dir():raise ValueError('Select a directory')
    children=[]
    with os.scandir(p) as entries:
        for item in entries:
            try:
                child = Path(item.path)
                metadata = item.stat(follow_symlinks=False)
                if stat.S_ISLNK(metadata.st_mode) or (
                    getattr(metadata, 'st_file_attributes', 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
                ):
                    child = path_for(root, child)
                    metadata = child.stat()
                else:
                    check_public_parts((item.name,))
                    check_credential_directory(child)
                children.append(dict(name=child.name,path=str(child.relative_to(root)),
                                     directory=stat.S_ISDIR(metadata.st_mode),size=metadata.st_size,modified=metadata.st_mtime))
            except (OSError,ValueError):
                continue
    children.sort(key=lambda r:(not r['directory'],r['name'].lower()))
    return dict(path=str(p),relative=str(p.relative_to(root)),total=len(children),entries=children[offset:offset+min(limit,500)])


def directories(root, offset=0):
    directory = Path(root).expanduser().resolve()
    if not directory.is_dir():
        raise ValueError('请选择已存在的服务器目录，或先在其父目录中新建文件夹。')
    children = []
    for child in directory.iterdir():
        try:
            target = path_for(directory, child)
            if target.is_dir():
                children.append({'name': child.name, 'path': str(target)})
        except (OSError, ValueError):
            continue
    children.sort(key=lambda child: child['name'].lower())
    return {'path': str(directory), 'parent': str(directory.parent),
            'total': len(children), 'entries': children[offset:offset + 100]}


def read(root,path,offset=0,limit=262144):
    p=path_for(root,path);size=p.stat().st_size
    if not p.is_file():raise ValueError('Not a file')
    with p.open('rb') as f:
        f.seek(max(0,offset if offset>=0 else size+offset));data=f.read(min(limit,2*1024*1024))
    return dict(path=str(p),size=size,data_base64=base64.b64encode(data).decode(),
                text=data.decode('utf-8',errors='replace'),mime=mimetypes.guess_type(p.name)[0] or 'application/octet-stream',
                sha256=hashlib.sha256(data).hexdigest(),truncated=size>len(data))


def write(root,path,data_base64,expected_sha256=None,overwrite=False):
    p=path_for(root,path);data=base64.b64decode(data_base64,validate=True)
    if len(data)>16*1024*1024:raise ValueError('Upload at most 16 MiB per file')
    if p.exists():
        if not overwrite:raise ValueError('File exists; choose another name or explicit overwrite')
        if expected_sha256!=hashlib.sha256(p.read_bytes()).hexdigest():raise ValueError('File changed since preview; reload before saving')
    p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
    return dict(path=str(p),size=len(data),sha256=hashlib.sha256(data).hexdigest())


def structure(root,path):
    from pymatgen.core import Structure
    p=path_for(root,path)
    if p.stat().st_size>32*1024*1024:raise ValueError('Structure too large for interactive preview')
    s=Structure.from_file(p)
    if len(s)>30000:raise ValueError('Preview supports at most 30000 atoms')
    return {**structure_view_data(s), 'path': str(p), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}


def structure_view_data(structure):
    from .json_data import jsonable

    return dict(formula=structure.composition.reduced_formula, lattice=structure.lattice.matrix.tolist(),
                atom_count=len(structure), volume=structure.volume,
                atoms=[dict(index=i+1, element=site.species_string, position=site.coords.tolist(),
                            fractional=site.frac_coords.tolist(), properties=jsonable(site.properties))
                       for i, site in enumerate(structure)])
