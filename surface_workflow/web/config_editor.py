"""Read and save typed project defaults on the machine that owns workflow.toml."""
from contextlib import contextmanager
from copy import deepcopy
import hashlib
import math
import os
from pathlib import Path
import re
import stat
import tempfile
import tomllib

from surface_workflow.config import DEFAULT_CONFIG_TEXT, load_config, update_config_values
from surface_workflow.scheduler import lsf_queue_layout
from .files import path_for


def field(key, kind='text', *, attr=None, choices=(), minimum=None):
    return {'key': key, 'kind': kind, 'attr': attr or key, 'choices': choices, 'minimum': minimum}


FIELDS = {
    'project': [field('name', attr='project_name')],
    'paths': [field('potcar_pbe_root'), field('potcar_lda_root')],
    'directories': [field(key) for key in ('material_library', 'mp_library', 'inputs_root', 'generated_root', 'runs_root', 'analysis_root')],
    'vasp': [field('encut_mode', choices=('auto_enmax', 'fixed')), field('encut', 'int', minimum=1),
             field('encut_round_step', 'int', minimum=1), field('encut_min', 'int', minimum=0),
             field('kpoints_mode', choices=('auto', 'bulk', 'surface', 'gamma', 'manual')),
             field('bulk_scan_kpoints_mode', choices=('fixed_kmesh_for_scan', 'per_structure_kspacing', 'manual_kmesh')),
             *[field(key, 'number', minimum=0) for key in ('kspacing', 'kspacing_bulk', 'kspacing_surface', 'kspacing_adsorption', 'kspacing_cluster')],
             field('potcar_family', choices=('PBE', 'LDA')),
             field('potcar_pbe_policy', choices=('vasp_recommended_64', 'legacy_suffix_priority')),
             field('potcar_allow_fallback', 'bool'), field('potcar_priority_suffixes', 'strings')],
    'scheduler': [field('type', attr='scheduler_type', choices=('lsf',)), field('default_queue'),
                  field('default_nodes', 'int', minimum=1), field('auto_queue_select', 'bool'),
                  field('dry_run', 'bool'), field('vasp_module')],
    'surface': [field('vacuum_thickness', 'number', minimum=0), field('bottom_surface_z', 'number', minimum=0),
                field('default_layers', 'integers', minimum=1)],
    'surface_slip.calculator': [field('pre_relax', 'bool', attr='surface_slip_pre_relax'),
                                field('registry_grid', 'int', attr='surface_slip_registry_grid', minimum=5),
                                field('fmax', 'number', attr='surface_slip_fmax', minimum=1e-12),
                                field('max_steps', 'int', attr='surface_slip_max_steps', minimum=1)],
}
MAP_FIELDS = {
    'scheduler.queues': ('queue_cores', field('', 'int', minimum=1)),
    'scheduler.queue_host_selectors': ('queue_host_selectors', field('', 'strings')),
}
PROFILE_FIELDS = {
    'encut': field('encut', 'encut'),
    'kpoints_mode': field('kpoints_mode', choices=('auto', 'bulk', 'surface', 'gamma', 'manual')),
    'kmesh': field('kmesh', 'mesh', minimum=1),
    'vacuum_axis': field('vacuum_axis', choices=('auto', 'a', 'b', 'c', 'x', 'y', 'z', '0', '1', '2', '3')),
    'kspacing': field('kspacing', 'number', minimum=0),
}
BARE_KEY = re.compile(r'[A-Za-z0-9_-]{1,80}')
CONTROL = re.compile(r'[\x00-\x1f\x7f]')
MAX_BYTES = 1024 * 1024


def _bytes(path):
    try:
        with path.open('rb') as handle:
            data = handle.read(MAX_BYTES + 1)
    except FileNotFoundError:
        return None
    if len(data) > MAX_BYTES:
        raise ValueError('workflow.toml 超过 1 MiB，无法在表单中编辑。')
    return data


def _revision(data):
    return hashlib.sha256(data).hexdigest() if data is not None else None


def _snapshot(path, data, config):
    groups = {section: [{**desc, 'value': getattr(config, desc['attr'])} for desc in descriptors]
              for section, descriptors in FIELDS.items()}
    for section, (attr, desc) in MAP_FIELDS.items():
        groups[section] = [{**desc, 'key': key, 'value': value} for key, value in getattr(config, attr).items()]
    return {'path': str(path), 'revision': _revision(data), 'groups': groups,
            'profiles': config.vasp_profiles, 'profile_fields': PROFILE_FIELDS,
            'lsf_queue_layouts': {name: lsf_queue_layout(name, cores) for name, cores in config.queue_cores.items()}}


def _config_path(root):
    # Config aliases inside the project can be edited at their resolved target.
    return path_for(root, 'workflow.toml')


def read_config(root):
    path = _config_path(root)
    data = _bytes(path)
    return _snapshot(path, data, load_config(path))


def _validate(value, descriptor, label):
    kind = descriptor['kind']
    minimum = descriptor.get('minimum')
    choices = descriptor.get('choices', ())
    if kind == 'bool':
        valid = type(value) is bool
    elif kind in ('int', 'number'):
        valid = type(value) is int or (kind == 'number' and type(value) is float and math.isfinite(value))
        valid = valid and abs(value) < 2**53 and (minimum is None or value >= minimum)
    elif kind in ('integers', 'mesh'):
        valid = (isinstance(value, list) and (len(value) == 3 if kind == 'mesh' else 0 < len(value) <= 128)
                 and all(type(item) is int and (minimum or 0) <= item < 2**31 for item in value))
    elif kind == 'strings':
        valid = isinstance(value, list) and len(value) <= 128 and all(
            isinstance(item, str) and len(item) <= 200 and not CONTROL.search(item) for item in value)
    elif kind == 'encut':
        if isinstance(value, str) and value.lower() in ('auto', 'auto_enmax'):
            return
        return _validate(value, field('', 'number', minimum=1), label)
    else:
        valid = isinstance(value, str) and len(value) <= 4096 and not CONTROL.search(value) and (
            value in choices if choices else bool(value.strip()))
    if not valid:
        hint = '、'.join(choices) if choices else {'mesh': '三个正整数', 'bool': '开关值', 'int': '整数',
                'number': '有效数字', 'integers': '整数列表', 'strings': '文本列表'}.get(kind, '有效文本')
        if minimum is not None and kind in ('int', 'number', 'integers'):
            hint += f'（至少 {minimum:g}）'
        raise ValueError(f'{label} 应填写{hint}。')


def _validate_incar(key, value):
    desc = PROFILE_FIELDS.get(key.lower())
    if desc:
        _validate(value, desc, key.upper())
    elif type(value) is bool:
        return
    elif type(value) in (int, float):
        _validate(value, field('', 'number'), key.upper())
    else:
        _validate(value, field(''), key.upper())


def _update_entries(updates, raw, current):
    entries = {}
    for section, values in updates.items():
        if not values or len(values) > 256:
            raise ValueError('请提交实际修改的配置项。')
        profile = section.removeprefix('vasp.profiles.')
        is_profile = section != profile and profile in current.vasp_profiles and BARE_KEY.fullmatch(profile)
        descriptors = {item['key']: item for item in FIELDS.get(section, ())}
        if not (descriptors or section in MAP_FIELDS or is_profile):
            raise ValueError(f'此表单不支持编辑 {section}。')
        target = _section(raw, section)
        if is_profile and not target:
            # Defining a profile replaces the built-in table in load_config.
            entries.update({(section, key): value for key, value in current.vasp_profiles[profile].items()})
        seen = {key.lower(): key for key in target} if is_profile else {}
        for key, value in values.items():
            if not BARE_KEY.fullmatch(key) or any(word in key.lower() for word in ('password', 'api_key', 'token', 'secret')):
                raise ValueError(f'无效的配置项名称：{key}')
            if is_profile:
                existing = seen.get(key.lower(), key)
                if existing != key:
                    raise ValueError(f'{key} 已存在（配置文件中的名称为 {existing}）。')
                seen[key.lower()] = key
                _validate_incar(key, value)
            else:
                desc = descriptors.get(key) if descriptors else MAP_FIELDS[section][1]
                if desc is None:
                    raise ValueError(f'未知配置项：{section}.{key}')
                _validate(value, desc, f'{section}.{key}')
            entries[section, key] = value
    return entries


def _section(doc, section):
    for key in section.split('.'):
        doc = doc.setdefault(key, {})
        if not isinstance(doc, dict):
            raise ValueError(f'{section} 不是可编辑的 TOML 表。')
    return doc


@contextmanager
def _write_lock(root):
    directory = path_for(root, '.surfacekit-web', allow_private=True)
    directory.mkdir(exist_ok=True)
    with (directory / 'workflow-config.lock').open('a+b') as lock:
        if os.name == 'nt':
            import msvcrt
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        yield


def save_config(root, revision, updates):
    path = _config_path(root)
    with _write_lock(root):
        original = _bytes(path)
        if _revision(original) != revision:
            return {'conflict': True}
        source = original if original is not None else DEFAULT_CONFIG_TEXT.encode('utf-8')
        raw = tomllib.loads(source.decode('utf-8'))
        entries = _update_entries(updates, deepcopy(raw), load_config(path))
        expected = deepcopy(raw)
        for (section, key), value in entries.items():
            _section(expected, section)[key] = value
        with tempfile.NamedTemporaryFile(dir=path.parent, prefix='.surfacekit-editor-config-', delete=False) as handle:
            temporary = Path(handle.name)
        try:
            temporary.write_bytes(source)
            try:
                update_config_values(temporary, entries)
                data = _bytes(temporary)
                if tomllib.loads(data.decode('utf-8')) != expected:
                    raise ValueError('TOML 写入校验失败')
                config = load_config(temporary)
            except (ValueError, TypeError) as exc:
                raise ValueError('无法安全更新 workflow.toml。请检查目标项是否使用了行内表、跨行值或非标准表头。'
                                 f'详细信息：{exc}') from exc
            for section in {section for section, _ in entries if section.startswith('vasp.profiles.')}:
                profile = section.removeprefix('vasp.profiles.')
                values = {key.lower(): value for key, value in config.vasp_profiles[profile].items()}
                if str(values.get('kpoints_mode', '')).strip().lower() == 'manual':
                    mesh = values.get('kmesh')
                    _validate(mesh, PROFILE_FIELDS['kmesh'], f'{profile} 的 K 点网格')
                    axis = str(values.get('vacuum_axis', 'auto')).strip().lower()
                    if axis != 'auto' and ('surface' in profile.lower() or 'adsorption' in profile.lower()):
                        from surface_workflow.vasp import _parse_axis_index
                        if mesh[_parse_axis_index(axis)] != 1:
                            raise ValueError(f'{profile} 真空方向的 K 点数必须为 1。')
            if _bytes(path) != original:
                return {'conflict': True}
            if original is not None:
                temporary.chmod(stat.S_IMODE(path.stat().st_mode))
            with temporary.open('rb+') as handle:
                os.fsync(handle.fileno())
            os.replace(temporary, path)
            return _snapshot(path, data, config)
        finally:
            temporary.unlink(missing_ok=True)
