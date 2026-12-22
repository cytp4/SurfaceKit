"""Manual study snapshots. Never publish POTCAR text or change workflow.toml."""

from __future__ import annotations

from dataclasses import replace
from typing import Literal
import hashlib
import math
import re

from pydantic import BaseModel, ConfigDict, Field, model_validator
from . import files
from ..config import load_config
from ..vasp import choose_potcar_folder, effective_potcar_root, round_encut

Key = Literal['encut', 'ediff', 'ediffg', 'ispin', 'kspacing', 'sigma']


class Values(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False, strict=True)
    encut: int | None = Field(default=None, gt=0)
    ediff: float | None = Field(default=None, gt=0)
    ediffg: float | None = None
    ispin: Literal[1, 2] | None = None
    kspacing: float | None = Field(default=None, gt=0)
    sigma: float | None = Field(default=None, gt=0)


class Thresholds(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    encut: float = Field(default=10, gt=0)
    kpoints: float = Field(default=10, gt=0)


class Settings(BaseModel):
    model_config = ConfigDict(extra='forbid')
    thresholds: Thresholds = Field(default_factory=Thresholds)
    values: Values = Field(default_factory=Values)
    auto: bool = True
    locks: list[Key] = Field(default_factory=list, max_length=6)

    @model_validator(mode='after')
    def valid(self):
        if not self.auto and self.values.encut is None:
            raise ValueError('请填写手动 ENCUT。')
        if self.auto and 'encut' in self.locks:
            raise ValueError('请先确定 ENCUT 的数值再锁定。')
        if any(getattr(self.values, key) is None for key in self.locks):
            raise ValueError('请先填写参数值再锁定。')
        return self


def demo_structure(key):
    from ase.build import fcc111, add_adsorbate, bulk
    from ase.io.vasp import write_vasp
    from io import StringIO

    atoms = (
        bulk('Ag', 'fcc', a=4.10, cubic=True)
        if key == 'ag_bulk'
        else fcc111('Ag', (4, 4, 4), a=4.10, vacuum=6.0)
    )
    if key == 'pag111':
        add_adsorbate(atoms, 'P', 2.0, 'ontop', offset=(1, 2))
    buf = StringIO()
    write_vasp(buf, atoms, direct=False)
    return buf.getvalue().encode()


def demo_settings(key):
    if key in ('pag111', 'ag111'):
        return Settings(values=Values(ediff=1e-5, ediffg=-0.02, ispin=1, kspacing=0.25, sigma=0.1))
    return Settings()


def _read(path, symbols, label):
    if not path.is_file():
        raise ValueError('找不到匹配的 POTCAR。')
    digest = hashlib.sha256()
    values, titles, vrh = [], [], []
    with path.open('rb') as handle:
        for raw in handle:
            digest.update(raw)
            if not any(key in raw for key in (b'ENMAX', b'TITEL', b'VRHFIN')):
                continue
            line = raw.decode('ascii', errors='ignore')
            for item in re.findall(r'\bENMAX\s*=\s*([^;\s]+)', line):
                try:
                    value = float(item.replace('D', 'E').replace('d', 'e'))
                except ValueError:
                    raise ValueError('ENMAX 格式无效。') from None
                if not math.isfinite(value) or value <= 0:
                    raise ValueError('ENMAX 必须为有限正数。')
                values.append(value)
            title = re.search(r'\bTITEL\s*=\s*(?:\S+\s+)?([A-Z][a-z]?)(?:_|\s|$)', line)
            if title:
                titles.append(title.group(1))
            element = re.search(r'\bVRHFIN\s*=\s*([A-Z][a-z]?)\s*:', line)
            if element:
                vrh.append(element.group(1))
    if len(values) != len(symbols) or any(order and order != symbols for order in (titles, vrh)):
        raise ValueError('POTCAR 的元素顺序或 ENMAX 数量与当前结构不符。')
    return [
        dict(
            element=symbol,
            enmax=value,
            source=label,
            sha256=digest.hexdigest(),
            verified=bool(titles or vrh),
        )
        for symbol, value in zip(symbols, values)
    ]


def _library(root, symbols, paths=None):
    config_path = files.path_for(root, 'workflow.toml')
    if not config_path.is_file():
        raise ValueError('请在结构目录放置匹配的 POTCAR，或配置工作目录的赝势库。')
    cfg = load_config(config_path)
    base = effective_potcar_root(cfg).expanduser()
    if not base.is_absolute():
        base = root / base
    base = base.resolve()
    files.check_credential_directory(base)
    cfg = replace(cfg, potcar_root=base, potcar_pbe_root=base, potcar_lda_root=base)
    rows = []
    for symbol in symbols:
        folder = choose_potcar_folder(symbol, cfg)
        path = (base / folder / 'POTCAR').resolve()
        if not path.is_relative_to(base) or path.name != 'POTCAR':
            raise ValueError('请核对赝势库路径。')
        if paths is not None:
            paths.append(path)
        rows.extend(_read(path, [symbol], cfg.potcar_family + '/' + folder))
    return rows


def recommend(root, symbols, source, *, paths=None):
    # Read on the project host. The path is derived from the imported structure.
    missing = '没有匹配的 POTCAR，自动 ENCUT 待读取。'
    if not symbols:
        return dict(rows=[], suggested=None, message='没有可识别的元素。')
    try:
        candidate = files.path_for(root, source) if source else None
        if candidate and candidate.is_file():
            if candidate.name != 'POTCAR':
                raise ValueError('请核对 POTCAR 路径。')
            try:
                rows = _read(candidate, symbols, source)
                if paths is not None:
                    paths.append(candidate)
            except ValueError:
                if not (root / 'workflow.toml').is_file():
                    raise
                rows = _library(root, symbols, paths)
                return dict(
                    rows=rows,
                    suggested=round_encut(max(row['enmax'] for row in rows), 50),
                    message='源目录 POTCAR 无法匹配，已按当前元素从配置的赝势库读取。',
                )
        else:
            rows = _library(root, symbols, paths)
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as exc:
        if isinstance(exc, ValueError) and str(exc).startswith(('请', 'ENMAX', 'POTCAR')):
            missing = str(exc)
        return dict(rows=[], suggested=None, message=missing)
    maximum = max(row['enmax'] for row in rows)
    return dict(
        rows=rows,
        suggested=round_encut(maximum, 50),
        message=(
            '' if all(row['verified'] for row in rows) else '部分 POTCAR 缺少元素标识，请核对分组顺序。'
        ),
    )


def settings_for(version):
    return Settings.model_validate((version or {}).get('settings') or {})


def snapshot_settings(previous, requested, unlocked, recommendation, template=None):
    prior = settings_for(previous) if previous else demo_settings(template)
    current = (requested or prior).model_copy(deep=True)
    for key in prior.locks:
        if key not in unlocked and (
            key not in current.locks or getattr(current.values, key) != getattr(prior.values, key)
        ):
            raise ValueError('请先明确解锁 ' + key.upper() + '。')
    if current.auto:
        current.values.encut = recommendation['suggested']
    changes = []
    if previous:
        for key in Values.model_fields:
            before, after = getattr(prior.values, key), getattr(current.values, key)
            if (
                before != after
                or (key == 'encut' and prior.auto != current.auto)
                or ((key in prior.locks) != (key in current.locks))
            ):
                changes.append(
                    dict(
                        key=key,
                        before=before,
                        after=after,
                        wasLocked=key in prior.locks,
                        locked=key in current.locks,
                        wasAuto=prior.auto if key == 'encut' else False,
                        auto=current.auto if key == 'encut' else False,
                    )
                )
        for key in Thresholds.model_fields:
            before, after = getattr(prior.thresholds, key), getattr(current.thresholds, key)
            if before != after:
                changes.append(dict(key=key + '_threshold', before=before, after=after))
    return current.model_dump(), changes
