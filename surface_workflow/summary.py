from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from .db import to_jsonable


def write_workflow_json(path: str | Path, payload: dict[str, Any]) -> Path:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(to_jsonable(payload), ensure_ascii=False, indent=2, sort_keys=True), encoding="utf-8")
    return out


def append_summary_csv(path: str | Path, row: dict[str, Any]) -> Path:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    exists = out.exists()
    with out.open("a", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(row.keys()))
        if not exists:
            writer.writeheader()
        writer.writerow({k: json.dumps(to_jsonable(v), ensure_ascii=False) if isinstance(v, (dict, list, tuple)) else v for k, v in row.items()})
    return out
