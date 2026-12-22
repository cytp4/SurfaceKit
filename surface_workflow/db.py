from __future__ import annotations

import json
import sqlite3
from dataclasses import asdict, is_dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


SCHEMA = """
CREATE TABLE IF NOT EXISTS tasks (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    task_type TEXT NOT NULL,
    name TEXT NOT NULL,
    status TEXT NOT NULL,
    input_path TEXT,
    output_path TEXT,
    job_id TEXT,
    parameters_json TEXT NOT NULL DEFAULT '{}',
    metrics_json TEXT NOT NULL DEFAULT '{}',
    created_at TEXT NOT NULL,
    updated_at TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_tasks_type_status ON tasks(task_type, status);
CREATE INDEX IF NOT EXISTS idx_tasks_output_path ON tasks(output_path);
"""


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def to_jsonable(value: Any) -> Any:
    if is_dataclass(value):
        return to_jsonable(asdict(value))
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): to_jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_jsonable(v) for v in value]
    return value


class WorkflowDB:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.conn = sqlite3.connect(self.path)
        self.conn.row_factory = sqlite3.Row
        try:
            self.conn.executescript(SCHEMA)
        except sqlite3.OperationalError as exc:
            self.conn.close()
            if "disk I/O error" not in str(exc) or not self._can_recover_zero_byte_db():
                raise
            self._remove_incomplete_db_files()
            self.conn = sqlite3.connect(self.path)
            self.conn.row_factory = sqlite3.Row
            self.conn.executescript(SCHEMA)
        self.conn.commit()

    def _can_recover_zero_byte_db(self) -> bool:
        return self.path.exists() and self.path.stat().st_size == 0

    def _remove_incomplete_db_files(self) -> None:
        for suffix in ("", "-journal", "-wal", "-shm"):
            candidate = Path(f"{self.path}{suffix}")
            if candidate.exists():
                candidate.unlink()

    def close(self) -> None:
        self.conn.close()

    def record_task(
        self,
        task_type: str,
        name: str,
        status: str,
        input_path: str | Path | None = None,
        output_path: str | Path | None = None,
        job_id: str | None = None,
        parameters: dict[str, Any] | None = None,
        metrics: dict[str, Any] | None = None,
    ) -> int:
        ts = now_utc()
        cur = self.conn.execute(
            """
            INSERT INTO tasks (
                task_type, name, status, input_path, output_path, job_id,
                parameters_json, metrics_json, created_at, updated_at
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                task_type,
                name,
                status,
                str(input_path) if input_path is not None else None,
                str(output_path) if output_path is not None else None,
                job_id,
                json.dumps(to_jsonable(parameters or {}), ensure_ascii=False, sort_keys=True),
                json.dumps(to_jsonable(metrics or {}), ensure_ascii=False, sort_keys=True),
                ts,
                ts,
            ),
        )
        self.conn.commit()
        return int(cur.lastrowid)

    def list_tasks(self, limit: int = 50, task_type: str | None = None) -> list[dict[str, Any]]:
        if task_type:
            rows = self.conn.execute(
                "SELECT * FROM tasks WHERE task_type = ? ORDER BY id DESC LIMIT ?",
                (task_type, limit),
            ).fetchall()
        else:
            rows = self.conn.execute("SELECT * FROM tasks ORDER BY id DESC LIMIT ?", (limit,)).fetchall()
        return [dict(row) for row in rows]
