from __future__ import annotations

from pathlib import Path

from .config import WorkflowConfig, load_config
from .db import WorkflowDB


PROJECT_DIRS = ("inputs", "generated", "runs", "analysis", ".swf")
CONFIGURED_ROOTS = {
    "inputs": "inputs_root",
    "generated": "generated_root",
    "runs": "runs_root",
    "analysis": "analysis_root",
}


class Project:
    def __init__(self, root: str | Path = ".", config: WorkflowConfig | None = None):
        self.root = Path(root).resolve()
        self.config = config or load_config(self.root / "workflow.toml")

    @property
    def db_path(self) -> Path:
        return self.root / ".swf" / "workflow.sqlite"

    def resolve_configured_path(self, value: str | Path) -> Path:
        path = Path(str(value)).expanduser()
        if path.is_absolute():
            return path.resolve()
        return (self.root / path).resolve()

    @property
    def inputs_root(self) -> Path:
        return self.resolve_configured_path(self.config.inputs_root)

    @property
    def generated_root(self) -> Path:
        return self.resolve_configured_path(self.config.generated_root)

    @property
    def runs_root(self) -> Path:
        return self.resolve_configured_path(self.config.runs_root)

    @property
    def analysis_root(self) -> Path:
        return self.resolve_configured_path(self.config.analysis_root)

    @property
    def material_library_root(self) -> Path:
        return self.resolve_configured_path(self.config.material_library)

    @property
    def mp_library_root(self) -> Path:
        return self.resolve_configured_path(self.config.mp_library)

    def ensure_layout(self) -> None:
        for dirname in PROJECT_DIRS:
            self.path(dirname).mkdir(parents=True, exist_ok=True)
        WorkflowDB(self.db_path).close()

    def db(self) -> WorkflowDB:
        self.ensure_layout()
        return WorkflowDB(self.db_path)

    def path(self, *parts: str) -> Path:
        if parts and parts[0] in CONFIGURED_ROOTS:
            root = self.resolve_configured_path(getattr(self.config, CONFIGURED_ROOTS[parts[0]]))
            return root.joinpath(*parts[1:])
        return self.root.joinpath(*parts)
