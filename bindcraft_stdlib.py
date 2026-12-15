"""Pure-stdlib entry point for loading lightweight repository modules.

Use this module instead of ``import functions.<name>`` whenever a script,
coordinator, linter, or test must load pure-stdlib helpers without triggering
``functions/__init__.py`` (which eagerly imports NumPy, pandas, matplotlib, and
GPU/scientific backends).
"""
import importlib.util
import os
from pathlib import Path
import sys
from types import ModuleType

REPO_ROOT: Path = Path(__file__).resolve().parent


def load_stdlib_module(
    module_name: str,
    relative_path: str | os.PathLike[str],
    *,
    repo_root: str | os.PathLike[str] | None = None,
    reload: bool = False,
) -> ModuleType:
    """Load a pure-stdlib module by path with proper ``sys.modules`` registration."""
    root = Path(repo_root).resolve() if repo_root is not None else REPO_ROOT
    full_path = (root / relative_path).resolve()
    if not reload and module_name in sys.modules:
        existing = sys.modules[module_name]
        existing_file = getattr(existing, "__file__", None)
        if existing_file is not None and Path(existing_file).resolve() == full_path:
            return existing
    spec = importlib.util.spec_from_file_location(module_name, full_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not create module spec for {full_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = mod
    try:
        spec.loader.exec_module(mod)
    except Exception:
        sys.modules.pop(module_name, None)
        raise
    return mod


def load_contracts(*, repo_root: str | os.PathLike[str] | None = None) -> ModuleType:
    """Load ``functions/contracts.py`` without importing ``functions/__init__.py``."""
    return load_stdlib_module("_bindcraft_contracts", "functions/contracts.py", repo_root=repo_root)


def load_campaign_state(*, repo_root: str | os.PathLike[str] | None = None) -> ModuleType:
    """Load ``functions/campaign_state.py`` without importing ``functions/__init__.py``."""
    return load_stdlib_module("_bindcraft_campaign_state", "functions/campaign_state.py", repo_root=repo_root)


def load_design_workers(*, repo_root: str | os.PathLike[str] | None = None) -> ModuleType:
    """Load ``functions/design_workers.py`` without importing ``functions/__init__.py``."""
    return load_stdlib_module("_bindcraft_design_workers", "functions/design_workers.py", repo_root=repo_root)


def load_trajectory_scheduler(*, repo_root: str | os.PathLike[str] | None = None) -> ModuleType:
    """Load ``functions/trajectory_scheduler.py`` without importing ``functions/__init__.py``."""
    return load_stdlib_module(
        "_bindcraft_trajectory_scheduler", "functions/trajectory_scheduler.py", repo_root=repo_root
    )


def load_mol1_utils(*, repo_root: str | os.PathLike[str] | None = None) -> ModuleType:
    """Load ``functions/mol1_utils.py`` without importing ``functions/__init__.py``."""
    return load_stdlib_module("_bindcraft_mol1_utils", "functions/mol1_utils.py", repo_root=repo_root)
