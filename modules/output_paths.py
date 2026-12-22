"""Where runtime output goes. Output is never written inside the source checkout.

Default root, first match wins:
  1. $PIPELINE_OUTPUT_DIR
  2. source checkout:  <directory next to the checkout>/pipeline_output   (e.g. ~/work/pipeline -> ~/work/pipeline_output)
  3. pip-installed:    ~/pathogen_retrieval_output

A run's output directory is, first match wins: --output-dir (relative paths are relative to the current directory),
`output.base_dir` in a config/profile (a relative path is placed under the default root, so profiles can say
`salmonella-europe-2022`), otherwise the default root itself. A resolved directory inside the source checkout is
refused unless PIPELINE_ALLOW_OUTPUT_IN_SOURCE=1 (used by the tests' own temporary trees, never needed otherwise).
"""
from __future__ import annotations

import os
from pathlib import Path

ENV_OUTPUT = "PIPELINE_OUTPUT_DIR"
ENV_ALLOW = "PIPELINE_ALLOW_OUTPUT_IN_SOURCE"


class OutputLocationError(ValueError):
    pass


def source_root() -> Path:
    """The directory that holds pipeline.py and modules/."""
    return Path(__file__).resolve().parents[1]


def _installed() -> bool:
    return any(p in ("site-packages", "dist-packages") for p in source_root().parts)


def default_output_root(env: dict | None = None) -> Path:
    env = os.environ if env is None else env
    if env.get(ENV_OUTPUT):
        return Path(env[ENV_OUTPUT]).expanduser().resolve()
    if _installed():
        return (Path.home() / "pathogen_retrieval_output").resolve()
    return (source_root().parent / "pipeline_output").resolve()


def _inside(path: Path, parent: Path) -> bool:
    try:
        path.relative_to(parent)
        return True
    except ValueError:
        return False


def resolve_output_dir(cli_value=None, config_value=None, *, env: dict | None = None, cwd: Path | None = None) -> Path:
    """Absolute output directory for one run (see the module docstring); raises OutputLocationError if inside the source."""
    env = os.environ if env is None else env
    cwd = Path(cwd) if cwd else Path.cwd()
    if cli_value:
        p = Path(str(cli_value)).expanduser()
        p = p if p.is_absolute() else cwd / p
    elif config_value:
        p = Path(str(config_value)).expanduser()
        p = p if p.is_absolute() else default_output_root(env) / p
    else:
        p = default_output_root(env)
    p = p.resolve()
    if _inside(p, source_root()) and str(env.get(ENV_ALLOW, "")).lower() not in ("1", "true", "yes"):
        raise OutputLocationError(
            f"Output directory {p} is inside the source checkout {source_root()}. Runtime data must stay out of the "
            f"repository: choose --output-dir elsewhere or set {ENV_OUTPUT} (default: {default_output_root(env)}).")
    return p


def apply(config: dict, cli_value=None, *, env: dict | None = None) -> Path:
    """Resolve and store the absolute output directory in config['output']['base_dir']; returns it."""
    out = config.setdefault("output", {})
    p = resolve_output_dir(cli_value, out.get("base_dir"), env=env)
    out["base_dir"] = str(p)
    return p
