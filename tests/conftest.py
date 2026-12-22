import importlib.util
import sys
from pathlib import Path

# The project directory is itself the `pipeline` package (legacy tests import `pipeline.pipeline`), and the adapter
# tests import `modules.*` directly. Make both resolvable whatever the checkout directory is called (a GitHub
# clone is named after the repository, not "pipeline") and whatever the working directory is.
ROOT = Path(__file__).resolve().parents[1]
if ROOT.name == "pipeline":
    if str(ROOT.parent) not in sys.path:
        sys.path.insert(0, str(ROOT.parent))
elif "pipeline" not in sys.modules:
    spec = importlib.util.spec_from_file_location("pipeline", ROOT / "__init__.py", submodule_search_locations=[str(ROOT)])
    module = importlib.util.module_from_spec(spec)
    sys.modules["pipeline"] = module
    spec.loader.exec_module(module)
if str(ROOT) not in sys.path:
    sys.path.append(str(ROOT))


import pytest


@pytest.fixture(autouse=True)
def _runtime_output_outside_checkout(tmp_path_factory, monkeypatch):
    """Tests must never write next to (or inside) the checkout: give every test a throw-away default output root."""
    monkeypatch.setenv("PIPELINE_OUTPUT_DIR", str(tmp_path_factory.mktemp("pipeline_output")))
