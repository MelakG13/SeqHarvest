"""Runtime output must live outside the source checkout."""
from pathlib import Path

import pytest

from modules import output_paths as op


def test_default_root_is_a_sibling_of_the_checkout_not_inside(monkeypatch):
    monkeypatch.delenv(op.ENV_OUTPUT, raising=False)
    root = op.default_output_root()
    assert root == op.source_root().parent / "pipeline_output" or op._installed()
    assert not root.is_relative_to(op.source_root())


def test_env_variable_sets_the_root(tmp_path, monkeypatch):
    monkeypatch.setenv(op.ENV_OUTPUT, str(tmp_path / "o"))
    assert op.default_output_root() == (tmp_path / "o").resolve()
    assert op.resolve_output_dir() == (tmp_path / "o").resolve()


def test_precedence_cli_over_config_over_default(tmp_path):
    env = {op.ENV_OUTPUT: str(tmp_path / "root")}
    assert op.resolve_output_dir(str(tmp_path / "cli"), "cfg", env=env) == (tmp_path / "cli").resolve()
    assert op.resolve_output_dir(None, "cfg", env=env) == (tmp_path / "root" / "cfg").resolve()   # relative config value -> under the root
    assert op.resolve_output_dir(None, str(tmp_path / "abs"), env=env) == (tmp_path / "abs").resolve()
    assert op.resolve_output_dir("rel", None, env=env, cwd=tmp_path) == (tmp_path / "rel").resolve()   # CLI relative -> cwd


@pytest.mark.parametrize("where", ["results", "short_reads", "x/y"])
def test_output_inside_the_checkout_is_refused(where):
    with pytest.raises(op.OutputLocationError, match="inside the source checkout"):
        op.resolve_output_dir(str(op.source_root() / where), env={})
    with pytest.raises(op.OutputLocationError):
        op.resolve_output_dir(where, None, env={}, cwd=op.source_root())


def test_override_exists_for_the_checkouts_own_tests(tmp_path):
    p = op.resolve_output_dir(str(op.source_root() / "x"), env={op.ENV_ALLOW: "1"})
    assert p == (op.source_root() / "x").resolve()


def test_apply_writes_an_absolute_base_dir(tmp_path):
    cfg = {"output": {"base_dir": None}}
    out = op.apply(cfg, None, env={op.ENV_OUTPUT: str(tmp_path)})
    assert cfg["output"]["base_dir"] == str(out) == str(tmp_path.resolve())
    cfg2 = {}
    op.apply(cfg2, str(tmp_path / "z"), env={})
    assert Path(cfg2["output"]["base_dir"]).is_absolute()


def test_shipped_config_and_profiles_do_not_point_into_the_repo():
    import glob, yaml
    for f in ["config.yaml", *glob.glob(str(op.source_root() / "profiles" / "*.yaml"))]:
        f = f if Path(f).is_absolute() else op.source_root() / f
        base = (yaml.safe_load(open(f)) or {}).get("output", {}).get("base_dir")
        assert base is None or not str(base).startswith(("results", "short_reads", "./")), (f, base)


def test_genomes_dry_run_refuses_in_repo_output(capsys):
    from modules.adapters import workflow
    args = workflow.build_parser().parse_args(["--organism", "X", "--output-dir", str(op.source_root() / "results")])
    with pytest.raises(op.OutputLocationError):
        workflow.load_config(args)
