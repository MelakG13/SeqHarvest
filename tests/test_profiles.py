from pathlib import Path

from pipeline.pipeline import _load_config


def test_acinetobacter_africa_profile_is_worldwide_and_exhaustive():
    profile = Path(__file__).parents[1] / "profiles" / "acinetobacter-africa.yaml"
    config = _load_config(profile)

    assert config["organism"]["names"] == ["Acinetobacter baumannii"]
    assert config["organism"]["taxids"] == [470]
    assert config["geography"]["continent"] == "Africa"
    assert config["geography"]["countries"] == []
    assert Path(config["geography"]["publication_evidence_file"]).is_file()
    assert set(config["search"]["sources"]) == {"ENA", "NCBI"}
    assert config["search"]["library_strategy"] == "WGS"
    assert config["search"]["library_layout"] == "ANY"
    assert config["search"]["platforms"] == []
    assert config["search"]["max_results"] is None
    assert config["search"]["discovery_mode"] == "exhaustive"
    assert not any(
        config["filters"].get(f"{date_type}_date_{bound}")
        for date_type in ("collection", "submission", "release", "update")
        for bound in ("from", "to")
    )
