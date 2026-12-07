"""Checks for R-independent sashimi configuration and splice parsing."""
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from common import validate_sashimi
from sashimi import cigar_intervals, models, snap


def test_default_sashimi_is_optional():
    settings = yaml.safe_load((ROOT / "config" / "sashimi.yaml").read_text(encoding="utf-8"))
    assert settings["enabled"] is False
    assert settings["cells_tsv"] is None
    validate_sashimi(settings, ["S1"])


def test_sample_plot_needs_no_r_annotation():
    settings = dict(enabled=True, formats=["svg"], cells_tsv=None,
                    plots={"gene1": dict(mode="gene", target="G1", groups=[dict(label="S1", samples=["S1"], color="#0072B2")])})
    validate_sashimi(settings, ["S1"])
    settings["plots"]["gene1"]["groups"][0]["cell_types"] = ["Epithelial"]
    with pytest.raises(ValueError, match="cells_tsv"):
        validate_sashimi(settings, ["S1"])
    settings["cells_tsv"] = "external/cells.tsv"
    validate_sashimi(settings, ["S1"])


def test_sashimi_models_and_splice_cigar(tmp_path):
    gtf = tmp_path / "models.gtf"
    gtf.write_text('chr1\tx\texon\t101\t120\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
                   'chr1\tx\texon\t171\t190\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
    assert models(gtf)["T1"]["exons"] == [(100, 120), (170, 190)]
    blocks, junctions = cigar_intervals(100, [(0, 20), (3, 50), (0, 20)], 20)
    assert blocks == [(100, 120), (170, 190)]
    assert junctions == [(120, 170)]
    assert snap((121, 169), {(120, 170)}, 2) == (120, 170)
