"""Small dependency-free validation helpers shared with the Snakefile."""
import csv
import re
from pathlib import Path

def samples(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"sample", "fastq"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: required columns {sorted(required)}")
        rows = list(reader)
    if not rows:
        raise ValueError("Empty sample sheet")
    result = {}
    for row in rows:
        key = row["sample"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", key) or "__" in key:
            raise ValueError(f"Unsafe sample ID (also disallow __): {key}")
        if key in result or any(not row[k].strip() for k in required):
            raise ValueError(f"Duplicate sample or empty required value: {key}")
        result[key] = row
    return result

def matrix_files(folder):
    return [str(Path(folder) / n) for n in
            ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz", "transcript_gene.tsv", "qc.json")]

def validate_config(c):
    for key in ("samples","results","reference","resources","quantification","alignment","flair","sqanti","blaze","sashimi"):
        if key not in c:
            raise ValueError(f"Missing config key: {key}")
    if not c["results"] or Path(c["results"]) == Path("."):
        raise ValueError("results must be a dedicated subdirectory")
    for k, v in c["resources"].items():
        if v["threads"] < 1 or v["mem_mb"] < 1:
            raise ValueError(f"Invalid resources: {k}")
    quant = c["quantification"]
    if quant.get("engine") not in ("legacy", "optimized"):
        raise ValueError("quantification.engine must explicitly be legacy or optimized; migrate old flat settings")
    stale = set(quant) - {"engine", "quantify_unfiltered", "legacy", "optimized"}
    if stale:
        raise ValueError(f"Obsolete/unknown quantification settings: {sorted(stale)}; use the engine-specific section")
    if quant["engine"] == "legacy":
        q = quant["legacy"]
        constants = {"min_frac_for_support": 0.9, "min_cov_for_ambiguous": 0.8,
                     "umi_editdistance_exclusive": 2, "has_umi": True}
        if q.get("hardcoded") != constants:
            raise ValueError("legacy.hardcoded is read-only: original >0.9, >0.8, editdistance<2, has_UMI=True")
        if not re.fullmatch(r"[0-9a-fA-F]{64}", q.get("source_sha256", "")):
            raise ValueError("legacy.source_sha256 must contain the original script checksum")
        if not isinstance(q["min_sup_reads"], int) or q["min_sup_reads"] < 0:
            raise ValueError("legacy.min_sup_reads must be a nonnegative integer")
        cov_keys = ("min_tr_coverage", "min_read_coverage")
    else:
        q = quant["optimized"]
        cov_keys = ("support_transcript_coverage", "min_transcript_coverage", "min_read_coverage")
        if q["min_support_reads"] < 1 or q["umi_method"] not in ("exact", "directional", "none"):
            raise ValueError("Invalid optimized quantification settings")
        if q["ambiguous_policy"] not in ("discard", "best") or q["umi_edit_distance"] < 0:
            raise ValueError("Invalid optimized ambiguity/UMI settings")
    for k in cov_keys:
        if not 0 <= q[k] <= 1:
            raise ValueError(f"{k} must be in [0,1]")
    for library in ("reference", "assembled", "flair_all"):
        mask = c["alignment"]["exclude_flags"][library]
        if not isinstance(mask, int) or mask < 0:
            raise ValueError(f"Invalid alignment.exclude_flags.{library}")
    if not c["sashimi"].get("config") or "sashimi" not in c["resources"]:
        raise ValueError("sashimi.config and resources.sashimi are required")

def validate_sashimi(settings, sample_ids):
    if not isinstance(settings, dict) or not isinstance(settings.get("enabled"), bool):
        raise ValueError("sashimi.enabled must be true/false")
    formats = settings.get("formats")
    if not isinstance(formats, list) or not formats or len(formats) != len(set(formats)) or set(formats) - {"svg", "pdf", "png"}:
        raise ValueError("sashimi.formats must be unique svg/pdf/png values")
    plots = settings.get("plots")
    if not isinstance(plots, dict):
        raise ValueError("sashimi.plots must be a mapping")
    if settings["enabled"] and not plots:
        raise ValueError("sashimi.enabled=true requires at least one plot")
    for name, plot in plots.items():
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or "__" in name:
            raise ValueError(f"Unsafe sashimi plot ID: {name}")
        if not isinstance(plot, dict) or plot.get("mode") not in ("gene", "transcript") or not plot.get("target"):
            raise ValueError(f"Invalid sashimi mode/target: {name}")
        groups = plot.get("groups")
        if not isinstance(groups, list) or not groups:
            raise ValueError(f"Sashimi plot requires groups: {name}")
        for group in groups:
            if not isinstance(group, dict) or not group.get("label") or not group.get("color"):
                raise ValueError(f"Sashimi group requires label/color: {name}")
            selected = group.get("samples")
            if not isinstance(selected, list) or not selected or len(set(selected)) != len(selected) or set(selected) - set(sample_ids):
                raise ValueError(f"Sashimi group has empty, duplicate or unknown samples: {name}")
            if settings["enabled"] and group.get("cell_types") and not settings.get("cells_tsv"):
                raise ValueError("cell_types requires external sashimi.cells_tsv; R downstream is absent")
