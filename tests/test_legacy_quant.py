"""Regression tests against untouched quant_tr.py.

Fake alignment records exercise the ORIGINAL Python functions; these are not
tests of real BAM I/O or substitutes for comparison with the article's BAMs.
"""
import csv
import gzip
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import types

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from common import validate_config
from quantify_legacy import ORIGINAL_SHA256, convert_legacy_tsv, run_legacy


def levenshtein(a, b):
    previous = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        current = [i]
        for j, y in enumerate(b, 1):
            current.append(min(current[-1]+1, previous[j]+1, previous[j-1]+(x != y)))
        previous = current
    return previous[-1]


class Record:
    def __init__(self, name, tr="A", tc=1.0, rc=1.0, mapq=60, score=100,
                 unmapped=False, flag=0):
        self.query_name = name
        self.reference_name = tr
        self.reference_start = 0
        self.reference_end = round(tc*100)
        self.query_alignment_length = round(rc*100)
        self.mapping_quality = mapq
        self.score = score
        self.is_unmapped = unmapped
        self.flag = flag
    def infer_read_length(self):
        return 100
    def get_tag(self, tag):
        return {"AS": self.score, "CB": "TAG_BARCODE", "UB": "TAG_UMI"}[tag]


@pytest.fixture
def original(monkeypatch, tmp_path):
    stream = []
    class Bam:
        def fetch(self, until_eof=False):
            return iter(stream)
    monkeypatch.setitem(sys.modules, "pysam", types.SimpleNamespace(AlignmentFile=lambda *a, **k: Bam()))
    monkeypatch.setitem(sys.modules, "numpy", types.ModuleType("numpy"))
    monkeypatch.setitem(sys.modules, "editdistance", types.SimpleNamespace(eval=levenshtein))
    spec = importlib.util.spec_from_file_location("paper_quant_original", ROOT / "quant_tr.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    fai = tmp_path / "reference.fa.fai"
    fai.write_text("A\t100\t0\t100\t101\nB\t100\t0\t100\t101\n")
    def quantify(records, **kw):
        stream[:] = records
        return module.parse_realigned_bam("fake.bam", str(fai), **kw)
    return module, quantify, stream, fai


def support(tr="A", count=6, tc=1.0):
    return [Record(f"SUP_{'AAAA' if tr=='A' else 'CCCC'}#{tr}{i}", tr=tr, tc=tc) for i in range(count)]


@pytest.mark.parametrize("n,coverage,retained", [(5,1.0,False),(6,.9,False),(6,.91,True)])
def test_original_strict_support_boundaries(original, n, coverage, retained):
    _, quantify, _, _ = original
    counts, _, kept = quantify(support(count=n, tc=coverage))
    assert ("A" in kept) == retained
    assert bool(counts) == retained


@pytest.mark.parametrize("tc,accepted", [(.8,False),(.81,True)])
def test_original_ambiguous_strict_point_eight(original, tc, accepted):
    _, quantify, _, _ = original
    # Second equal-AS/equal-read-coverage hit is inserted first only when its
    # transcript coverage is greater, retaining two candidates in original code.
    tied = [Record("BC_TTTT#amb",tr="A",tc=.5),
            Record("BC_TTTT#amb",tr="B",tc=tc)]
    counts, bad, _ = quantify(support("A")+support("B")+tied)
    assert ("BC" in counts) == accepted
    assert ("BC" in bad) != accepted


@pytest.mark.parametrize("mapq,tc,rc,accepted", [(1,.1,.1,True),(0,.1,1.,False),(0,.4,.4,True),(0,.4,.39,False)])
def test_original_branch_order_and_coverage(original, mapq, tc, rc, accepted):
    _, quantify, _, _ = original
    counts, _, _ = quantify(support()+[Record("BC_TTTT#short",tc=tc,rc=rc,mapq=mapq)])
    assert ("BC" in counts) == accepted


def test_original_umi_uses_levenshtein_without_abundance_rule(original):
    module, _, _, _ = original
    assert module.umi_dedup(["AAAA"]*5+["AAAT"]*5, True) == 1
    assert module.umi_dedup(["AAAA","AAA"], True) == 1
    assert module.umi_dedup(["AAAA","AATT"], True) == 2
    assert module.umi_dedup(["AAAA","AAAA"], False) == 2


def test_original_keeps_order_dependent_ties_and_name_barcode(original):
    _, quantify, _, _ = original
    a = Record("NAME_TTTT#tie",tr="A",tc=.95)
    b = Record("NAME_TTTT#tie",tr="B",tc=.95)
    one, _, _ = quantify(support("A")+support("B")+[a,b])
    two, _, _ = quantify(support("A")+support("B")+[b,a])
    assert one["NAME"] == {"A":["TTTT"]}
    assert two["NAME"] == {"B":["TTTT"]}
    assert "TAG_BARCODE" not in one


def test_original_does_not_filter_supplementary_duplicate_or_secondary(original):
    _, quantify, _, _ = original
    records = [Record(f"FLAGS_AAAA#{i}", flag=f) for i, f in enumerate([256,2048,512,1024,16,0])]
    counts, _, kept = quantify(records)
    assert "A" in kept
    assert len(counts["FLAGS"]["A"]) == 6


def read_tsv(path):
    with gzip.open(path,"rt") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    return rows[0][2:], {r[0]:(r[1],[int(v) for v in r[2:]]) for r in rows[1:]}


def assert_conversion(source, out):
    cells, rows = read_tsv(source)
    with gzip.open(out/"barcodes.tsv.gz","rt") as fh:
        assert [x.rstrip("\n") for x in fh] == cells
    with gzip.open(out/"features.tsv.gz","rt") as fh:
        features = [x.split("\t")[0] for x in fh]
    assert features == list(rows)
    with gzip.open(out/"matrix.mtx.gz","rt") as fh:
        data = [x.split() for x in fh if not x.startswith("%")]
    assert list(map(int,data[0][:2])) == [len(rows),len(cells)]
    actual = [[0]*len(cells) for _ in rows]
    for i,j,v in data[1:]:
        actual[int(i)-1][int(j)-1] = int(v)
    assert actual == [r[1] for r in rows.values()]
    with open(out/"transcript_gene.tsv") as fh:
        mapping=list(csv.DictReader(fh,delimiter="\t"))
    assert [(r["transcript_id"],r["gene_id"]) for r in mapping] == [(k,v[0]) for k,v in rows.items()]


def test_adapter_invokes_original_main_and_preserves_every_count(original, monkeypatch, tmp_path):
    module, _, stream, fai = original
    stream[:] = support("A")+support("B")+[Record("BC_AAAA#short",tc=.1,rc=.1)]
    gtf = tmp_path/"genes.gtf"
    gtf.write_text('chr1\tx\texon\t1\t100\t.\t+\t.\tgene_id "GA"; transcript_id "A";\n'
                   'chr1\tx\texon\t200\t299\t.\t+\t.\tgene_id "GB"; transcript_id "B";\n')
    direct = tmp_path/"direct"; direct.mkdir()
    base = dict(gff3=str(gtf),bam="fake.bam",reference=str(fai),prefix="sample",
                min_sup_reads=5,min_tr_coverage=.4,min_read_coverage=.4)
    module.main(types.SimpleNamespace(**base,outdir=str(direct)))
    calls=[]
    def fake_run(command, check):
        calls.append(command)
        parsed = dict(zip(command[2::2],command[3::2]))
        # Execute the actual original main through the intercepted subprocess
        # command. Only BAM transport is faked by the fixture above.
        module.main(types.SimpleNamespace(
            gff3=parsed["--gff3"],bam=parsed["--bam"],reference=parsed["--reference"],
            prefix=parsed["--prefix"],outdir=parsed["--outdir"],
            min_sup_reads=int(parsed["--min_sup_reads"]),
            min_tr_coverage=float(parsed["--min_tr_coverage"]),
            min_read_coverage=float(parsed["--min_read_coverage"])))
    monkeypatch.setattr("quantify_legacy.subprocess.run", fake_run)
    out=tmp_path/"wrapped"
    run_legacy(ROOT/"quant_tr.py","fake.bam",gtf,fai,out,"sample")
    assert len(calls)==1 and calls[0][1]==str((ROOT/"quant_tr.py").resolve())
    assert read_tsv(direct/"sample_transcript_count.tsv.gz") == read_tsv(out/"sample_transcript_count.tsv.gz")
    assert_conversion(out/"sample_transcript_count.tsv.gz",out)
    qc=json.loads((out/"qc.json").read_text())
    assert qc["source_sha256"]==ORIGINAL_SHA256 and qc["engine"]=="legacy"


def test_converter_preserves_zero_rows_and_non_alphabetic_order(tmp_path):
    source=tmp_path/"source.tsv.gz"
    with gzip.open(source,"wt") as fh:
        fh.write("transcript_id\tgene_id\tZ_CELL\tA_CELL\nT_Z\tG_Z\t0\t3\nT_A\tG_A\t5\t0\nT_0\tG_0\t0\t0\n")
    out=tmp_path/"out"
    convert_legacy_tsv(source,out)
    assert_conversion(source,out)


def test_converter_allows_original_empty_output(tmp_path):
    source=tmp_path/"empty.tsv.gz"
    with gzip.open(source,"wt") as fh:
        fh.write("transcript_id\tgene_id\t\n")
    result=convert_legacy_tsv(source,tmp_path/"out")
    assert result["transcripts"]==0 and result["cells"]==0


def test_source_checksum_blocks_unapproved_replacement(tmp_path):
    source=tmp_path/"other.py"; source.write_text("raise RuntimeError('must not run')")
    with pytest.raises(ValueError,match="checksum"):
        run_legacy(source,"b","g","f",tmp_path/"out","s")


def test_default_config_matches_original_and_rejects_stale_flat_config():
    import yaml
    config=yaml.safe_load((ROOT/"config/config.yaml").read_text(encoding="utf-8"))
    validate_config(config)
    q=config["quantification"]
    assert q["engine"]=="legacy"
    assert q["legacy"]["min_sup_reads"]==5
    assert q["legacy"]["min_tr_coverage"]==q["legacy"]["min_read_coverage"]==.4
    assert q["legacy"]["hardcoded"]=={"min_frac_for_support":.9,"min_cov_for_ambiguous":.8,"umi_editdistance_exclusive":2,"has_umi":True}
    assert config["alignment"]["secondary"] is False
    assert config["alignment"]["exclude_flags"]=={"reference":0,"assembled":2324,"flair_all":2324}
    assert hashlib.sha256((ROOT/"quant_tr.py").read_bytes()).hexdigest()==q["legacy"]["source_sha256"]
    q["min_support_reads"]=6
    with pytest.raises(ValueError,match="Obsolete"):
        validate_config(config)
    q.pop("min_support_reads")
    q["legacy"]["hardcoded"]["min_frac_for_support"]=.85
    with pytest.raises(ValueError,match="read-only"):
        validate_config(config)
