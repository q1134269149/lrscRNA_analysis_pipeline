"""Opt-in optimized counter: NOT the paper's quant_tr.py algorithm.

The workflow defaults to quantify_legacy.py, which directly invokes the original
script. This module is retained for explicitly selected new analyses only.
"""
import argparse
from collections import Counter
import csv
import gzip
from itertools import groupby
import json
from pathlib import Path
import re
import sqlite3
import tempfile

def attributes(text):
    return dict(re.findall(r'(\S+)\s+"([^"]*)"', text))

def annotation(path):
    mapping = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 9:
                raise ValueError("Annotation must contain nine tab-delimited columns")
            a = attributes(fields[8])
            if "transcript_id" in a and "gene_id" in a:
                value = (a["gene_id"], a.get("gene_name", a["gene_id"]))
                key = a["transcript_id"]
                if key in mapping and mapping[key][0] != value[0]:
                    raise ValueError(f"Conflicting gene mapping: {key}")
                if key not in mapping or "gene_name" in a:
                    mapping[key] = value
    if not mapping:
        raise ValueError("No transcript_id/gene_id in GTF; convert GFF3 with gffread -T first")
    return mapping

def barcode_umi(rec, source="auto", barcode_tag="CB", umi_tag="UB"):
    if source != "name" and rec.has_tag(barcode_tag) and rec.has_tag(umi_tag):
        bc, umi = rec.get_tag(barcode_tag), rec.get_tag(umi_tag)
    elif source != "tags":
        match = re.match(r"^([ACGTN]+(?:-\d+)?)_([ACGTN]+)(?:#|_)", rec.query_name, re.I)
        if not match:
            raise ValueError(f"Cannot parse BLAZE barcode/UMI: {rec.query_name}")
        bc, umi = match.groups()
    else:
        raise ValueError(f"Missing {barcode_tag}/{umi_tag}: {rec.query_name}")
    if not re.fullmatch(r"[ACGTN]+(?:-\d+)?", bc, re.I) or not re.fullmatch(r"[ACGTN]+", umi, re.I):
        raise ValueError("Invalid barcode/UMI alphabet")
    return bc.upper(), umi.upper()

def coverage(rec, length):
    # Only aligned reference bases (M/= /X); deletions and N are not covered bases.
    aligned_ref = sum(n for op,n in (rec.cigartuples or []) if op in (0,7,8))
    aligned_query = sum(n for op,n in (rec.cigartuples or []) if op in (0,1,7,8))
    query_total = sum(n for op,n in (rec.cigartuples or []) if op in (0,1,4,5,7,8))
    return aligned_ref / length, aligned_query / query_total if query_total else 0.0

def select(hits, policy):
    # hits: transcript -> (AS, transcript_coverage, read_coverage, rec)
    if not hits:
        return None
    if len(hits) == 1:
        return next(iter(hits))
    if policy == "discard":
        return None
    best = max(v[0] for v in hits.values())
    tied = [key for key,v in hits.items() if v[0] == best]
    return tied[0] if len(tied) == 1 else None

def umi_count(counts, method, distance=1):
    if method == "none":
        return sum(counts.values())
    if method == "exact":
        return len(counts)
    seen = set()
    groups = 0
    # Directional graph: count(parent) >= 2*count(child)-1, equal UMI lengths.
    order = sorted(counts, key=lambda u: (-counts[u], u))
    for root in order:
        if root in seen:
            continue
        groups += 1
        seen.add(root)
        stack = [root]
        while stack:
            parent = stack.pop()
            for child in order:
                if child in seen or len(child) != len(parent):
                    continue
                if counts[parent] >= 2*counts[child]-1 and sum(a!=b for a,b in zip(parent,child)) <= distance:
                    seen.add(child)
                    stack.append(child)
    return groups

def candidates(records, lengths, args):
    hits = {}
    for r in records:
        if r.flag & (4|512|1024|2048) or r.mapping_quality < args.min_mapq:
            continue
        if r.reference_name not in lengths:
            raise ValueError(f"BAM transcript absent from FASTA: {r.reference_name}")
        tc, rc = coverage(r, lengths[r.reference_name])
        if tc < args.min_transcript_coverage or rc < args.min_read_coverage:
            continue
        if not r.has_tag("AS"):
            raise ValueError("Alignment missing AS tag")
        value = (r.get_tag("AS"),tc,rc,r)
        key = r.reference_name
        if key not in hits or value[:3] > hits[key][:3]:
            hits[key] = value
    return hits

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("bam","gtf","fai","outdir"):
        p.add_argument("--"+name, required=True)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--min-support-reads",type=int,default=6)
    p.add_argument("--support-transcript-coverage",type=float,default=.9)
    p.add_argument("--min-transcript-coverage",type=float,default=.4)
    p.add_argument("--min-read-coverage",type=float,default=.4)
    p.add_argument("--min-mapq",type=int,default=0)
    p.add_argument("--ambiguous-policy",choices=["discard","best"],default="discard")
    p.add_argument("--umi-method",choices=["exact","directional","none"],default="directional")
    p.add_argument("--umi-edit-distance",type=int,default=1)
    p.add_argument("--barcode-source",choices=["auto","tags","name"],default="auto")
    p.add_argument("--barcode-tag",default="CB")
    p.add_argument("--umi-tag",default="UB")
    args=p.parse_args()
    if args.min_support_reads < 1 or args.umi_edit_distance < 0:
        p.error("Support must be >=1 and UMI distance >=0")
    for k in ("support_transcript_coverage","min_transcript_coverage","min_read_coverage"):
        if not 0 <= getattr(args,k) <= 1: p.error(k+" must be [0,1]")
    import pysam
    out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
    lengths={}
    with open(args.fai) as fh:
        for line in fh:
            f=line.split()
            if f[0] in lengths: raise ValueError("Duplicate FASTA ID")
            lengths[f[0]]=int(f[1])
    genes=annotation(args.gtf)
    missing=set(lengths)-set(genes)
    if missing: raise ValueError(f"FASTA IDs absent from GTF: {sorted(missing)[:5]}")
    qc=Counter(); support=Counter()
    with tempfile.TemporaryDirectory(prefix="quant_",dir=out) as tmp:
        bam=str(Path(tmp)/"name.bam")
        pysam.sort("-n","-@",str(max(0,args.threads-1)),"-m","512M","-o",bam,args.bam)
        # Assignment before support filtering avoids artificial uniqueness.
        with pysam.AlignmentFile(bam,"rb") as fh:
            for _,records in groupby(fh.fetch(until_eof=True),key=lambda r:r.query_name):
                qc["read_names"]+=1
                h=candidates(records,lengths,args)
                key=select(h,args.ambiguous_policy)
                if key is None:
                    qc["no_eligible_hit" if not h else "ambiguous_reads"]+=1
                    continue
                barcode_umi(h[key][3],args.barcode_source,args.barcode_tag,args.umi_tag)
                if h[key][1] >= args.support_transcript_coverage: support[key]+=1
        kept={t for t,n in support.items() if n>=args.min_support_reads}
        db=sqlite3.connect(str(Path(tmp)/"counts.sqlite"))
        db.execute("CREATE TABLE umi (tr TEXT, bc TEXT, umi TEXT, n INTEGER, PRIMARY KEY(tr,bc,umi))")
        with pysam.AlignmentFile(bam,"rb") as fh:
            for _,records in groupby(fh.fetch(until_eof=True),key=lambda r:r.query_name):
                h=candidates(records,lengths,args); key=select(h,args.ambiguous_policy)
                if key is None: continue
                if key not in kept:
                    qc["below_support_reads"]+=1; continue
                bc,umi=barcode_umi(h[key][3],args.barcode_source,args.barcode_tag,args.umi_tag)
                db.execute("INSERT INTO umi VALUES(?,?,?,1) ON CONFLICT(tr,bc,umi) DO UPDATE SET n=n+1",(key,bc,umi))
                qc["assigned_reads"]+=1
                if qc["assigned_reads"]%100000==0: db.commit()
        db.commit()
        cells=[r[0] for r in db.execute("SELECT DISTINCT bc FROM umi ORDER BY bc")]
        tx=list(lengths) # Include zero rows: all catalog members, same order across samples.
        ti={x:i+1 for i,x in enumerate(tx)}; bi={x:i+1 for i,x in enumerate(cells)}
        if not cells: raise ValueError("No counts: inspect barcode format, coverage/support and ambiguity settings")
        nnz=0; molecules=0
        coordinates=Path(tmp)/"coordinates"
        with open(coordinates,"w") as fh:
            rows=db.execute("SELECT tr,bc,umi,n FROM umi ORDER BY tr,bc,umi")
            for (tr,bc),group in groupby(rows,key=lambda r:r[:2]):
                n=umi_count({r[2]:r[3] for r in group},args.umi_method,args.umi_edit_distance)
                fh.write(f"{ti[tr]} {bi[bc]} {n}\n"); nnz+=1; molecules+=n
        with gzip.open(out/"matrix.mtx.gz","wt") as fh:
            fh.write(f"%%MatrixMarket matrix coordinate integer general\n% UMI counts; rows=transcripts cols=cells\n{len(tx)} {len(cells)} {nnz}\n")
            with open(coordinates) as src:
                for line in src: fh.write(line)
        with gzip.open(out/"features.tsv.gz","wt") as fh:
            for tr in tx: fh.write(f"{tr}\t{tr}\tGene Expression\n")
        with gzip.open(out/"barcodes.tsv.gz","wt") as fh:
            for bc in cells: fh.write(bc+"\n")
        with open(out/"transcript_gene.tsv","w",newline="") as fh:
            writer=csv.writer(fh,delimiter="\t")
            writer.writerow(["transcript_id","gene_id","gene_name","support_reads","passes_support"])
            for tr in tx: writer.writerow([tr,*genes[tr],support[tr],int(tr in kept)])
        db.close()
    report=dict(qc,transcripts=len(tx),retained_transcripts=len(kept),cells=len(cells),nnz=nnz,molecules=molecules,
                parameters=vars(args),pysam_version=pysam.__version__)
    (out/"qc.json").write_text(json.dumps(report,indent=2),encoding="utf-8")

if __name__=="__main__":
    main()
