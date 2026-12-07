"""Snakemake adapter: argv subprocesses, checked pipes, per-job provenance."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import time

s = snakemake
c = s.params.cfg
stage = s.params.stage
for p in list(s.output) + list(s.log):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
log = open(s.log[0], "w", encoding="utf-8")
commands = []

def run(args, stdout=None):
    args = [str(a) for a in args]
    commands.append(args)
    print(json.dumps(args), file=log, flush=True)
    sp.run(args, stdout=stdout or log, stderr=log, check=True)

def flags(d, pairs):
    return [flag for key, flag in pairs if d.get(key)]

def align(args, exclude_flags=0):
    # Sort receives one worker; minimap2 receives the remaining job allocation.
    commands.append(args)
    p = sp.Popen(args, stdout=sp.PIPE, stderr=log)
    filtered = None
    try:
        source = p.stdout
        if exclude_flags:
            filter_cmd = ["samtools", "view", "-b", "-F", str(exclude_flags), "-"]
            commands.append(filter_cmd)
            filtered = sp.Popen(filter_cmd, stdin=source, stdout=sp.PIPE, stderr=log)
            source.close()
            source = filtered.stdout
        cmd = ["samtools", "sort", "-@", "0", "-m", c["alignment"]["sort_mem"],
               "-T", s.output.bam+".sort", "-o", s.output.bam, "-"]
        commands.append(cmd)
        q = sp.Popen(cmd, stdin=source, stdout=log, stderr=log)
        source.close()
        sort_rc = q.wait()
        filter_rc = filtered.wait() if filtered is not None else 0
        map_rc = p.wait()
        if map_rc or filter_rc or sort_rc:
            raise RuntimeError(f"Alignment failed: minimap2={map_rc}, view={filter_rc}, sort={sort_rc}")
    finally:
        if filtered is not None and filtered.poll() is None:
            filtered.kill()
            filtered.wait()
        if p.poll() is None:
            p.kill()
            p.wait()
    run(["samtools", "quickcheck", "-v", s.output.bam])
    run(["samtools", "index", "-@", max(0,s.threads-1), s.output.bam])
    run(["samtools", "flagstat", s.output.bam])

try:
    if stage == "references":
        for key in ("genome", "gtf"):
            dst = Path(getattr(s.output, key))
            if dst.exists() or dst.is_symlink():
                dst.unlink()
            dst.symlink_to(Path(getattr(s.input, key)).resolve())
        run(["samtools", "faidx", s.output.genome])
        a = c["alignment"]
        run(["minimap2", "-x", "splice", "-k", a["genome_k"], "-w", a["genome_w"],
             "-t", s.threads, "-d", s.output.mmi, s.output.genome])
        paftools = shutil.which("paftools.js")
        if not paftools:
            raise RuntimeError("paftools.js missing from minimap2 conda environment")
        with open(s.output.bed, "w") as fh:
            run(["k8", paftools, "gff2bed", s.output.gtf], stdout=fh)
        run(["gffread", "-F", "-E", "-g", s.output.genome, "-w", s.output.tx, s.output.gtf])
        run(["samtools", "faidx", s.output.tx])
    elif stage == "blaze":
        prefix = str(Path(s.output.fastq).parent) + "/"
        run(["blaze", "--expect-cells", s.params.expected, "--output-prefix", prefix,
             "--threads", s.threads, "--10x-kit-version", c["blaze"]["kit"],
             "--full-bc-whitelist", s.input.whitelist, s.input.fastq])
    elif stage in ("genome", "transcripts"):
        a = c["alignment"]
        args = ["minimap2", "-a", "-y", "--seed", str(c["seed"])]
        if stage == "genome":
            args += ["-x", "splice", "--secondary=no", "--junc-bed", s.input.bed,
                     "--junc-bonus", str(a["junction_bonus"]),
                     "--splice-flank="+("yes" if a["splice_flank"] else "no"), s.input.mmi]
        else:
            args += ["-x", a["transcript_preset"], "-L", "--secondary="+("yes" if a["secondary"] else "no"),
                     "-N", str(a["max_secondary"]), "-p", str(a["secondary_ratio"]), s.input.fa]
        # Put options before positional inputs for portability.
        reference = args.pop()
        exclude_flags = a["exclude_flags"][s.wildcards.library] if stage == "transcripts" else 0
        align(args + ["-t", str(max(1,s.threads-2)), reference, s.input.fastq], exclude_flags)
    elif stage == "flair":
        f = c["flair"]
        prefix = s.output.bed.removesuffix(".isoforms.bed")
        args = ["flair", "transcriptome", "--genomealignedbam", s.input.bam, "--genome", s.input.genome,
                "--gtf", s.input.gtf, "--output", prefix, "--threads", s.threads,
                "--support", f["support"], "--ss_window", f["splice_window"], "--end_window", f["end_window"],
                "--max_ends", f["max_ends"], "--filter", f["filter"], "--no_redundant", f["redundancy"],
                "--parallelmode", f["parallel_mode"]]
        run(args + flags(f, [("stringent","--stringent"),("check_splice","--check_splice"),("predict_cds","--predictCDS")]))
    elif stage == "combine":
        # Overwrite, never append: retry must not duplicate samples.
        with open(s.output.manifest,"w",newline="") as fh:
            writer = csv.writer(fh,delimiter="\t")
            for sample,bed,fa,mapping in zip(s.params.ids,s.input.beds,s.input.fas,s.input.maps):
                writer.writerow([sample,"isoform",str(Path(bed).resolve()),str(Path(fa).resolve()),str(Path(mapping).resolve())])
        f = c["flair"]["combine"]
        run(["flair","combine","--manifest",s.output.manifest,"-o",s.output.bed.removesuffix(".bed"),
             "--convert_gtf","--endwindow",f["end_window"],"--minpercentusage",f["min_percent_usage"],
             "--filter",f["filter"]] + flags(f,[("include_single_exon","--include_se")]))
    elif stage == "index":
        run(["samtools","faidx",s.input.fa])
    elif stage == "sqanti_qc":
        q = c["sqanti"]
        args = ["sqanti3_qc.py","--isoforms",s.input.gtf,"--refGTF",s.input.refgtf,"--refFasta",s.input.genome,
                "--output","isoforms","--dir",str(Path(s.output.fa).parent),"--cpus",s.threads,
                "--report",q["report"],"--sites",q["canonical_sites"],"--window",q["adenine_window"],
                "--min_ref_len",q["min_reference_length"]]
        args += flags(q,[("saturation","--saturation"),("isoform_hits","--isoform_hits"),("include_orf","--include_ORF")])
        for key,flag in [("coverage","--coverage"),("cage_peak","--CAGE_peak"),("polya_peak","--polyA_peak"),("polya_motifs","--polyA_motif_list")]:
            if q.get(key): args += [flag,q[key]]
        run(args)
    elif stage == "sqanti_filter":
        q = c["sqanti"]
        args = ["sqanti3_filter.py","rules","--sqanti_class",s.input.classification,
                "--filter_isoforms",s.input.fa,"--filter_gtf",s.input.gtf,
                "-o","isoforms","-d",str(Path(s.output.fa).parent)]
        if q.get("rules_json"): args += ["--json_filter",q["rules_json"]]
        args += flags(q,[("filter_mono_exonic","--filter_mono_exonic"),("skip_filter_report","--skip_report")])
        run(args)
        # Select by actual filtered FASTA IDs, never positional columns / last field.
        ids = {line[1:].split()[0] for line in open(s.output.fa) if line.startswith(">")}
        if not ids: raise ValueError("SQANTI filter retained no isoforms")
        with open(s.input.classification) as src, open(s.output.classification,"w",newline="") as out:
            reader=csv.DictReader(src,delimiter="\t")
            writer=csv.DictWriter(out,reader.fieldnames,delimiter="\t")
            writer.writeheader()
            seen=set()
            for row in reader:
                if row["isoform"] in ids:
                    writer.writerow(row); seen.add(row["isoform"])
            if seen != ids: raise ValueError("Filtered FASTA and classification IDs differ")
    elif stage == "quantify":
        args = [sys.executable,s.params.script_path,"--bam",s.input.bam,"--gtf",s.input.gtf,
                "--fai",s.input.fai,"--outdir",str(Path(s.output.matrix).parent)]
        quant = c["quantification"]
        if quant["engine"] == "legacy":
            q = quant["legacy"]
            args += ["--source-script", s.input.original[0], "--expected-sha256", q["source_sha256"],
                     "--prefix", s.wildcards.sample]
            for key in ("min_sup_reads", "min_tr_coverage", "min_read_coverage"):
                args += ["--"+key, str(q[key])]
        else:
            args += ["--threads", s.threads]
            for key,value in quant["optimized"].items():
                args += ["--"+key.replace("_","-"),str(value)]
        run(args)
    else:
        raise ValueError(stage)
    for path in s.output:
        if not Path(path).is_file() or Path(path).stat().st_size == 0:
            raise RuntimeError(f"Missing/empty expected output: {path}")
finally:
    record={"stage":stage,"commands":commands,"conda_prefix":os.environ.get("CONDA_PREFIX"),"time":time.time()}
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        record["conda_packages"] = []
        for entry in sorted((Path(prefix)/"conda-meta").glob("*.json")):
            pkg=json.loads(entry.read_text())
            record["conda_packages"].append({k:pkg.get(k) for k in ("name","version","build","channel")})
    Path(s.log[0]+".commands.json").write_text(json.dumps(record,indent=2),encoding="utf-8")
    log.close()
