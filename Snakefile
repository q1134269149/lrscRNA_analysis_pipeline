configfile: "config/config.yaml"

import sys
import json
import yaml
from pathlib import Path
sys.path.insert(0, str(Path(workflow.basedir) / "workflow/scripts"))
from common import samples, validate_config, matrix_files, validate_sashimi
validate_config(config)
SAMPLES = samples(config["samples"])
IDS = list(SAMPLES)
with open(config["sashimi"]["config"], encoding="utf-8") as fh:
    SASH = yaml.safe_load(fh)
validate_sashimi(SASH, IDS)
PLOTS = list(SASH["plots"]) if SASH["enabled"] else []
R = config["results"].rstrip("/")
RES = config["resources"]
LIBS = ["reference", "assembled"] + (["flair_all"] if config["quantification"]["quantify_unfiltered"] else [])
QUANT_ENGINE = config["quantification"]["engine"]
QUANT_SCRIPT = "workflow/scripts/quantify_legacy.py" if QUANT_ENGINE == "legacy" else "workflow/scripts/quantify.py"
REF = R + "/reference"
COMB = R + "/flair/combine/isoforms"
QC = R + "/sqanti/qc/isoforms"
FILT = R + "/sqanti/filter/isoforms.filtered"
CAT = {"reference": (REF+"/transcripts.fa", REF+"/genes.gtf"),
       "assembled": (FILT+".fasta", FILT+".gtf"),
       "flair_all": (COMB+".fa", COMB+".gtf")}
ALL_MATRICES = [p for k in LIBS for s in IDS for p in matrix_files(f"{R}/quant/{k}/{s}")]
if QUANT_ENGINE == "legacy":
    ALL_MATRICES += [f"{R}/quant/{k}/{s}/{s}_transcript_count.tsv.gz" for k in LIBS for s in IDS]

def optional_sqanti():
    return [config["sqanti"][k] for k in ("coverage","cage_peak","polya_peak","polya_motifs") if config["sqanti"].get(k)]

wildcard_constraints:
    sample="|".join(__import__("re").escape(s) for s in IDS),
    library="reference|assembled|flair_all",
    plot="|".join(__import__("re").escape(p) for p in PLOTS) if PLOTS else "__no_sashimi_plots__"

rule all:
    input:
        ALL_MATRICES,
        [R+"/sashimi/"+p+"/"+f for p in PLOTS for f in (["summary.json", "junctions.tsv"]+["plot."+fmt for fmt in SASH["formats"]])],
        R+"/provenance/config.json"

rule provenance:
    input: config["samples"], config["sashimi"]["config"]
    output: R+"/provenance/config.json"
    params: cfg=config, sample_rows=SAMPLES
    run:
        import shutil
        Path(output[0]).parent.mkdir(parents=True, exist_ok=True)
        Path(output[0]).write_text(json.dumps(dict(config), ensure_ascii=False, indent=2), encoding="utf-8")
        for p in input:
            shutil.copyfile(p, str(Path(output[0]).parent / Path(p).name))

rule references:
    input: genome=config["reference"]["genome"], gtf=config["reference"]["gtf"]
    output:
        genome=REF+"/genome.fa", gtf=REF+"/genes.gtf", fai=REF+"/genome.fa.fai",
        mmi=REF+"/genome.mmi", bed=REF+"/junctions.bed",
        tx=REF+"/transcripts.fa", txfai=REF+"/transcripts.fa.fai"
    threads: RES["reference"]["threads"]
    resources: mem_mb=RES["reference"]["mem_mb"]
    log: R+"/logs/references.log"
    conda: "workflow/envs/align.yaml"
    params: stage="references", cfg=config
    script: "workflow/scripts/stage.py"

rule blaze:
    input: fastq=lambda w: SAMPLES[w.sample]["fastq"], whitelist=config["reference"]["whitelist"]
    output: fastq=R+"/blaze/{sample}/matched_reads.fastq.gz"
    threads: RES["blaze"]["threads"]
    resources: mem_mb=RES["blaze"]["mem_mb"]
    log: R+"/logs/blaze/{sample}.log"
    conda: "workflow/envs/blaze.yaml"
    params: stage="blaze", cfg=config, expected=lambda w: int(SAMPLES[w.sample].get("expect_cells") or config["blaze"]["expect_cells"])
    script: "workflow/scripts/stage.py"

rule align_genome:
    input: fastq=rules.blaze.output.fastq, mmi=rules.references.output.mmi, bed=rules.references.output.bed
    output: bam=R+"/align/genome/{sample}.bam", bai=R+"/align/genome/{sample}.bam.bai"
    threads: RES["align"]["threads"]
    resources: mem_mb=RES["align"]["mem_mb"]
    log: R+"/logs/align/genome/{sample}.log"
    conda: "workflow/envs/align.yaml"
    params: stage="genome", cfg=config
    script: "workflow/scripts/stage.py"

rule flair_transcriptome:
    input: bam=rules.align_genome.output.bam, bai=rules.align_genome.output.bai,
        genome=rules.references.output.genome, fai=rules.references.output.fai, gtf=rules.references.output.gtf
    output: bed=R+"/flair/samples/{sample}.isoforms.bed", fa=R+"/flair/samples/{sample}.isoforms.fa",
        mapping=R+"/flair/samples/{sample}.isoform.read.map.txt"
    threads: RES["flair"]["threads"]
    resources: mem_mb=RES["flair"]["mem_mb"]
    log: R+"/logs/flair/{sample}.log"
    conda: "workflow/envs/flair.yaml"
    params: stage="flair", cfg=config
    script: "workflow/scripts/stage.py"

rule combine:
    input:
        beds=expand(R+"/flair/samples/{sample}.isoforms.bed", sample=IDS),
        fas=expand(R+"/flair/samples/{sample}.isoforms.fa", sample=IDS),
        maps=expand(R+"/flair/samples/{sample}.isoform.read.map.txt", sample=IDS)
    output: bed=COMB+".bed", fa=COMB+".fa", gtf=COMB+".gtf", manifest=R+"/flair/combine/manifest.tsv"
    threads: RES["combine"]["threads"]
    resources: mem_mb=RES["combine"]["mem_mb"]
    log: R+"/logs/combine.log"
    conda: "workflow/envs/flair.yaml"
    params: stage="combine", cfg=config, ids=IDS
    script: "workflow/scripts/stage.py"

rule combined_index:
    input: fa=rules.combine.output.fa
    output: fai=COMB+".fa.fai"
    conda: "workflow/envs/align.yaml"
    log: R+"/logs/combined_index.log"
    params: stage="index", cfg=config
    script: "workflow/scripts/stage.py"

rule sqanti_qc:
    input: gtf=rules.combine.output.gtf, refgtf=rules.references.output.gtf,
        genome=rules.references.output.genome, fai=rules.references.output.fai, optional=optional_sqanti()
    output: classification=QC+"_classification.txt", gtf=QC+"_corrected.gtf", fa=QC+"_corrected.fasta"
    threads: RES["sqanti"]["threads"]
    resources: mem_mb=RES["sqanti"]["mem_mb"]
    log: R+"/logs/sqanti_qc.log"
    conda: "workflow/envs/sqanti.yaml"
    params: stage="sqanti_qc", cfg=config
    script: "workflow/scripts/stage.py"

rule sqanti_filter:
    input: classification=rules.sqanti_qc.output.classification, gtf=rules.sqanti_qc.output.gtf,
        fa=rules.sqanti_qc.output.fa, rules=[config["sqanti"]["rules_json"]] if config["sqanti"].get("rules_json") else []
    output: fa=FILT+".fasta", gtf=FILT+".gtf", classification=R+"/sqanti/filter/classification.filtered.tsv"
    threads: RES["sqanti"]["threads"]
    resources: mem_mb=RES["sqanti"]["mem_mb"]
    log: R+"/logs/sqanti_filter.log"
    conda: "workflow/envs/sqanti.yaml"
    params: stage="sqanti_filter", cfg=config
    script: "workflow/scripts/stage.py"

rule filtered_index:
    input: fa=rules.sqanti_filter.output.fa
    output: fai=FILT+".fasta.fai"
    conda: "workflow/envs/align.yaml"
    log: R+"/logs/filtered_index.log"
    params: stage="index", cfg=config
    script: "workflow/scripts/stage.py"

rule align_transcripts:
    input: fastq=rules.blaze.output.fastq, fa=lambda w: CAT[w.library][0], fai=lambda w: CAT[w.library][0]+".fai"
    output: bam=R+"/align/{library}/{sample}.bam", bai=R+"/align/{library}/{sample}.bam.bai"
    threads: RES["align"]["threads"]
    resources: mem_mb=RES["align"]["mem_mb"]
    log: R+"/logs/align/{library}/{sample}.log"
    conda: "workflow/envs/align.yaml"
    params: stage="transcripts", cfg=config
    script: "workflow/scripts/stage.py"

rule quantify:
    input: bam=rules.align_transcripts.output.bam, bai=rules.align_transcripts.output.bai,
        gtf=lambda w: CAT[w.library][1], fai=lambda w: CAT[w.library][0]+".fai", code=QUANT_SCRIPT,
        original=[config["quantification"]["legacy"]["script"]] if QUANT_ENGINE == "legacy" else []
    output: matrix=R+"/quant/{library}/{sample}/matrix.mtx.gz",
        features=R+"/quant/{library}/{sample}/features.tsv.gz",
        barcodes=R+"/quant/{library}/{sample}/barcodes.tsv.gz",
        mapping=R+"/quant/{library}/{sample}/transcript_gene.tsv",
        qc=R+"/quant/{library}/{sample}/qc.json",
        original=[R+"/quant/{library}/{sample}/{sample}_transcript_count.tsv.gz"] if QUANT_ENGINE == "legacy" else []
    threads: RES["quant"]["threads"]
    resources: mem_mb=RES["quant"]["mem_mb"]
    log: R+"/logs/quant/{library}/{sample}.log"
    conda: "workflow/envs/quant.yaml"
    params: stage="quantify", cfg=config, script_path=str(Path(workflow.basedir)/QUANT_SCRIPT)
    script: "workflow/scripts/stage.py"

rule sashimi:
    input:
        genomes=lambda w: [f"{R}/align/genome/{sample}.{ext}" for group in SASH["plots"][w.plot]["groups"] for sample in group["samples"] for ext in ("bam", "bam.bai")],
        transcripts=lambda w: [f"{R}/align/assembled/{sample}.{ext}" for group in SASH["plots"][w.plot]["groups"] for sample in group["samples"] for ext in ("bam", "bam.bai")] if SASH["plots"][w.plot]["mode"] == "transcript" else [],
        gtf=rules.sqanti_filter.output.gtf, refgtf=rules.references.output.gtf,
        settings=config["sashimi"]["config"], code="workflow/scripts/sashimi.py", helpers="workflow/scripts/quantify.py",
        cells=lambda w: [SASH["cells_tsv"]] if any(group.get("cell_types") for group in SASH["plots"][w.plot]["groups"]) else []
    output:
        summary=R+"/sashimi/{plot}/summary.json",
        junctions=R+"/sashimi/{plot}/junctions.tsv",
        figures=[R+"/sashimi/{plot}/plot."+fmt for fmt in SASH["formats"]]
    threads: RES["sashimi"]["threads"]
    resources: mem_mb=RES["sashimi"]["mem_mb"]
    log: R+"/logs/sashimi/{plot}.log"
    conda: "workflow/envs/sashimi.yaml"
    params: root=R, samples=config["samples"], out=lambda w: f"{R}/sashimi/{w.plot}"
    shell:
        "python {input.code:q} --config {input.settings:q} --plot {wildcards.plot:q} --samples {params.samples:q} --results-root {params.root:q} --reference-gtf {input.refgtf:q} --gtf {input.gtf:q} --outdir {params.out:q} > {log:q} 2>&1"

