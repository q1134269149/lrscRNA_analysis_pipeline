"""Coverage and CIGAR-N splice junctions; deterministic compressed coordinates."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import re
from quantify import attributes, barcode_umi, coverage

def models(path):
    tx={}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"): continue
            f=line.rstrip().split("\t")
            if len(f)!=9 or f[2]!="exon": continue
            a=attributes(f[8]); t=a.get("transcript_id")
            if not t: continue
            d=tx.setdefault(t,dict(chrom=f[0],strand=f[6],gene=a.get("gene_id",""),exons=[]))
            if d["chrom"]!=f[0] or d["strand"]!=f[6]: raise ValueError("Inconsistent transcript "+t)
            d["exons"].append((int(f[3])-1,int(f[4])))
    for d in tx.values(): d["exons"]=sorted(set(d["exons"]))
    return tx

def cigar_intervals(start,cigar,min_intron):
    blocks=[]; junctions=[]; pos=start
    for op,n in cigar:
        if op in (0,7,8):
            blocks.append((pos,pos+n)); pos+=n
        elif op==3:
            if n>=min_intron: junctions.append((pos,pos+n))
            pos+=n
        elif op==2:
            pos+=n
    return blocks,junctions

def snap(j,known,tolerance):
    eligible=[k for k in known if abs(k[0]-j[0])<=tolerance and abs(k[1]-j[1])<=tolerance]
    return min(eligible,key=lambda k:(abs(k[0]-j[0])+abs(k[1]-j[1]),k)) if eligible else j

def coordinate_map(start,end,exons,scale):
    import numpy as np
    steps=np.full(end-start,1.0/scale)
    for a,b in exons: steps[max(a,start)-start:min(b,end)-start]=1.
    return np.r_[0.,np.cumsum(steps)]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("config","plot","samples","results-root","outdir"): p.add_argument("--"+k,required=True)
    p.add_argument("--gtf"); p.add_argument("--reference-gtf"); p.add_argument("--cells")
    args=p.parse_args()
    import yaml
    import pysam
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import PathPatch,Rectangle
    from matplotlib.path import Path as MPath
    c=yaml.safe_load(Path(args.config).read_text(encoding="utf-8")); plot=c["plots"][args.plot]
    if c["intron_scale"]<1: raise ValueError("intron_scale must be >=1")
    root=Path(args.results_root); out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
    with open(args.samples,encoding="utf-8-sig") as fh: known_samples={r["sample"] for r in csv.DictReader(fh,delimiter="\t")}
    tx=models(args.gtf or root/"sqanti/filter/isoforms.filtered.gtf")
    targets=set(plot["target"].split(","))
    if plot["mode"]=="gene": selected={t:d for t,d in tx.items() if d["gene"] in targets}
    elif plot["mode"]=="transcript": selected={t:d for t,d in tx.items() if t in targets}
    else: raise ValueError("mode must be gene/transcript")
    if not selected or (plot["mode"]=="transcript" and set(selected)!=targets): raise ValueError("Target missing from filtered GTF")
    chromosomes={d["chrom"] for d in selected.values()}; strands={d["strand"] for d in selected.values()}
    if len(chromosomes)!=1 or len(strands)!=1: raise ValueError("Targets must share chromosome and strand")
    chrom=next(iter(chromosomes)); strand=next(iter(strands))
    if len(selected)>c["max_transcripts"]: raise ValueError("Too many transcript models; narrow target")
    exons=[e for d in selected.values() for e in d["exons"]]
    start=max(0,min(e[0] for e in exons)-c["padding"]); end=max(e[1] for e in exons)+c["padding"]
    if end-start>c["max_span"]: raise ValueError("Locus exceeds max_span")
    known={(a[1],b[0]) for d in selected.values() for a,b in zip(d["exons"],d["exons"][1:])}
    if args.reference_gtf:
        for d in models(args.reference_gtf).values():
            if d["chrom"]==chrom and d["strand"]==strand:
                known.update((a[1],b[0]) for a,b in zip(d["exons"],d["exons"][1:]) if a[1]>=start and b[0]<=end)
    cells=[]
    if any(g.get("cell_types") for g in plot["groups"]):
        cells_path=args.cells or c.get("cells_tsv")
        if not cells_path: raise ValueError("cell_types requires external cells_tsv (sample,barcode,celltype)")
        with open(cells_path,encoding="utf-8-sig",newline="") as fh:
            reader=csv.DictReader(fh,delimiter="\t")
            if not {"sample","barcode","celltype"}.issubset(reader.fieldnames or []):
                raise ValueError("cells_tsv requires sample,barcode,celltype columns")
            cells=list(reader)
    tracks=[]; summary=[]
    for group in plot["groups"]:
        if not group["samples"] or len(set(group["samples"]))!=len(group["samples"]): raise ValueError("Empty/duplicate samples in group")
        total=np.zeros(end-start,dtype=float); junctions=Counter(); kept=0
        for sample in group["samples"]:
            if sample not in known_samples: raise ValueError("Unknown sample "+sample)
            allowed=None
            if group.get("cell_types"):
                allowed={re.sub("-1$","",r["barcode"]) for r in cells if r["sample"]==sample and r["celltype"] in group["cell_types"]}
                if not allowed: raise ValueError(f"No selected cells: {sample}")
            valid=None
            if plot["mode"]=="transcript":
                valid=set()
                with pysam.AlignmentFile(root/f"align/assembled/{sample}.bam","rb") as bam:
                    if not bam.has_index(): raise ValueError("Transcript BAM missing index")
                    for t in selected:
                        if t not in bam.references: raise ValueError("Transcript missing from BAM header "+t)
                        for r in bam.fetch(t):
                            if r.flag & (4|256|512|1024|2048) or r.mapping_quality<c["min_mapq"]: continue
                            tc,rc=coverage(r,bam.get_reference_length(t))
                            if tc>=c["min_transcript_coverage"] and rc>=c["min_read_coverage"]: valid.add(r.query_name)
            count=0
            with pysam.AlignmentFile(root/f"align/genome/{sample}.bam","rb") as bam:
                if not bam.has_index(): raise ValueError("Genome BAM missing index")
                for r in bam.fetch(chrom,start,end):
                    if r.flag & (4|256|512|1024|2048) or r.mapping_quality<c["min_mapq"]: continue
                    if valid is not None and r.query_name not in valid: continue
                    if allowed is not None and re.sub("-1$","",barcode_umi(r)[0]) not in allowed: continue
                    blocks,js=cigar_intervals(r.reference_start,r.cigartuples or [],c["min_intron_length"])
                    if not c["show_novel_junctions"] and any(snap(j,known,c["tolerance"]) not in known for j in js): continue
                    count+=1
                    for a,b in blocks:
                        left=max(a,start); right=min(b,end)
                        if left<right: total[left-start:right-start]+=1
                    for j in js:
                        if j[0]>=start and j[1]<=end: junctions[snap(j,known,c["tolerance"])]+=1
            kept+=count; summary.append(dict(group=group["label"],sample=sample,reads=count))
        if c["coverage_mode"]=="mean": total/=len(group["samples"])
        elif c["coverage_mode"]!="sum": raise ValueError("coverage_mode must be sum/mean")
        tracks.append((group,total,junctions,kept))
    plt.rcParams.update({"font.size":c["font_size"],"svg.fonttype":"none","pdf.fonttype":42})
    model_height=max(1.,len(selected)*c["model_height"])
    fig,axs=plt.subplots(len(tracks)+1,1,figsize=(c["width"],len(tracks)*c["track_height"]+model_height),sharex=True,
                         gridspec_kw={"height_ratios":[c["track_height"]]*len(tracks)+[model_height]},squeeze=False)
    mapping=coordinate_map(start,end,exons,c["intron_scale"]); x=mapping[:-1]
    ymax=max(max(t[1],default=0) for t in tracks)
    junction_rows=[]
    for ax,(group,cov,junc,n) in zip(axs[:,0],tracks):
        ax.fill_between(x,cov,color=group["color"],alpha=.65,linewidth=0)
        localmax=max(ymax if c["shared_y"] else max(cov,default=0),1)
        threshold=max(junc.values(),default=0)*c["min_junction_ratio"]
        for (a,b),v in sorted(junc.items()):
            junction_rows.append([group["label"],chrom,a,b,v,int((a,b) in known)])
            if v<c["min_junction_reads"] or v<threshold: continue
            xx,yy=mapping[a-start],mapping[b-start]
            height=localmax*(.25+.5*(yy-xx)/mapping[-1])
            vertices=[(xx,0),(xx,height),(yy,height),(yy,0)]
            ax.add_patch(PathPatch(MPath(vertices,[MPath.MOVETO,MPath.CURVE4,MPath.CURVE4,MPath.CURVE4]),fill=False,
                                   color=group["color"],lw=c["arc_width"]*(1+np.log10(v))))
            ax.text((xx+yy)/2,height*.75,str(v),ha="center",va="bottom",fontsize=c["font_size"]*.85)
        ax.set_ylim(0,localmax*1.2); ax.set_ylabel("Read depth")
        ax.set_title(f'{group["label"]} | {n:,} reads',loc="left",fontsize=c["font_size"])
        ax.spines[["top","right"]].set_visible(False)
    ax=axs[-1,0]
    for i,(tid,d) in enumerate(sorted(selected.items())):
        a=d["exons"][0][0]; b=d["exons"][-1][1]
        ax.plot([mapping[a-start],mapping[b-start]],[i,i],color="#555555",lw=.7)
        for a,b in d["exons"]:
            ax.add_patch(Rectangle((mapping[a-start],i-.17),mapping[b-start]-mapping[a-start],.34,color="#444444"))
        ax.text(mapping[-1]+2,i,tid,va="center",fontsize=c["font_size"]*.75)
    ax.set_yticks([]); ax.set_ylim(-.7,len(selected)-.3)
    ticks=np.linspace(start,end,5,dtype=int); ax.set_xticks([mapping[t-start] for t in ticks],[f"{t+1:,}" for t in ticks])
    ax.set_xlabel(f"{chrom} ({strand} strand); genomic positions, introns compressed {c['intron_scale']}×")
    fig.suptitle(plot["target"]); fig.tight_layout()
    for fmt in c["formats"]:
        if fmt not in ("pdf","svg","png"): raise ValueError("Unsupported figure format")
        fig.savefig(out/f"plot.{fmt}",dpi=c["dpi"],bbox_inches="tight")
    plt.close(fig)
    with open(out/"junctions.tsv","w",newline="") as fh:
        w=csv.writer(fh,delimiter="\t"); w.writerow(["group","chrom","start_0based","end_exclusive","reads","annotated"]); w.writerows(junction_rows)
    (out/"summary.json").write_text(json.dumps(dict(parameters=c,plot=plot,tracks=summary,coordinate_system="0-based half-open",
        warning="Coverage/junctions are reads, not UMI counts; transcript mode uses primary transcript assignment, not quantification decisions"),indent=2),encoding="utf-8")

if __name__=="__main__": main()
