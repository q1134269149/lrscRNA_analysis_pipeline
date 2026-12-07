"""Run the untouched paper quantifier, then convert its TSV without changing counts.

No BAM sorting, alignment filtering, barcode parsing, UMI processing or threshold
logic is implemented here. These decisions remain entirely in quant_tr.py.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ORIGINAL_SHA256 = "4661a875dba32a74109822cd155601b8b3c0dee469390265907f9196c06f7dae"


def convert_legacy_tsv(source, outdir, metadata=None):
    """Preserve TSV transcript order, cell order, gene IDs and every integer count.

    Only existing TSV rows/columns are emitted: do not add catalogue zero rows,
    normalize IDs, reassign reads, or re-run UMI deduplication.
    """
    source, out = Path(source), Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    spool = out / ".legacy_coordinates.tmp"
    features, genes, nnz, molecules = [], [], 0, 0
    try:
        with gzip.open(source, "rt") as src, spool.open("w", encoding="utf-8") as coords:
            reader = csv.reader(src, delimiter="\t")
            header = next(reader)
            if header[:2] != ["transcript_id", "gene_id"]:
                raise ValueError("Expected original transcript_id/gene_id TSV header")
            barcodes = header[2:]
            if barcodes == [""]:  # Exact header emitted by original empty result.
                barcodes = []
            if len(set(barcodes)) != len(barcodes) or any(not bc for bc in barcodes):
                raise ValueError("Duplicate/empty original barcodes; refusing lossy conversion")
            seen = set()
            for i, row in enumerate(reader, start=1):
                if len(row) != len(barcodes) + 2:
                    raise ValueError(f"Incorrect column count at TSV data row {i}")
                tr, gene = row[:2]
                if not tr or tr in seen:
                    raise ValueError("Duplicate/empty transcript ID; refusing lossy conversion")
                seen.add(tr); features.append(tr); genes.append(gene)
                for j, text in enumerate(row[2:], start=1):
                    count = int(text)
                    if count < 0:
                        raise ValueError("Negative original count")
                    if count:
                        coords.write(f"{i} {j} {count}\n")
                        nnz += 1; molecules += count
        with gzip.open(out / "matrix.mtx.gz", "wt") as dst:
            dst.write("%%MatrixMarket matrix coordinate integer general\n")
            dst.write("% Lossless format conversion from original quant_tr.py TSV\n")
            dst.write(f"{len(features)} {len(barcodes)} {nnz}\n")
            with spool.open() as coords:
                for line in coords:
                    dst.write(line)
        with gzip.open(out / "features.tsv.gz", "wt") as dst:
            for tr in features:
                dst.write(f"{tr}\t{tr}\tGene Expression\n")
        with gzip.open(out / "barcodes.tsv.gz", "wt") as dst:
            for bc in barcodes:
                dst.write(bc + "\n")
        with (out / "transcript_gene.tsv").open("w", newline="", encoding="utf-8") as dst:
            writer = csv.writer(dst, delimiter="\t")
            writer.writerow(["transcript_id", "gene_id"])
            writer.writerows(zip(features, genes))
        report = dict(metadata or {})
        report.update(engine="legacy", original_tsv=str(source), transcripts=len(features),
                      cells=len(barcodes), nnz=nnz, molecules=molecules,
                      conversion="Counts, IDs and TSV row/column order preserved; no new zero rows")
        (out / "qc.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        return report
    finally:
        if spool.exists():
            spool.unlink()


def run_legacy(source_script, bam, gtf, fai, outdir, prefix,
               min_sup_reads=5, min_tr_coverage=0.4, min_read_coverage=0.4,
               expected_sha256=ORIGINAL_SHA256):
    source_script = Path(source_script).resolve()
    digest = hashlib.sha256(source_script.read_bytes()).hexdigest()
    if digest != expected_sha256.lower():
        raise ValueError(f"Original quantifier checksum mismatch: {digest}; expected {expected_sha256}. "
                         "Do not silently replace the paper algorithm; also check file line endings.")
    if Path(prefix).name != prefix or prefix in ("", ".", ".."):
        raise ValueError("prefix must be a filename component")
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(source_script), "--gff3", str(gtf), "--bam", str(bam),
               "--reference", str(fai), "--outdir", str(out), "--prefix", prefix,
               "--min_sup_reads", str(min_sup_reads), "--min_tr_coverage", str(min_tr_coverage),
               "--min_read_coverage", str(min_read_coverage)]
    print(json.dumps(command), flush=True)
    subprocess.run(command, check=True)
    metadata = dict(source_script=str(source_script), source_sha256=digest, command=command,
                    parameters=dict(min_sup_reads=min_sup_reads, min_tr_coverage=min_tr_coverage,
                                    min_read_coverage=min_read_coverage),
                    original_constants=dict(support_coverage="strictly > 0.9", support_alignments="strictly > min_sup_reads",
                                            ambiguous_coverage="strictly > 0.8 in original branch",
                                            umi="editdistance.eval < 2; has_UMI=True"))
    return convert_legacy_tsv(out / f"{prefix}_transcript_count.tsv.gz", out, metadata)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ("source-script", "bam", "gtf", "fai", "outdir", "prefix"):
        p.add_argument("--" + flag, required=True)
    p.add_argument("--expected-sha256", default=ORIGINAL_SHA256)
    p.add_argument("--min_sup_reads", type=int, default=5)
    p.add_argument("--min_tr_coverage", type=float, default=0.4)
    p.add_argument("--min_read_coverage", type=float, default=0.4)
    args = p.parse_args()
    run_legacy(**vars(args))


if __name__ == "__main__":
    main()
