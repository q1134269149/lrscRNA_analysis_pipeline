"""Generate the editable, vector-only upstream workflow figure (no dependencies)."""
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "Figure1_pipeline_v4.svg"
ink = "#183047"
blue = "#1A6B87"
teal = "#128778"
purple = "#71549B"
gold = "#BC7931"
grey = "#5C6F7D"
parts = [f'''<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="1350" viewBox="0 0 1600 1350" role="img" aria-labelledby="title desc">
<title id="title">Nanopore single-cell long-read RNA-seq upstream workflow</title>
<desc id="desc">Nanopore reads are barcoded, genome aligned, assembled with FLAIR, evaluated with SQANTI3 and quantified against reference and assembled transcript catalogues.</desc>
<defs><marker id="arrow" viewBox="0 0 12 12" refX="10" refY="6" markerWidth="8" markerHeight="8" orient="auto-start-reverse"><path d="M 1 1 L 11 6 L 1 11 Z" fill="{grey}"/></marker></defs>
<rect width="1600" height="1350" fill="#FFFFFF"/>
<style>
text{{font-family:Arial,Helvetica,sans-serif;fill:{ink}}}
.title{{font-size:40px;font-weight:700}} .subtitle{{font-size:21px;fill:{grey}}}
.section{{font-size:22px;font-weight:700;letter-spacing:2px;fill:{grey}}}
.box-title{{font-size:25px;font-weight:700}} .box-detail{{font-size:19px;fill:{grey}}}
.row-title{{font-size:22px;font-weight:700}} .small{{font-size:18px;fill:{grey}}}
.foot{{font-size:18px;fill:{grey}}}
</style>''']


def rect(x, y, w, h, fill="#FFFFFF", stroke="#CED9E0", radius=17, sw=2):
    parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


def txt(x, y, value, cls="small", anchor="start", color=None):
    extra = f' fill="{color}"' if color else ""
    parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" class="{cls}"{extra}>{escape(value)}</text>')


def line(x1, y1, x2, y2, dashed=False, arrow=True, color=grey, sw=3):
    dash = ' stroke-dasharray="8 7"' if dashed else ""
    end = ' marker-end="url(#arrow)"' if arrow else ""
    parts.append(f'<path d="M {x1} {y1} L {x2} {y2}" fill="none" stroke="{color}" stroke-width="{sw}" stroke-linecap="round"{dash}{end}/>')


def card(x, y, w, h, heading, detail, accent, fill="#FFFFFF"):
    rect(x, y, w, h, fill=fill, stroke="#CDD8DF")
    rect(x, y, 8, h, fill=accent, stroke=accent, radius=4, sw=0)
    txt(x + 24, y + 43, heading, "box-title")
    txt(x + 24, y + 76, detail, "box-detail")


txt(60, 68, "Long-read single-cell RNA-seq", "title")
txt(60, 104, "Upstream processing from Nanopore reads to transcript-by-cell count matrices", "subtitle")
txt(60, 160, "INPUTS", "section")
card(60, 183, 335, 105, "Nanopore FASTQ", "One or more samples", blue, "#F2F8FB")
card(415, 183, 335, 105, "10x whitelist", "Barcode reference", teal, "#F1FAF7")
card(770, 183, 335, 105, "Genome + GTF", "Matched assembly", purple, "#F7F4FA")
card(1125, 183, 415, 105, "SQANTI evidence", "Optional CAGE / poly(A) / SJ", gold, "#FEF8EF")

txt(60, 346, "READ PROCESSING AND TRANSCRIPT DISCOVERY", "section")
steps = [
    (60, "Blaze", "Barcode matching", teal),
    (370, "minimap2", "Genome alignment", blue),
    (680, "FLAIR", "Per-sample assembly", purple),
    (990, "FLAIR combine", "Merged isoforms", purple),
    (1300, "SQANTI3", "QC + filtering", gold),
]
for x, h, d, c in steps:
    card(x, 375, 240, 115, h, d, c)
for x in (300, 610, 920, 1230):
    line(x + 6, 433, x + 54, 433)
line(227, 288, 227, 373)
line(1330, 288, 1330, 373)

rect(60, 539, 1480, 85, "#EEF5F7", "#C9D9E0", radius=14)
txt(85, 574, "CATALOGUE-SPECIFIC QUANTIFICATION", "section")
txt(85, 605, "Barcoded reads are aligned separately to each transcript catalogue, then counted per cell.", "small")

for x, label in [(60, "TRANSCRIPT CATALOGUE"), (455, "TRANSCRIPT ALIGNMENT"), (850, "COUNTING"), (1245, "OUTPUT")]:
    txt(x, 675, label, "section")

rows = [
    (701, "Reference annotation", "Annotated transcripts", "reference", blue, "#F2F8FB"),
    (837, "SQANTI-filtered FLAIR", "Assembled isoforms", "assembled", purple, "#F7F4FA"),
    (973, "Merged FLAIR (optional)", "Unfiltered isoforms", "flair_all", gold, "#FEF8EF"),
]
for y, heading, detail, lib, accent, fill in rows:
    card(60, y, 300, 108, heading, detail, accent, fill)
    card(455, y, 300, 108, "minimap2 + samtools", "Transcriptome BAM", blue)
    card(850, y, 300, 108, "quant_tr.py", "Original algorithm by default", teal)
    card(1245, y, 295, 108, "Count matrix", lib + " / sample", teal, "#F1FAF7")
    line(366, y + 54, 447, y + 54)
    line(761, y + 54, 842, y + 54)
    line(1156, y + 54, 1237, y + 54)

txt(60, 1144, "OPTIONAL VISUALIZATION — INDEPENDENT OF R", "section")
card(60, 1165, 660, 110, "Upstream BAM + filtered GTF", "Genome reads; transcript BAM for transcript mode", purple, "#F7F4FA")
line(733, 1220, 836, 1220)
card(850, 1165, 690, 110, "Sashimi coverage + splice junctions", "Sample groups; SVG / PDF / PNG", teal, "#F1FAF7")
line(60, 1310, 1540, 1310, arrow=False, color="#D4DEE4", sw=2)
txt(60, 1337, "Default counting uses checksum-verified quant_tr.py; sashimi displays reads, not UMI counts.", "foot")
parts.append("</svg>")
OUT.write_text("\n".join(parts) + "\n", encoding="utf-8")
print(OUT)
