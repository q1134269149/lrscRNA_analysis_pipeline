"""Real BAM integration test; runs in Linux quant env (pysam required)."""
import gzip
import json
from pathlib import Path
import subprocess
import sys
import pytest
pysam=pytest.importorskip('pysam')

def test_bam_to_sparse_matrix(tmp_path):
    gtf=tmp_path/'a.gtf'; fai=tmp_path/'a.fa.fai'; bam=tmp_path/'a.bam'; out=tmp_path/'out'
    gtf.write_text(''.join(f'chr1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "G{i}"; transcript_id "T{i}";\n' for i in range(3)))
    fai.write_text(''.join(f'T{i}\t100\t0\t100\t101\n' for i in range(3)))
    header={'HD':{'VN':'1.6'},'SQ':[{'SN':f'T{i}','LN':100} for i in range(3)]}
    def rec(name,ref,flag=0,cigar='100M',score=100):
        r=pysam.AlignedSegment();r.query_name=name;r.query_sequence='A'*100
        r.flag=flag;r.reference_id=ref;r.reference_start=0;r.mapping_quality=20
        r.cigarstring=cigar;r.set_tag('AS',score);return r
    with pysam.AlignmentFile(bam,'wb',header=header) as fh:
        for umi,ref,flag in [('AAAA',0,0),('CCCC',0,16),('TTTT',1,0)]:
            for i in range(6): fh.write(rec(f'ACGT_{umi}_read{ref}{flag}{i}',ref,flag))
        fh.write(rec('ACGT_GGGG_tie',0));fh.write(rec('ACGT_GGGG_tie',1,256))
        fh.write(rec('ACGT_AGAG_short',0,cigar='20M80S',score=20))
        fh.write(rec('ACGT_AGAG_supp',0,2048))
    script=Path(__file__).resolve().parents[1]/'workflow/scripts/quantify.py'
    subprocess.run([sys.executable,str(script),'--bam',str(bam),'--gtf',str(gtf),'--fai',str(fai),'--outdir',str(out),'--umi-method','exact'],check=True)
    with gzip.open(out/'matrix.mtx.gz','rt') as fh: lines=[l.strip() for l in fh if not l.startswith('%')]
    assert lines[0]=='3 1 2'
    assert set(lines[1:])=={'1 1 2','2 1 1'}
    qc=json.loads((out/'qc.json').read_text())
    assert qc['molecules']==3 and qc['assigned_reads']==18 and qc['ambiguous_reads']==1
