"""Check the workflow dispatch/argv, without executing bioinformatics tools."""
import io
import json
from pathlib import Path
import runpy
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


class Files(list):
    def __init__(self, **fields):
        super().__init__()
        for key, value in fields.items():
            setattr(self, key, value)
            self.extend(value if isinstance(value, list) else [value])


def config():
    return yaml.safe_load((ROOT / 'config/config.yaml').read_text(encoding='utf-8'))


def run_stage(monkeypatch, tmp_path, stage, c, inp, output, **wildcards):
    calls = []
    # Mock external processes only. The real stage adapter builds argv and pipes.
    def run(command, **kwargs):
        calls.append(command)
    class Process:
        def __init__(self, command, **kwargs):
            calls.append(command); self.stdout = io.BytesIO()
        def wait(self): return 0
        def poll(self): return 0
    monkeypatch.setattr('subprocess.run', run)
    monkeypatch.setattr('subprocess.Popen', Process)
    for path in output:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text('simulated subprocess output')
    s = SimpleNamespace(input=inp, output=output, log=[str(tmp_path/'stage.log')], threads=4,
                        params=SimpleNamespace(stage=stage, cfg=c, script_path='ADAPTER.py'),
                        wildcards=SimpleNamespace(**wildcards))
    runpy.run_path(str(ROOT/'workflow/scripts/stage.py'), init_globals={'snakemake':s})
    return calls


@pytest.mark.parametrize('engine', ['legacy', 'optimized'])
def test_quantifier_engine_dispatch(monkeypatch, tmp_path, engine):
    c=config(); c['quantification']['engine']=engine
    inp=Files(bam='sample.bam',gtf='original.gtf',fai='original.fa.fai',original=['quant_tr.py'])
    output=Files(matrix=str(tmp_path/'matrix.mtx.gz'))
    calls=run_stage(monkeypatch,tmp_path,'quantify',c,inp,output,sample='S1')
    command=calls[0]
    if engine=='legacy':
        assert command[command.index('--min_sup_reads')+1]=='5'
        assert command[command.index('--min_tr_coverage')+1]=='0.4'
        assert command[command.index('--min_read_coverage')+1]=='0.4'
        assert command[command.index('--source-script')+1]=='quant_tr.py'
        assert command[command.index('--prefix')+1]=='S1'
        assert '--umi-method' not in command and '--ambiguous-policy' not in command
    else:
        assert '--source-script' not in command
        assert command[command.index('--umi-method')+1]=='directional'
    assert json.loads((tmp_path/'stage.log.commands.json').read_text())['commands'][0]==command


@pytest.mark.parametrize('library,mask', [('reference',0),('assembled',2324),('flair_all',2324)])
def test_original_alignment_secondary_and_mask(monkeypatch,tmp_path,library,mask):
    c=config()
    inp=Files(fa='transcripts.fa',fastq='sample.fq.gz')
    output=Files(bam=str(tmp_path/'sample.bam'),bai=str(tmp_path/'sample.bam.bai'))
    calls=run_stage(monkeypatch,tmp_path,'transcripts',c,inp,output,sample='S1',library=library)
    assert '--secondary=no' in calls[0]
    view=[cmd for cmd in calls if cmd[:2]==['samtools','view']]
    if mask:
        assert len(view)==1 and view[0][view[0].index('-F')+1]=='2324'
    else:
        assert not view
