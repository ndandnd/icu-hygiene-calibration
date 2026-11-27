"""Bounded inherited-nine replay plus one short combined implementation fixture.

Requires reviewed source freeze. No prospective scientific-bank seeds are used.
Child processes isolate the historical/current loader module namespaces.
"""
import argparse
from copy import deepcopy
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from freeze import HERE,verify,canonical,write_new,digest

def child(mode):
    from worker import backend,runtime
    software=runtime(False);frozen=verify()
    if mode=='inherited':
        path=HERE/'research/robustness_uq_2026-10-17/workflow_variant.py'
        spec=importlib.util.spec_from_file_location('_inherited_fixture_variant',path)
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        factory=module.WorkflowRobustnessModel
    else:
        from workflow_variant import WorkflowRobustnessModel
        factory=WorkflowRobustnessModel
    raw=json.loads((HERE/'configs/probe.json').read_text())
    if mode=='combined':
        raw=dict(raw,seeds=raw['seeds'][:1],scenarios=[dict(raw['scenarios'][0],id='combined_short_fixture',rho=.5,e=.8,p=.07483995991409355)])
    cfg=backend.normalize_config(raw)
    if cfg['warmup_ticks']!=2592 or cfg['observation_ticks']!=2592:raise ValueError('Only bounded one-day fixtures allowed')
    records=[];hashes=[]
    for job in backend.build_jobs(cfg):
        row=backend.simulate_pair(job,cfg,model_factory=factory)
        if row['status']!='complete':raise ValueError('Fixture failed')
        scientific=deepcopy(row);scientific.pop('elapsed_seconds',None)
        hashes.append(hashlib.sha256(canonical(scientific).encode()).hexdigest());records.append(row)
    if verify()!=frozen:raise ValueError('Sources changed during short fixtures')
    return dict(mode=mode,scientific_record_sha256=hashes,records=records,versions=software,parent_freeze_identity=frozen['identity_sha256'])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path);p.add_argument('--mode',choices=('inherited','current','combined'));a=p.parse_args()
    if a.mode:
        print(canonical(child(a.mode)));return
    if a.output is None:p.error('--output required')
    frozen=verify();runs={}
    for mode in ('inherited','current','combined'):
        result=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--mode',mode],check=True,text=True,capture_output=True)
        runs[mode]=json.loads(result.stdout)
    if runs['inherited']['scientific_record_sha256']!=runs['current']['scientific_record_sha256']:raise ValueError('Inherited nine scientific hashes differ')
    if len(runs['current']['records'])!=9 or len(runs['combined']['records'])!=1:raise ValueError('Fixture count differs')
    if verify()!=frozen:raise ValueError('Sources changed during fixture comparison')
    write_new(a.output,dict(status='passed',scope='Nine inherited-vs-current short implementation fixtures plus one combined smoke fixture; not scientific-bank outcomes or clinical validation.',production=False,parent_freeze_identity=frozen['identity_sha256'],nine_hashes_match=True,runs=runs,source_sha256=digest(Path(__file__))))
    print(canonical(dict(status='passed',nine_hashes_match=True,combined_short_fixture=True,output=str(a.output))))
if __name__=='__main__':main()
