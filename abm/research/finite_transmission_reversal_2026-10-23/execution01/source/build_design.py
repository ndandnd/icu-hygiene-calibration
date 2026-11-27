"""Generate fixed O3 design and fresh banks, without reading prospective outcomes.

Exclusion inventory is created once from all historical research seedbooks/configs/designs/manifests.
No simulation, selection, scheduler access or freeze publication occurs here.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
from freeze import STUDY_ID,write_new,digest,identity
HERE=Path(__file__).resolve().parent
RESEARCH=HERE.parent
PROJECT_ABM=RESEARCH.parent
ANCHOR=.07483995991409355
HISTORICAL_SELECTED_P=.07614440228050331
ROOT=20261023
NAMESPACE=3103

def historical_selection():
    s=json.loads((HERE/'historical/selection.json').read_text())
    parent=json.loads((HERE/'historical/freeze.json').read_text())
    derived=json.loads((HERE/'historical/policy_freeze.json').read_text())
    if parent['identity_sha256']!=identity(parent) or derived['identity_sha256']!=identity(derived):raise ValueError('Historical freeze identity mismatch')
    if derived['parent_freeze_identity']!=parent['identity_sha256'] or s['parent_freeze_identity']!=parent['identity_sha256']:raise ValueError('Historical parent binding mismatch')
    name='research/robustness_uq_2026-10-17/selection.json'
    if derived['files'][name]!=digest(HERE/'historical/selection.json'):raise ValueError('Historical selection digest mismatch')
    p=s['profiles']['imperfect']['selected_p']
    if p!=HISTORICAL_SELECTED_P or s['policy_outcomes_used']:raise ValueError('Historical imperfect selection mismatch')
    return dict(selected_p=p,selection_sha256=digest(HERE/'historical/selection.json'),parent_freeze_identity=parent['identity_sha256'],derived_freeze_identity=derived['identity_sha256'])

def collect_seeds(value,key=''):
    found=set()
    if isinstance(value,dict):
        for k,v in value.items():
            if k=='seed' and type(v) is int and 0<=v<2**32:found.add(v)
            found.update(collect_seeds(v,k))
    elif isinstance(value,list):
        # Conservatively include every uint32 integer list entry, including arbitrary
        # bank names in old seedbooks (all_seeds/baseline/holdout and others).
        found.update(v for v in value if type(v) is int and 0<=v<2**32)
        for v in value:found.update(collect_seeds(v,key))
    return found

def exclusion_inventory():
    path=HERE/'historical_exclusions.json'
    if path.exists():return json.loads(path.read_text())
    excluded=set();files={}
    for p in sorted(PROJECT_ABM.rglob('*.json')):
        if HERE in p.parents:continue
        if not (p.name.startswith('seedbook') or 'configs' in p.parts or p.name in ('design.json','manifest.json')):continue
        try:value=json.loads(p.read_text())
        except (ValueError,UnicodeError) as error:raise ValueError('Cannot inventory historical JSON '+str(p)) from error
        excluded.update(collect_seeds(value));files[str(p.relative_to(PROJECT_ABM))]=digest(p)
    if not files or not excluded:raise ValueError('Empty historical seed inventory')
    obj=dict(schema_version=1,scope='All historical ABM/**/*.json named seedbook*, design.json or manifest.json, or under configs; recursively extract seed scalar and all uint32 integer list entries (conservative superset of seed IDs); excludes this study.',scanned_files_sha256=files,seeds=sorted(excluded))
    obj['identity_sha256']=identity(obj);write_new(path,obj);return obj

def generate_bank(stream,n,excluded):
    rng=np.random.default_rng(np.random.SeedSequence([ROOT,NAMESPACE,stream]));seeds=[];rejected=[];j=0
    while len(seeds)<n:
        x=int(rng.integers(0,2**32,dtype=np.uint32))
        if x in excluded:rejected.append(dict(candidate_index=j,seed=x))
        else:seeds.append(x);excluded.add(x)
        j+=1
    return seeds,dict(stream=stream,candidates=j,rejected=rejected)

def main():
    hist=historical_selection();inventory=exclusion_inventory()
    if inventory['identity_sha256']!=identity(inventory):raise ValueError('Exclusion inventory identity mismatch')
    seen=set(inventory['seeds']);grid,g=generate_bank(2,128,seen);policy,p=generate_bank(3,512,seen)
    book=dict(grid=grid,policy=policy,algorithm='default_rng(SeedSequence([20261023,3103,stream])); uint32 integers in [0,2**32); sequential reject historical or previously accepted new-bank seeds.',generation=dict(grid=g,policy=p),historical_exclusions_sha256=digest(HERE/'historical_exclusions.json'))
    cfg=dict(warmup_days=90,observation_days=56,block_days=1,model_overrides=dict(prob_patient_sick=.03,initial_environment_contaminated=False),description='Combined-only baseline grid; alternative vacancy-cleaning/empty-isolation workflow.',seeds=grid,scenarios=[dict(id='combined_'+label,p=ANCHOR*m,rho=.5,e=.8,h0=.9,h1=.9,opportunities='zone_separate',environment_multiplier=1.) for label,m in (('m0p5',.5),('m1',1),('m2',2),('m4',4))])
    design=dict(schema_version=1,study=STUDY_ID,grid_anchor=ANCHOR,historical_imperfect=hist,grid_records=512,maximum_policy_pairs=1024,policy_seed_count=512,primary_contrast='F_combined_minus_F_imperfect',bootstrap_draws=20000,bootstrap_root=ROOT,bootstrap_namespace=NAMESPACE,bootstrap_streams=dict(selection=0,policy=1),contrast_interval_level=.95,target=3.,target_band=[2.7,3.3],matching='Descriptive only; calibration temporally asymmetric; each profile warms separately at its own selected p.',stopping='Fixed n; no outcome-adaptive enlargement; no bracket -> no policy comparison.',selection='lowest exact target hit else lowest-p adjacent increasing positive bracket log-log interpolation; no extrapolation/pseudocount/grid expansion')
    write_new(HERE/'seedbook.json',book);write_new(HERE/'configs/grid.json',cfg);write_new(HERE/'design.json',design)
    print(json.dumps(dict(grid_records=512,maximum_policy_pairs=1024,excluded_historical_seeds=len(inventory['seeds']),grid_candidates=g['candidates'],policy_candidates=p['candidates'])))
if __name__=='__main__':main()
