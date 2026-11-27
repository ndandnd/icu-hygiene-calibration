"""Source closure rooted entirely inside this isolated study; freeze only after review."""
import hashlib
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent
ABM=HERE
STUDY_ID="finite_transmission_reversal_2026-10-23"

def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def identity(x):return hashlib.sha256(canonical({k:v for k,v in x.items() if k!='identity_sha256'}).encode()).hexdigest()
def write_new(path,value):
    data=json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n'
    if path.exists():
        if path.read_text()!=data:raise ValueError('Existing immutable file differs: '+str(path))
    else:
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('x') as stream:stream.write(data)

def check(value):
    if value.get('study')!=STUDY_ID or value.get('identity_sha256')!=identity(value):raise ValueError('Invalid study freeze identity')
    for name,sha in value['files'].items():
        p=Path(name)
        if p.is_absolute() or '..' in p.parts or any(q.is_symlink() for q in (HERE/p,*(HERE/p).parents)) or digest(HERE/p)!=sha:raise ValueError('Frozen file changed: '+name)
    return value

def verify():return check(json.loads((HERE/'freeze.json').read_text()))
def verify_config(path):
    base=verify();name=str(path.resolve().relative_to(HERE))
    if base['files'].get(name)==digest(path):return base
    selected=check(json.loads((HERE/'policy_freeze.json').read_text()))
    if selected.get('parent_freeze_identity')!=base['identity_sha256'] or selected['files'].get(name)!=digest(path):raise ValueError('Selected config not bound to parent')
    return selected

def main():
    required=['PROTOCOL.md','EXECUTION_PLAN.md','design.json','seedbook.json','historical_exclusions.json','configs/grid.json','configs/probe.json','SOURCE_PROVENANCE.json']
    for name in required:
        if not (HERE/name).is_file():raise ValueError('Freeze requires reviewed '+name)
    # No generated outcomes, receipts or execution products enter this parent closure.
    paths=[p for pattern in ('*.py','*.sbatch') for p in HERE.glob(pattern)]
    paths += [HERE/name for name in required]
    paths += [p for directory in ('src','research','historical') for p in (HERE/directory).rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix in ('.py','.json','.md')]
    obj=dict(schema_version=1,study=STUDY_ID,files={str(p.relative_to(HERE)):digest(p) for p in sorted(set(paths))})
    obj['identity_sha256']=identity(obj);write_new(HERE/'freeze.json',obj);verify();print(obj['identity_sha256'])
if __name__=='__main__':main()
