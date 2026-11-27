"""Synthetic dispatch/provenance checks; never contact a scheduler or run the model."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import json
import shutil
import subprocess
import sys
import hashlib
import launch
import build_design
from freeze import identity

class Tests(unittest.TestCase):
    def test_relocated_deployment_fixed_study_identity(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder).resolve();source=root/'source';source.mkdir()
            for name in ('freeze.py','launch.py','submit_once.py'):shutil.copyfile(launch.HERE/name,source/name)
            reference=source/'reference.json';reference.write_text('{}')
            frozen=dict(schema_version=1,study='finite_transmission_reversal_2026-10-23',files={'reference.json':hashlib.sha256(reference.read_bytes()).hexdigest()})
            frozen['identity_sha256']=identity(frozen)
            (source/'freeze.json').write_text(json.dumps(frozen))
            code="import freeze,launch; from pathlib import Path; root=Path(%r); f=freeze.verify(); launch.guard(root,dict(parent_freeze_identity=f['identity_sha256'],reference=str(root/'source/reference.json'),reference_sha256=freeze.digest(root/'source/reference.json'),executables={}))" % str(root)
            subprocess.run([sys.executable,'-c',code],cwd=source,check=True,env=dict(__import__('os').environ,PYTHONDONTWRITEBYTECODE='1'))

    def test_native_restart_bound_and_scientific_exit_no_retry(self):
        import os
        with tempfile.TemporaryDirectory() as folder:
            tmp=Path(folder);py=tmp/'python';control=tmp/'scontrol';called=tmp/'requeue-called'
            control.write_text('#!/bin/sh\ntouch '+str(called)+'\n');control.chmod(0o700)
            env=dict(os.environ,SLURM_ARRAY_JOB_ID='123',SLURM_ARRAY_TASK_ID='0',ROBUST_PYTHON=str(py),ROBUST_STUDY=str(tmp),ROBUST_CONFIG=str(tmp/'cfg'),ROBUST_OUTPUT=str(tmp/'out'),ROBUST_TASKS='32',ROBUST_SCONTROL=str(control))
            for restart,worker_exit,expected in [('2',0,75),('0',2,2),('1',75,75)]:
                py.write_text('#!/bin/sh\nif [ "$1" = "-c" ]; then exit 0; fi\nexit '+str(worker_exit)+'\n');py.chmod(0o700)
                result=subprocess.run(['bash',str(launch.HERE/'array.sbatch')],env=dict(env,SLURM_RESTART_COUNT=restart),capture_output=True,text=True)
                self.assertEqual(result.returncode,expected);self.assertFalse(called.exists())
        self.assertEqual((32+64)*2*2,384)

    def test_fixed_partition_limits(self):
        root=Path('/tmp/o3-synthetic');cfg=dict(account='test',partition='test',python='/fake/python',scontrol='/fake/scontrol',sbatch='/fake/sbatch')
        with patch.object(launch,'guard'),patch.object(launch,'submit',return_value='1') as submit:
            for name,count in [('grid',32),('policy',64)]:
                launch.dispatch(root,cfg,name);args=submit.call_args.args[2]
                self.assertIn(f'--array=0-{count-1}%8',args)
                self.assertIn('--time=02:00:00',args)
                self.assertIn('--cpus-per-task=1',args)
                self.assertIn('--nice=10000',args)
                self.assertTrue(any(f'ROBUST_TASKS={count}' in x for x in args))
    def test_only_own_deployment_root(self):
        with self.assertRaisesRegex(ValueError,'deployment'):launch.guard(Path('/private/tmp/wrong-o3'),{})
    def test_auxiliary_no_retry_and_fixed_allocations(self):
        root=Path('/tmp/o3-synthetic');cfg=dict(account='test',partition='test',python='/fake/python',scontrol='/fake/scontrol',sbatch='/fake/sbatch')
        with patch.object(launch,'guard'),patch.object(launch,'submit',return_value='1') as submit:
            for name in ('probe','selection','analysis'):
                launch.dispatch(root,cfg,name);args=submit.call_args.args[2]
                self.assertIn('--no-requeue',args)
                self.assertIn('--time='+('00:05:00' if name=='probe' else '00:30:00'),args)
    def test_seed_inventory_and_generation_replay(self):
        book=json.loads((launch.HERE/'seedbook.json').read_text());inv=json.loads((launch.HERE/'historical_exclusions.json').read_text())
        self.assertEqual(inv['identity_sha256'],identity(inv))
        seen=set(inv['seeds']);g,gr=build_design.generate_bank(2,128,seen);p,pr=build_design.generate_bank(3,512,seen)
        self.assertEqual(g,book['grid']);self.assertEqual(p,book['policy']);self.assertEqual(gr,book['generation']['grid']);self.assertEqual(pr,book['generation']['policy'])
        self.assertFalse(set(g)&set(p));self.assertFalse((set(g)|set(p))&set(inv['seeds']))
    def test_historical_selected_receipt_binding(self):
        self.assertEqual(build_design.historical_selection()['selected_p'],.07614440228050331)
    def test_candidate_collision_rejection(self):
        seeds,_=build_design.generate_bank(2,3,set());seed2,receipt=build_design.generate_bank(2,2,{seeds[0]})
        self.assertEqual(seed2,seeds[1:]);self.assertEqual(receipt['rejected'],[dict(candidate_index=0,seed=seeds[0])])
    def test_bounded_restart_only_timeout(self):
        text=(launch.HERE/'array.sbatch').read_text()
        self.assertIn('SLURM_RESTART_COUNT:-0}',text);self.assertIn('"$result" -eq 75',text);self.assertIn('--wall-seconds 6900',text)
        self.assertNotIn('10500',text)

if __name__=='__main__':unittest.main()
