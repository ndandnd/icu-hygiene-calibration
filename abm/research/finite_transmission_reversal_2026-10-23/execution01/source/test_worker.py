"""Synthetic atomic/resume/freeze checks; backend simulation is replaced by a stub."""
import argparse
import importlib.util
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import json
import worker

class Tests(unittest.TestCase):
    def test_interruption_resume_and_frozen_source_change(self):
        with tempfile.TemporaryDirectory() as folder:
            here=Path(folder);cfg=here/'configs/probe.json';cfg.parent.mkdir();raw=json.loads((worker.HERE/'configs/probe.json').read_text());raw['seeds']=raw['seeds'][:1];raw['scenarios']=raw['scenarios'][:1];cfg.write_text(json.dumps(raw))
            args=argparse.Namespace(config=cfg,output=here/'bank',task_index=0,task_count=1,wall_seconds=60)
            parent=dict(identity_sha256='synthetic-parent',files={})
            fake=SimpleNamespace(WorkflowRobustnessModel=object)
            with patch.object(worker,'HERE',here),patch.object(worker,'verify',return_value=parent),patch.object(worker,'verify_config',return_value=parent),patch.object(worker,'runtime',return_value={'python':'synthetic'}),patch.dict('sys.modules',{'workflow_variant':fake}):
                with patch.object(worker.backend,'simulate_pair',side_effect=TimeoutError('stub interruption')):
                    with self.assertRaises(TimeoutError):worker.work(args)
                self.assertFalse(list((args.output/'completed').glob('*.json')))
                with patch.object(worker.backend,'simulate_pair',side_effect=lambda job,*args,**kwargs:dict(job,status='complete')) as simulator:
                    self.assertEqual(worker.work(args),0);self.assertEqual(simulator.call_count,1)
                    self.assertEqual(worker.work(args),0);self.assertEqual(simulator.call_count,1)
                row=json.loads(next((args.output/'completed').glob('*.json')).read_text());self.assertEqual(row['identity'],json.loads((args.output/'manifest.json').read_text())['identity'])
                # Same partition cannot resume with a changed freeze identity.
                with patch.object(worker,'verify',return_value=dict(identity_sha256='changed',files={})):
                    with self.assertRaises(ValueError):worker.work(args)
    def test_no_production_without_bound_replay(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'probe.json';path.write_text(json.dumps(dict(status='passed',production=False,reference_verified=True,parent_freeze_identity='x')))
            with self.assertRaisesRegex(ValueError,'production probe'):worker.production_anchor(path,'x',{})

if __name__=='__main__':unittest.main()
