"""Prospective synthetic accounting and inference checks; no study outcomes."""
import copy
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

spec=importlib.util.spec_from_file_location('_new_workflow_analysis',Path(__file__).with_name('analyze.py'))
a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
v=a.accounting
SOFTWARE=dict(v.PACKAGES,python='3.12.3 (artificial fixture)')


def start():
    s={k:(0. if k in v.EXPOSURES else 0) for k in v.COUNTERS}
    s.update(total_ticks=0,census=30,colonized_census=2,cumul_patients=30,imported_colonizations=2,
        environment_contaminated_site_days=0.,environment_contaminated_sites_endpoint=0,
        hygiene_counts_by_role={r:dict.fromkeys(v.HYGIENE,0) for r in ('Nurse','Dr','XrayDr')},
        response_counts={k:{} for k in v.RESPONSE_KINDS})
    return s


def period(before,n,count):
    end=copy.deepcopy(before);blocks=[]
    for day in range(n):
        response={k:{} for k in v.RESPONSE_KINDS}
        response.update(pickups={'patient':2},pickups_by_completion_state={'completed':2},
            acquisitions_by_patient_source_status={'imported':count},acquisitions_by_route={'patient_pickup':count},
            acquisitions_by_opportunities={'0':count},acquisitions_by_route_and_opportunities={'patient_pickup|0':count},
            hand_at_risk_opportunities={'1':2},hand_cleared_opportunities={'1':2},
            environment_events={'scheduled_clear':30,'discharge_clear':1})
        b=dict.fromkeys(v.COUNTERS,0)
        roles={r:dict.fromkeys(v.HYGIENE,0) for r in ('Nurse','Dr','XrayDr')}
        roles['Nurse']=dict(zip(v.HYGIENE,(40,36,2,2)))
        b.update(acquired_colonizations=count,cumul_patients=1,discharged_patients=1,
            bed_visits=40,patient_contacts=40,environment_contacts=20,patient_days=30.,susceptible_patient_days=28.,
            hygiene_opportunity_count=40,hygiene_completion_count=36,hygiene_effective_clear_count=2,
            hygiene_decontamination_count=2,environment_contaminated_site_days=0.,ticks=2592,days=1.,
            day_start=float(day),day_end=float(day+1),hygiene_counts_by_role=roles,response_counts=response,
            mean_census=30.,mean_susceptible_census=28.,colonized_patient_days=2.,mean_colonized_census=2.,
            mean_environment_contaminated_fraction=0.,acquired_per_1000_patient_days=1000*count/30,
            acquired_per_1000_susceptible_patient_days=1000*count/28)
        for key in ('census','colonized_census','environment_contaminated_sites_endpoint'):
            b[key+'_start']=b[key+'_end']=before[key]
        for key in v.COUNTERS+('environment_contaminated_site_days',):end[key]+=b[key]
        end['total_ticks']+=2592
        for group in ('hygiene_counts_by_role','response_counts'):
            for category,counts in b[group].items():
                for key,value in counts.items():end[group][category][key]=end[group][category].get(key,0)+value
        blocks.append(b)
    total={key:end[key]-before[key] for key in v.COUNTERS+('environment_contaminated_site_days',)}
    total.update(ticks=2592*n,days=float(n),mean_census=30.,mean_susceptible_census=28.,
        colonized_patient_days=2.*n,mean_colonized_census=2.,mean_environment_contaminated_fraction=0.,
        acquired_per_1000_patient_days=1000*count/30,acquired_per_1000_susceptible_patient_days=1000*count/28,
        hygiene_counts_by_role={r:{k:end['hygiene_counts_by_role'][r][k]-before['hygiene_counts_by_role'][r][k]
            for k in v.HYGIENE} for r in ('Nurse','Dr','XrayDr')},
        response_counts={kind:{k:end['response_counts'][kind][k]-before['response_counts'][kind].get(k,0)
            for k in end['response_counts'][kind]} for kind in v.RESPONSE_KINDS})
    for key in ('census','colonized_census','environment_contaminated_sites_endpoint'):
        total[key+'_start']=before[key];total[key+'_end']=end[key]
    return total,blocks,end


def fixture(shared=False):
    sc=dict(id='combined',p=.2,h0=.9,h1=.9 if shared else .95,rho=.5,e=.8,
        opportunities='zone_separate',environment_multiplier=1.)
    cfg=dict(scenarios=[sc],seeds=[123],warmup_days=90,observation_days=56,block_days=1,
             model_overrides=dict(prob_patient_sick=.03,initial_environment_contaminated=False))
    initial=start();warm,blocks,boundary=period(initial,90,1);arms={}
    for name,h,count in (('baseline',sc['h0'],1),('policy',sc['h1'],0)):
        obs,daily,end=period(boundary,56,count)
        arms[name]=dict(h=h,observation=obs,observation_blocks=daily,final_snapshot=end)
    if shared:arms['policy']={'shared_with':'baseline'}
    row=dict(job_id=0,scenario=sc,seed=123,status='complete',identity='synthetic',execution=dict(SOFTWARE,platform='Linux-fixture'),
        distinct_observation_trajectories=1 if shared else 2,warmup_executions=1,executed_ticks_per_trajectory=378432,
        model_kwargs=dict(v.MODEL,seed=123,prob_transmission=.2,icu_hcw_wash_rate=.9,outside_hcw_wash_rate=.9,
            hygiene_opportunities='zone_separate',hygiene_autocorrelation=.5,hygiene_efficacy=.8,environment_multiplier=1.),
        initial_snapshot=initial,warmup_snapshot=boundary,warmup=warm,warmup_blocks=blocks,arms=arms)
    return row,cfg


class Tests(unittest.TestCase):
    def test_pair_and_baseline_full_daily_accounting(self):
        row,cfg=fixture();self.assertEqual(a.validate_records([row],cfg).tolist(),[[[56.,1680.,0.,1680.]]])
        row,cfg=fixture(True);self.assertEqual(a.validate_records([row],cfg).tolist(),[[[56.,1680.,56.,1680.]]])
    def test_accounting_fail_closed(self):
        row,cfg=fixture();row['seed']=124
        with self.assertRaises(ValueError):a.validate_records([row],cfg)
        row,cfg=fixture();row['arms']['baseline']['observation']['acquired_colonizations']+=1
        with self.assertRaises(ValueError):a.validate_records([row],cfg)
        row,cfg=fixture()
        with self.assertRaises(ValueError):a.validate_records([],cfg)
    def test_selector_zero_nonmonotone_and_lowest_bracket(self):
        self.assertEqual(a.choose([(.1,0),(.2,4)])['status'],'failed')
        self.assertEqual(a.choose([(.1,3),(.2,3)])['selected_p'],.1)
        self.assertEqual(a.choose([(.1,4),(.2,1)])['status'],'failed')
        self.assertAlmostEqual(a.choose([(.1,1.5),(.2,6)])['selected_p'],.1*2**.5)
    def test_shared_seed_bootstrap_pooled_estimand(self):
        # Vary denominators to make mean per-record fractions the wrong answer.
        cfg=dict(scenarios=[dict(id='combined',h1=.95),dict(id='imperfect',h1=.95)])
        x=np.empty((512,2,4))
        x[:256]=[[10,1000,2,900],[10,1000,5,1100]]
        x[256:]=[[1,200,0,300],[1,200,1,100]]
        report=a.summarize_values(x,cfg)
        F=a.estimates(x.sum(0),512)[:,2]
        self.assertAlmostEqual(report['primary_contrasts'][0]['estimate'],F[0]-F[1])
        self.assertEqual(report['primary_contrasts'][0]['uncertainty']['level'],.95)
        self.assertEqual(len(report['primary_contrasts']),1)
        self.assertEqual(report['bootstrap_draws'],20000)
        # Identical profile seed vectors give an exactly zero paired difference.
        x[:,1]=x[:,0];r=a.summarize_values(x,cfg)
        self.assertEqual(r['primary_contrasts'][0]['uncertainty']['interval'],[0.,0.])
    def test_selection_fails_without_policy_and_reuses_historical_p(self):
        cfg=json.loads((a.HERE/'configs/grid.json').read_text());seeds=json.loads((a.HERE/'seedbook.json').read_text())['policy']
        x=np.zeros((128,4,4));x[:,:,1]=x[:,:,3]=1000
        with patch.object(a,'DRAWS',50):r=a.select_values(x,cfg,seeds)
        self.assertIsNone(r['policy_config']);self.assertEqual(r['profiles']['combined']['status'],'failed')
        # Construct positive rates crossing3 on the middle bracket.
        x[:,:,0]=x[:,:,2]=[1,2,4,8]
        with patch.object(a,'DRAWS',50):r=a.select_values(x,cfg,seeds)
        self.assertEqual([s['id'] for s in r['policy_config']['scenarios']],['combined','imperfect'])
        self.assertEqual(r['policy_config']['scenarios'][1]['p'],.07614440228050331)
        self.assertEqual(r['policy_config']['seeds'],seeds)
    def test_zero_baseline_reports_undefined(self):
        x=np.zeros((512,2,4));x[:,:,1]=x[:,:,3]=1000
        cfg=dict(scenarios=[dict(id='combined',h1=.95),dict(id='imperfect',h1=.95)])
        with patch.object(a,'DRAWS',50):r=a.summarize_values(x,cfg)
        self.assertIsNone(r['primary_contrasts'][0]['estimate'])
        self.assertIsNone(r['primary_contrasts'][0]['uncertainty']['interval'])
        self.assertEqual(r['primary_contrasts'][0]['uncertainty']['undefined_draws'],50)

if __name__=='__main__':unittest.main()
