#!/usr/bin/env python3
"""Final bounded Ω_Λ profile with the corrected extended-h CMB fit."""
import hashlib,json,os,sys,time
from pathlib import Path
from scipy.optimize import minimize_scalar

RUN_DIR=Path(__file__).resolve().parent
ROOT=RUN_DIR.parent
sys.path.insert(0,str(ROOT/'THETA30_HBOUNDARY_CHECK'))
import hboundary_check as hc
import anchor_scan

RUN_ID='THETA30_EXTENDED_PROFILE_R1'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def atomic_json(path,payload):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name(path.name+'.tmp')
 with tmp.open('w',encoding='utf-8') as f:
  json.dump(payload,f,ensure_ascii=False,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno())
 os.chmod(tmp,0o644);os.replace(tmp,path)
def fingerprints():
 return {'protocol_sha256':sha(RUN_DIR/'EXTENDED_PROFILE_PROTOCOL.md'),
         'script_sha256':sha(Path(__file__)),
         'boundary_script_sha256':sha(RUN_DIR/'hboundary_check.py'),
         'inputs_sha256':sha(RUN_DIR/'INPUT_FINGERPRINTS.tsv'),
         'environment_sha256':sha(RUN_DIR/'ENVIRONMENT.json')}
def evaluate(OL,refs):
 cmb=hc.evaluate(OL)
 bao=float(anchor_scan.bao_chi2(30.0,OL));sne=float(anchor_scan.sne_chi2(30.0,OL))
 absolute={'BAO':bao,'SNe':sne,'CMB':cmb['CMB']};delta={k:absolute[k]-refs[k.lower()] for k in absolute}
 return {'Omega_L':float(OL),'absolute_chi2':absolute,'delta_chi2':delta,'joint_delta':float(sum(delta.values())),
         'joint_absolute':float(sum(absolute.values())),'cmb_fit':cmb,'success':True}

def main():
 started=time.time();result_path=RUN_DIR/'results/extended_profile.json';cp_path=RUN_DIR/'checkpoints/extended_complete.json'
 if result_path.is_file() and cp_path.is_file():
  cp=json.loads(cp_path.read_text())
  if cp.get('status')=='COMPLETE' and cp.get('success') is True and all(cp.get(k)==v for k,v in fingerprints().items()) and cp.get('output_sha256')==sha(result_path):
   print(f'{RUN_ID}: verified complete; no recomputation');return 0
 anchor_scan.bao.load_desi();anchor_scan.sne.load_pantheon()
 refs=json.loads((ROOT/'CANDIDATE_A/results/split_continuous.json').read_text())['references_chi2']
 try:
  def objective(OL):return evaluate(OL,refs)['joint_delta']
  res=minimize_scalar(objective,bounds=(0.835,0.843),method='bounded',options={'xatol':1e-8})
  assert res.success,res
  best=evaluate(float(res.x),refs)
  assert best['cmb_fit']['h']<0.94-1e-6
  previous=json.loads((ROOT/'THETA30_REFIT/results/theta30_refit.json').read_text())
  boundary=json.loads((RUN_DIR/'results/hboundary_check.json').read_text())
  payload={'run_id':RUN_ID,'status':'COMPLETE','success':True,'elapsed_seconds':time.time()-started,
           'fingerprints':fingerprints(),'bounded':{'success':bool(res.success),'status':int(res.status),
           'message':str(res.message),'nit':int(res.nit),'nfev':int(res.nfev)},'best':best,
           'current_point_extended':boundary['rows']['current'],'reviewer_point_extended':boundary['rows']['reviewer'],
           'previous_h_bounded_result':{'Omega_L':previous['bounded_point']['Omega_L'],'joint_delta':previous['bounded_point']['joint_delta']},
           'references':refs,'scientific_pass':False,'article_modified':False}
  atomic_json(result_path,payload)
  cp={'run_id':RUN_ID,'status':'COMPLETE','success':True,'elapsed_seconds':payload['elapsed_seconds'],**fingerprints(),
      'output':str(result_path.relative_to(RUN_DIR)),'output_sha256':sha(result_path)}
  atomic_json(cp_path,cp)
  print(json.dumps({'status':'COMPLETE','best':best,'bounded':payload['bounded'],'elapsed_seconds':payload['elapsed_seconds']},indent=2),flush=True)
  return 0
 except Exception as exc:
  atomic_json(cp_path,{'run_id':RUN_ID,'status':'FAILED','success':False,'error':f'{type(exc).__name__}: {exc}',**fingerprints()})
  raise
if __name__=='__main__':raise SystemExit(main())
