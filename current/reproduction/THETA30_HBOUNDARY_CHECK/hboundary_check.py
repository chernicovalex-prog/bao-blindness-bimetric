#!/usr/bin/env python3
"""THETA30_HBOUNDARY_CHECK_R1: only h upper boundary changes to 0.94."""
import hashlib,json,os,sys,time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

RUN_DIR=Path(__file__).resolve().parent
ROOT=RUN_DIR.parent
SRC=ROOT/'CANDIDATE_A/src'
sys.path.insert(0,str(SRC))
from core import Model
from probes import cmb
import anchor_scan

RUN_ID='THETA30_HBOUNDARY_CHECK_R1'
H_UPPER=0.94
POINTS={'current':0.8378279674394584,'reviewer':0.8399}

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def atomic_json(path,payload):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name(path.name+'.tmp')
 with tmp.open('w',encoding='utf-8') as f:
  json.dump(payload,f,ensure_ascii=False,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno())
 os.chmod(tmp,0o644);os.replace(tmp,path)

def fingerprints():
 return {'protocol_sha256':sha(RUN_DIR/'PROTOCOL.md'),'script_sha256':sha(Path(__file__)),
         'inputs_sha256':sha(RUN_DIR/'INPUT_FINGERPRINTS.tsv'),'environment_sha256':sha(RUN_DIR/'ENVIRONMENT.json')}

def evaluate(OL):
 model=Model(theta_deg=30.0,Omega_L=OL)
 def objective(p):
  h,wb=p
  if not (0.55<h<H_UPPER and 0.015<wb<0.025):return 1e10
  return cmb.chi2(cmb.vec_bimetric_m(model,h,wb)[0])
 best,x0=1e10,None
 for h in np.linspace(0.60,0.85,18):
  for wb in np.linspace(0.016,0.024,13):
   v=objective([h,wb])
   if v<best:best,x0=v,[h,wb]
 res=minimize(objective,x0,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-12,'maxiter':4000})
 h,wb=map(float,res.x);vec,Om=cmb.vec_bimetric_m(model,h,wb);value=float(cmb.chi2(vec));cmb._Y_CACHE.clear()
 assert res.success,res
 assert h < H_UPPER-1e-6,(OL,h,res)
 return {'Omega_L':OL,'CMB':value,'h':h,'wb':wb,'Om':float(Om),'success':bool(res.success),
         'status':int(res.status),'message':str(res.message),'nit':int(res.nit),'nfev':int(res.nfev),
         'h_upper':H_UPPER,'new_boundary_contact':False}

def valid_complete():
 result=RUN_DIR/'results/hboundary_check.json';checkpoint=RUN_DIR/'checkpoints/complete.json'
 if not result.is_file() or not checkpoint.is_file():return False
 cp=json.loads(checkpoint.read_text())
 return cp.get('status')=='COMPLETE' and cp.get('success') is True and all(cp.get(k)==v for k,v in fingerprints().items()) and cp.get('output_sha256')==sha(result)

def main():
 started=time.time();result_path=RUN_DIR/'results/hboundary_check.json'
 if valid_complete():print(f'{RUN_ID}: verified complete; no recomputation');return 0
 anchor_scan.bao.load_desi();anchor_scan.sne.load_pantheon()
 previous=json.loads((ROOT/'THETA30_REFIT/results/theta30_refit.json').read_text())
 rows={}
 try:
  for name,OL in POINTS.items():
   print('START',name,OL,flush=True)
   cmb_row=evaluate(OL)
   bao=float(anchor_scan.bao_chi2(30.0,OL));sne=float(anchor_scan.sne_chi2(30.0,OL))
   joint=cmb_row['CMB']+bao+sne
   rows[name]={**cmb_row,'BAO_absolute':bao,'SNe_absolute':sne,'joint_absolute':float(joint),
               'previous_CMB':previous['points'][name]['absolute_chi2']['CMB'],
               'previous_joint_absolute':previous['points'][name]['joint_absolute']}
   print('EXTENDED_POINT',name,rows[name],flush=True)
  payload={'run_id':RUN_ID,'status':'COMPLETE','success':True,'elapsed_seconds':time.time()-started,
           'fingerprints':fingerprints(),'h_upper':H_UPPER,'rows':rows,'scientific_pass':False,'article_modified':False}
  atomic_json(result_path,payload)
  cp={'run_id':RUN_ID,'status':'COMPLETE','success':True,'elapsed_seconds':payload['elapsed_seconds'],**fingerprints(),
      'output':str(result_path.relative_to(RUN_DIR)),'output_sha256':sha(result_path)}
  atomic_json(RUN_DIR/'checkpoints/complete.json',cp)
  print(json.dumps({'status':'COMPLETE','rows':rows,'elapsed_seconds':payload['elapsed_seconds']},indent=2),flush=True)
  return 0
 except Exception as exc:
  atomic_json(RUN_DIR/'checkpoints/complete.json',{'run_id':RUN_ID,'status':'FAILED','success':False,
                                                   'error':f'{type(exc).__name__}: {exc}',**fingerprints()})
  raise

if __name__=='__main__':raise SystemExit(main())
