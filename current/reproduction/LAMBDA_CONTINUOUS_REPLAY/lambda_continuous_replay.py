#!/usr/bin/env python3
import concurrent.futures,hashlib,json,math,os,sys,time
from pathlib import Path
from scipy.optimize import minimize
RUN_DIR=Path(__file__).resolve().parent
ROOT=RUN_DIR.parent
sys.path.insert(0,str(ROOT/'CANDIDATE_A/src'))
from probes import cmb
RUN_ID='LAMBDA_CONTINUOUS_REPLAY_R1'
THETAS=[10.0,12.2,15.0,18.3,20.0,25.0,30.0]
STARTS=[0.25,0.50,0.75]
OUT=RUN_DIR/'results/lambda_continuous_replay.json'
WORKERS=min(2,len(os.sched_getaffinity(0)))

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def atomic(path,data):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name(path.name+'.tmp')
 with tmp.open('w') as f:
  json.dump(data,f,ensure_ascii=False,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno())
 os.chmod(tmp,0o644);os.replace(tmp,path)
def fp():return {'protocol_sha256':sha(RUN_DIR/'PROTOCOL.md'),'script_sha256':sha(__file__),'cmb_source_sha256':sha(ROOT/'CANDIDATE_A/src/probes/cmb.py'),'core_source_sha256':sha(ROOT/'CANDIDATE_A/src/core.py'),'environment_sha256':sha(RUN_DIR/'ENVIRONMENT.json')}
def unit_path(th):return RUN_DIR/'results/units'/f'theta_{th:.1f}.json'
def valid_unit(th):
 p=unit_path(th)
 if not p.is_file():return False
 d=json.loads(p.read_text());return d.get('status')=='COMPLETE' and d.get('accepted') is True and d.get('fingerprints')==fp()
def run_theta(th):
 runs=[]
 for lam0 in STARTS:
  def obj(p):
   h,wb,lam=map(float,p)
   if not (0.55<h<0.88 and 0.015<wb<0.025 and 0.0<lam<1.0):return 1e10
   return float(cmb.chi2(cmb.vec_bimetric_m(cmb.Model(theta_deg=th,Omega_L=0.699),h,wb,lam)[0]))
  res=minimize(obj,[0.69,0.022372,lam0],method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-12,'maxiter':8000,'maxfev':8000})
  runs.append({'start_lambda':lam0,'success':bool(res.success),'status':int(res.status),'message':str(res.message),'h':float(res.x[0]),'wb':float(res.x[1]),'lambda':float(res.x[2]),'chi2':float(res.fun),'nit':int(res.nit),'nfev':int(res.nfev)})
  cmb._Y_CACHE.clear()
 good=sorted([r for r in runs if r['success']],key=lambda r:r['chi2'])
 accepted=False
 if len(good)>=2:
  best=good[0];second=good[1]
  accepted=(best['status']==0 and best['chi2']<1e-5 and 1e-5<best['lambda']<1-1e-5 and abs(best['lambda']-second['lambda'])<2e-4 and abs(best['chi2']-second['chi2'])<1e-6 and all(math.isfinite(best[k]) for k in ['h','wb','lambda','chi2']))
 return {'run_id':RUN_ID,'status':'COMPLETE','theta':th,'runs':runs,'accepted':accepted,'best':good[0] if good else None,'fingerprints':fp()}
def main():
 started=time.time();completed={}
 for th in THETAS:
  if valid_unit(th):completed[th]=json.loads(unit_path(th).read_text());print('RESUME',th,flush=True)
 pending=[th for th in THETAS if th not in completed]
 if pending:
  with concurrent.futures.ProcessPoolExecutor(max_workers=WORKERS) as pool:
   futures={pool.submit(run_theta,th):th for th in pending}
   for fut in concurrent.futures.as_completed(futures):
    th=futures[fut];data=fut.result();atomic(unit_path(th),data);completed[th]=data
    print('COMPLETE',th,'accepted',data['accepted'],'lambda',data['best']['lambda'],'chi2',data['best']['chi2'],flush=True)
 accepted=all(completed[th]['accepted'] for th in THETAS)
 result={'run_id':RUN_ID,'status':'COMPLETE','success':True,'accepted':accepted,'workers':WORKERS,'units':[completed[th] for th in THETAS],'elapsed_seconds':time.time()-started,'fingerprints':fp(),'scientific_pass':False,'article_modified':False}
 atomic(OUT,result);print(json.dumps({'status':'COMPLETE','accepted':accepted,'rows':[{'theta':th,'lambda':completed[th]['best']['lambda'],'chi2':completed[th]['best']['chi2']} for th in THETAS]},indent=2));return 0 if accepted else 1
if __name__=='__main__':raise SystemExit(main())
