#!/usr/bin/env python3
import hashlib,json,os,sys,time,math
from pathlib import Path
RUN_DIR=Path(__file__).resolve().parent
ROOT=RUN_DIR.parent
sys.path.insert(0,str(ROOT/'CANDIDATE_A/src'))
import scalarsec
BASE=ROOT/'CANDIDATE_A/results/scalar_at_minima.json'
ANCHOR=ROOT/'CANDIDATE_A/results/anchor_scan_editorial.json'
OUT=ROOT/'CANDIDATE_A/results/scalar_at_minima_reviewed.json'
RESULT=RUN_DIR/'results/scalar_theta30_update.json'
OL=0.8398691309800983

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def atomic(path,data):
 tmp=path.with_name(path.name+'.tmp');tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n');os.replace(tmp,path)
def fp():return {'protocol_sha256':sha(RUN_DIR/'PROTOCOL.md'),'script_sha256':sha(__file__),'base_sha256':sha(BASE),'anchor_sha256':sha(ANCHOR)}
def main():
 started=time.time()
 if RESULT.is_file() and OUT.is_file():
  r=json.loads(RESULT.read_text())
  if r.get('status')=='COMPLETE' and r.get('fingerprints')==fp() and r.get('output_sha256')==sha(OUT):print('SCALAR_THETA30_UPDATE_R1: verified complete; no recomputation');return 0
 base=json.loads(BASE.read_text());result=scalarsec.run_scalar(theta_deg=30.0,mFP_H0=25.0,alpha=0.0,beta=3.0,Omega_L=OL)
 assert all(math.isfinite(float(x)) for x in result['X'].values())
 assert 5.0<result['zstar']<10.0 and result['Hzstar']>0
 newrow={'theta_deg':30.0,'Omega_L':OL,'family':'continuous_profile_minimum','mFP_H0':25.0,
         'zstar':result['zstar'],'Hzstar':result['Hzstar'],'I1':result['I1'],'I1_err':result['I1_err']}
 # Preserve the legacy gamma field's schema but mark it as non-article bookkeeping.
 newrow['log10Gamma_k0.05_h0.7']=result['log10_gamma'][(0.05,0.700)]
 out=dict(base);out['rows']=[newrow if r['theta_deg']==30.0 else r for r in base['rows']]
 out['source_anchor_json_sha256']=sha(ANCHOR)
 out['review_update']={'run_id':'SCALAR_THETA30_UPDATE_R1','base_sha256':sha(BASE),'rule':'only theta=30 row recomputed at corrected anchor','k_note':'k cancels from X and zstar; k and h fields are growth-only bookkeeping','scientific_pass':False}
 for a,b in zip(base['rows'],out['rows']):
  if a['theta_deg']!=30.0:assert a==b
 atomic(OUT,out)
 zvals=[r['zstar'] for r in out['rows']]
 result_data={'run_id':'SCALAR_THETA30_UPDATE_R1','status':'COMPLETE','success':True,'new_row':newrow,
              'zstar_range':[min(zvals),max(zvals)],'non30_rows_exact':True,'output_sha256':sha(OUT),
              'fingerprints':fp(),'elapsed_seconds':time.time()-started,'scientific_pass':False}
 atomic(RESULT,result_data);print(json.dumps(result_data,indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
