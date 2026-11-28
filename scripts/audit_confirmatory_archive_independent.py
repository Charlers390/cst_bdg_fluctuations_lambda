# -*- coding: utf-8 -*-
"""Independent audit of confirmatory CSVs; does not import the run/estimator modules."""
import csv,hashlib,json,math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import norm
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'
MASTER=20261027; B=10000

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for x in iter(lambda:f.read(1<<20),b''):h.update(x)
 return h.hexdigest()

def seed(batch,geom,grid,rep):
 gid=2 if geom=='diamond_2d' else 4
 return int(np.random.SeedSequence([MASTER,int(batch),gid,int(grid),int(rep)]).generate_state(1,dtype=np.uint32)[0])

def bca(boot,theta,jack,alphas):
 n=len(boot);p=(np.sum(boot<theta)+.5*np.sum(boot==theta))/n
 p=min(1-.5/n,max(.5/n,float(p)));z0=float(norm.ppf(p))
 d=float(np.mean(jack))-jack;den=6*float(np.sum(d*d))**1.5;acc=float(np.sum(d**3))/den if den else 0.0
 ps=[]
 for a in alphas:
  zz=z0+float(norm.ppf(a));q=1-acc*zz
  ps.append(min(1.,max(0.,float(norm.cdf(z0+zz/q)))) if abs(q)>1e-12 else (1. if zz>0 else 0.))
 return np.quantile(boot,ps,method='linear')

def close(x,y):return math.isclose(float(x),float(y),rel_tol=5e-10,abs_tol=1e-8)

files={k:DATA/v for k,v in {'raw':'step2_confirmatory_realizations.csv','aggregate':'step2_confirmatory_scaling.csv','checks':'step2_confirmatory_algorithm_checks.csv','manifest':'step2_confirmatory_manifest.json'}.items()}
if not all(p.exists() for p in files.values()):raise FileNotFoundError('Confirmatory output set is incomplete.')
m=json.loads(files['manifest'].read_text(encoding='utf-8'))
raw=list(csv.DictReader(files['raw'].open(newline='',encoding='utf-8-sig')))
agg=list(csv.DictReader(files['aggregate'].open(newline='',encoding='utf-8-sig')))
checks=list(csv.DictReader(files['checks'].open(newline='',encoding='utf-8-sig')))
results={}
results['status_label']=m.get('status')=='COMPLETED_PENDING_INDEPENDENT_AUDIT'
results['hashes_match']= (m.get('script_sha256')==sha(ROOT/'scripts/run_large_n_confirmatory.py') and m.get('protocol_sha256')==sha(ROOT/'docs/step2_mc_preregistration.md') and m.get('raw_sha256')==sha(files['raw']) and m.get('aggregate_sha256')==sha(files['aggregate']) and m.get('algorithm_checks_sha256')==sha(files['checks']))
results['row_counts_match']=(len(raw)==3600 and len(agg)==48 and len(checks)==36 and m.get('sample_count')==3600)
results['algorithm_checks_pass']=all(x['passed'].lower()=='true' and float(x['max_relative_difference'])<=1e-7 for x in checks)
results['seed_uniqueness']=len({int(x['realization_seed']) for x in raw})==3600
seed_bad=[];groups=defaultdict(list)
for r in raw:
 geom=r['geometry'];nbar=int(float(r['n_bar']));bi=int(r['batch_index']);grid=int(r['grid_id']);rep=int(r['realization_index'])
 groups[(r['batch_id'],geom,nbar)].append(r)
 if int(r['realization_seed'])!=seed(bi,geom,grid,rep):seed_bad.append((r['batch_id'],geom,nbar,rep))
 if int(float(r['N']))<0:seed_bad.append(('negative_N',geom,nbar,rep))
results['seedsequence_rederived']=not seed_bad
expected={('diamond_2d',n):100 for n in [1000,2500,5000,10000,25000,50000,100000]}
expected.update({('diamond_4d',n):100 for n in [1000,2000,4000,8000,12800]})
results['three_batches_each_cell_100']=all(len(groups[('batch_%02d'%b,g,n)])==100 for b in (1,2,3) for (g,n) in expected)

mismatch=[];max_rel={};gate_fail=[];coverage=[]
for a in agg:
 geom=a['geometry'];nbar=int(float(a['n_bar']));grid=int(a['grid_id']);bid=a['batch_id']
 rows=[r for r in raw if r['geometry']==geom and int(float(r['n_bar']))==nbar and (bid=='ALL_3' or r['batch_id']==bid)]
 M=len(rows);X={k:np.asarray([float(r[k]) for r in rows],dtype=np.float64) for k in ['N','F_val','S_val','S1','S2','S3','S4','S6']}
 vf=float(np.var(X['F_val'],ddof=1));vs=float(np.var(X['S_val'],ddof=1));j1=float(np.mean(X['S1']));j2=float(np.mean(X['S2']));j3=float(np.mean(X['S3']));j4=float(np.mean(X['S4']))
 j6=float(np.mean(X['S6'])-(np.mean(X['F_val'])**2-vf/M));theta=vf/j1 if j1>0 else float('nan')
 bi= (9000+(2 if geom=='diamond_2d' else 4)*100+grid) if bid=='ALL_3' else int(bid[-2:])*100
 bs=seed(bi,geom,grid,1000000)
 if bs!=int(a['bootstrap_seed']):mismatch.append((bid,geom,nbar,'bootstrap_seed'))
 rng=np.random.default_rng(bs);ix=rng.integers(0,M,size=(B,M));Fb=X['F_val'][ix];S1b=X['S1'][ix]
 vfb=np.var(Fb,axis=1,ddof=1);j1b=np.mean(S1b,axis=1);invalid=int(np.sum(j1b<=0));ok=j1b>0
 ratio=np.full(B,np.nan);ratio[ok]=vfb[ok]/j1b[ok]
 jack=[]
 for k in range(M):
  mask=np.ones(M,dtype=bool);mask[k]=False;den=float(np.mean(X['S1'][mask]))
  jack.append(float(np.var(X['F_val'][mask],ddof=1)/den) if den>0 else float('nan'))
 jack=np.asarray(jack)
 if invalid or not np.all(np.isfinite(jack)):
  ci95=(float('nan'),float('nan'));low99=float('nan')
 else:
  ci95=bca(ratio,theta,jack,[.025,.975]);low99=float(bca(ratio,theta,jack,[.01])[0])
 j1ci=np.quantile(j1b,[.025,.975],method='linear');j1se=float(np.std(j1b,ddof=1))
 calc={'M':M,'N_mean':np.mean(X['N']),'S_mean_mc':np.mean(X['S_val']),'S_mean_se':np.std(X['S_val'],ddof=1)/math.sqrt(M),
       'var_F':vf,'var_S':vs,'J1_mc':j1,'J1_se_boot':j1se,'J1_ci95_low':j1ci[0],'J1_ci95_high':j1ci[1],
       'J1_mc_over_exact':j1/float(a['J1_exact']),'J1_relative_error':abs(j1/float(a['J1_exact'])-1),
       'J1_zscore':(j1-float(a['J1_exact']))/j1se if j1se else float('nan'),
       'J1_ci95_covers_exact':j1ci[0]<=float(a['J1_exact'])<=j1ci[1],
       'J2_mc':j2,'J3_mc':j3,'J4_mc':j4,'J6_c_mc':j6,'partition_residual':abs(vf-(j1+j2+j3+2*j4+j6)),
       'one_plus_r':theta,'one_plus_r_bca95_low':ci95[0],'one_plus_r_bca95_high':ci95[1],
       'one_plus_r_bca99_lower':low99,'bootstrap_invalid_denominator_count':invalid,
       'accept_relative_error_lt_0p5pct':abs(j1/float(a['J1_exact'])-1)<.005,
       'accept_bca99_lower_gt_0':math.isfinite(low99) and low99>0 and invalid==0}
 for k,v in calc.items():
  if isinstance(v,(bool,np.bool_)):same=str(v).lower()==a[k].lower()
  elif k=='M':same=int(float(a[k]))==int(v)
  else:same=close(a[k],v) if math.isfinite(float(v)) else not math.isfinite(float(a[k]))
  if not same:mismatch.append((bid,geom,nbar,k,a[k],float(v) if not isinstance(v,(bool,np.bool_)) else bool(v)))
  if k in ('J1_relative_error','one_plus_r_bca99_lower'):max_rel[k]=max(max_rel.get(k,0),abs(float(a[k])-float(v))) if math.isfinite(float(v)) else max_rel.get(k,0)
 if bid!='ALL_3':
  if not calc['accept_relative_error_lt_0p5pct'] or not calc['accept_bca99_lower_gt_0']:gate_fail.append((bid,geom,nbar,calc['J1_relative_error'] if 'J1_relative_error' in calc else abs(j1/float(a['J1_exact'])-1),low99,invalid))
  coverage.append(bool(calc['J1_ci95_covers_exact']))
results['aggregate_recalculation_matches']=not mismatch
results['all_48_bc_a_replayed']=not any('one_plus_r_bca' in str(x) for x in mismatch)
results['precision_gate_failed_cells']=len([x for x in gate_fail if x[3]>=.005])
results['bca99_gate_failed_cells']=len([x for x in gate_fail if x[4]<=0 or x[5]>0])
results['j1_interval_coverage_count']=sum(coverage)
results['j1_interval_coverage_total']=len(coverage)
results['consistency_audit_pass']=all(results[k] for k in ['status_label','hashes_match','row_counts_match','algorithm_checks_pass','seed_uniqueness','seedsequence_rederived','three_batches_each_cell_100','aggregate_recalculation_matches'])
results['confirmatory_empirical_gate_pass']=results['consistency_audit_pass'] and len(gate_fail)==0
report={'checks':results,'counts':{'raw':len(raw),'aggregate':len(agg),'algorithm_checks':len(checks),'primary_batch_cell_rows':36,'pooled_secondary_rows':12},
 'mismatch_count':len(mismatch),'mismatches':mismatch[:30],'gate_failures':gate_fail[:50],
 'method':'Independent CSV parsing, first-principles sample moments, independently rederived SeedSequence seeds, independent replay of 10,000-resample bootstrap and BCa formulas; no import of the confirmatory runner or project estimator modules.'}
out=DATA/'step2_confirmatory_independent_audit.json';out.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
fail_desc=', '.join(f'`{b} {g} Nbar={n}` (rel. err. $= {100*re:.4f}\\%$)' for b,g,n,re,_,_ in gate_fail if re>=.005) or 'none'
lines=['# Independent Verification of Confirmatory Large-Sample Archive', '',
 'This audit does not import the confirmatory runner or any project estimator module; it independently recomputes point estimates, seed trees, bootstrap/BCa confidence intervals, and precision/positivity criteria directly from the per-realization CSV archive.', '',
 '- Per-realization / aggregated / algorithm-comparison row counts: `{}/{}/{}`.'.format(len(raw),len(agg),len(checks)),
 '- SHA-256 hash match across manifest, source code, preregistration, and all three data files: `{}`.'.format(results['hashes_match']),
 '- Verification of 3 batches $\\times$ 100 realizations per grid cell and all 3,600 `SeedSequence` realization seeds: `{}`.'.format(results['three_batches_each_cell_100'] and results['seedsequence_rederived'] and results['seed_uniqueness']),
 '- All 36 matched-realization algorithm cross-checks passed: `{}`.'.format(results['algorithm_checks_pass']),
 '- Independent recomputation matches all 48 aggregated rows and all BCa intervals: `{}`.'.format(results['aggregate_recalculation_matches']),
 '- Precision-gate failures across the 36 batch-grid cells: `{}`; one-sided 99% lower-bound gate failures: `{}`.'.format(results['precision_gate_failed_cells'],results['bca99_gate_failed_cells']),
 '- Cells failing the precision gate: {}.'.format(fail_desc),
 '- Per-batch $J^1$ 95% interval coverage count: `{}/{}`.'.format(results['j1_interval_coverage_count'],results['j1_interval_coverage_total']),
 '- Data and computation integrity audit: **{}**; preregistered confirmatory empirical gate: **{}**.'.format('PASS' if results['consistency_audit_pass'] else 'FAIL','PASS' if results['confirmatory_empirical_gate_pass'] else 'FAIL'),
 '', 'These results support only the preregistered observation grid and finite-sample ensembles (`[diagnostic]`); they do not constitute an analytic proof of continuous-parameter positivity, 4D non-nested asymptotic classification, or FLRW quadrature convergence.']
(ROOT/'docs/step2_confirmatory_independent_audit.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print('audit_complete',results['consistency_audit_pass'],'empirical_gate',results['confirmatory_empirical_gate_pass'],'mismatches',len(mismatch),'J1_coverage',sum(coverage),len(coverage))
