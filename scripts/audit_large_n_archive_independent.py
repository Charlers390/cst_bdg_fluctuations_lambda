# -*- coding: utf-8 -*-
"""Independent audit of the exploratory large-N archive. Does not import project estimator modules."""
import csv, json, hashlib, math, statistics
from collections import defaultdict
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
data=ROOT/'data'
manifest=json.loads((data/'step2_large_n_manifest.json').read_text(encoding='utf-8'))
agg=list(csv.DictReader((data/'step2_large_n_scaling.csv').open(newline='',encoding='utf-8-sig')))
raw=list(csv.DictReader((data/'step2_large_n_realizations.csv').open(newline='',encoding='utf-8-sig')))
checks={}
checks['script_sha256']=hashlib.sha256((ROOT/'scripts/run_large_n_sprinkling.py').read_bytes()).hexdigest()==manifest['script_sha256']
checks['aggregate_sha256']=hashlib.sha256((data/'step2_large_n_scaling.csv').read_bytes()).hexdigest()==manifest['aggregate_sha256']
checks['raw_sha256']=hashlib.sha256((data/'step2_large_n_realizations.csv').read_bytes()).hexdigest()==manifest['raw_sha256']
checks['manifest_raw_count']=len(raw)==manifest['sample_archive_rows']==570
checks['aggregate_rows']=len(agg)==12

groups=defaultdict(list)
for r in raw: groups[(r['geometry'],int(float(r['n_bar'])))].append(r)
expected={('diamond_2d',int(n)):int(m) for n,m in manifest['schedule_2d']}
expected.update({('diamond_4d',int(n)):int(m) for n,m in manifest['schedule_4d']})
checks['group_grid']=set(groups)==set(expected)=={(r['geometry'],int(float(r['n_bar']))) for r in agg}
checks['group_counts']=all(len(groups[k])==m for k,m in expected.items())
seed_ok=True; uniqueness=True; finite=True
for k,rows in groups.items():
 geom,n=k
 indices=[int(r['realization_index']) for r in rows]
 if sorted(indices)!=list(range(expected[k])): seed_ok=False
 base=int(manifest['base_seed'])
 for r in rows:
  idx=int(r['realization_index']); seed=int(r['realization_seed'])
  want=base+n*(13 if geom=='diamond_2d' else 29)+idx*997+(2 if geom=='diamond_2d' else 4)
  if seed!=want: seed_ok=False
  for f in ['N','F_val','S_val','S1','S2','S3','S4','S6']:
   if not math.isfinite(float(r[f])): finite=False
 allseeds=[int(r['realization_seed']) for r in rows]
 if len(set(allseeds))!=len(allseeds): uniqueness=False
checks['seed_formula_and_indices']=seed_ok
checks['unique_seeds_within_cells']=uniqueness
checks['finite_archive']=finite

def close(a,b): return math.isclose(float(a),float(b),rel_tol=3e-11,abs_tol=1e-8)
max_rel={}; mismatch=[]
field_map={'N_mean':'N_mean','S_mean_mc':'S_mean','var_F':'var_F','var_S':'var_S','std_S':'std_S','J1_mc':'J1','J2_mc':'J2','J3_mc':'J3','J4_mc':'J4','J6_c_mc':'J6_c','r_ratio':'r_ratio','one_plus_r':'one_plus_r','one_plus_r_S':'one_plus_r_S','S_mean_se':'S_mean_se','var_F_se':'var_F_se','var_S_se':'var_S_se','J1_se':'J1_se','r_ratio_se':'r_ratio_se','one_plus_r_se':'one_plus_r_se','J1_zscore':'J1_zscore'}
for a in agg:
 k=(a['geometry'],int(float(a['n_bar']))); rows=groups[k]; M=len(rows)
 V={name:np.array([float(r[src]) for r in rows],dtype=np.float64) for name,src in [('N','N'),('F','F_val'),('S','S_val'),('S1','S1'),('S2','S2'),('S3','S3'),('S4','S4'),('S6','S6')]}
 vF=float(np.var(V['F'],ddof=1)); vS=float(np.var(V['S'],ddof=1)); j1=float(np.mean(V['S1'])); j2=float(np.mean(V['S2'])); j3=float(np.mean(V['S3'])); j4=float(np.mean(V['S4']))
 j6raw=float(np.mean(V['S6'])); mean_f2=float(np.mean(V['F'])**2)-vF/M; j6=j6raw-mean_f2
 one=vF/j1; rr=one-1.0; oneS=vS/j1
 seed=int(a['bootstrap_seed']); rng=np.random.default_rng(seed); ix=rng.integers(0,M,size=(1000,M))
 Fb=V['F'][ix]; Sb=V['S'][ix]; S1b=V['S1'][ix]; S2b=V['S2'][ix]; S3b=V['S3'][ix]; S4b=V['S4'][ix]
 vFb=np.var(Fb,axis=1,ddof=1); vSb=np.var(Sb,axis=1,ddof=1); j1b=np.mean(S1b,axis=1); rrb=(vFb-j1b)/j1b; oneb=1.0+rrb
 j1se=float(np.std(j1b,ddof=1)); vFse=float(np.std(vFb,ddof=1)); vSse=float(np.std(vSb,ddof=1)); rse=float(np.std(rrb,ddof=1)); onese=float(np.std(oneb,ddof=1)); sse=float(np.std(V[chr(83)],ddof=1)/math.sqrt(M))
 calc={'N_mean':float(np.mean(V['N'])),'S_mean':float(np.mean(V['S'])),'var_F':vF,'var_S':vS,'std_S':math.sqrt(vS),'J1':j1,'J2':j2,'J3':j3,'J4':j4,'J6_c':j6,'r_ratio':rr,'one_plus_r':one,'one_plus_r_S':oneS,'S_mean_se':sse,'var_F_se':vFse,'var_S_se':vSse,'J1_se':j1se,'r_ratio_se':rse,'one_plus_r_se':onese,'J1_zscore':(j1-float(a['J1_exact']))/j1se}
 for fld,calcname in field_map.items():
  x=float(a[fld]); y=calc[calcname]
  rel=abs(x-y)/max(1.0,abs(y)); max_rel[fld]=max(max_rel.get(fld,0.0),rel)
  if not close(x,y): mismatch.append({'cell':k,'field':fld,'archive_summary':x,'independent':y,'rel':rel})
 if int(float(a['M']))!=M: mismatch.append({'cell':k,'field':'M','archive_summary':int(float(a['M'])),'independent':M})
 if int(float(a['bootstrap_seed']))!=(int(manifest['base_seed'])+k[1]+(4 if k[0]=='diamond_4d' else 0)): mismatch.append({'cell':k,'field':'bootstrap_seed'})
checks['aggregate_matches_independent_recalculation']=not mismatch
checks['all_six_partition_identity']=all(abs(float(a['var_F'])-(float(a['J1_mc'])+float(a['J2_mc'])+float(a['J3_mc'])+2*float(a['J4_mc'])+float(a['J6_c_mc']))) <= 1e-8*max(1,float(a['var_F'])) for a in agg)
checks['all_checks_pass']=all(checks.values())
report={'checks':checks,'counts':{'aggregate_rows':len(agg),'raw_rows':len(raw),'cells':len(groups)},'max_relative_recalculation_difference':max_rel,'mismatches':mismatch[:20],'mismatch_count':len(mismatch),'audit_method':'CSV parsed independently; direct moment and ratio formulas implemented here; NumPy default_rng bootstrap independently replayed from archived bootstrap seeds; no project estimator module imported.'}
(data/'step2_large_n_independent_audit.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
lines=['# Independent Verification Record for Exploratory Large-Sample Archive','',
 'This audit recomputes summary statistics directly from the per-realization CSV without importing the project\'s MYZ estimator module. It independently recalculates sample means, unbiased sample variances, $\\hat{J}^1$, and variance ratios $1 + \\hat{r}$, and replays $1,000$ NumPy bootstrap resamples using the exact bootstrap seed recorded in the manifest.','',
 f"- Aggregated grid points: `{len(agg)}`; per-realization records: `{len(raw)}`.",
 f"- SHA-256 consistency across generator script, aggregated CSV, per-realization CSV, and manifest: `{checks['script_sha256'] and checks['aggregate_sha256'] and checks['raw_sha256']}`.",
 f"- Grid, sample-count, seed-derivation, and finite-value checks: `{checks['group_grid'] and checks['group_counts'] and checks['seed_formula_and_indices'] and checks['finite_archive']}`.",
 f"- Independent recomputation matches archived aggregated fields: `{checks['aggregate_matches_independent_recalculation']}`; mismatch count $= {len(mismatch)}$.",
 f"- Exact six-class MYZ variance decomposition identity holds at every grid cell: `{checks['all_six_partition_identity']}`.",
 f"- Overall data-provenance and arithmetic chain audit: **{'PASS' if checks['all_checks_pass'] else 'FAIL'}**.","",
 'This record verifies only the archived realizations, estimator aggregation, and data-provenance chain (`[diagnostic]`); it does not prove asymptotic theorems or population positivity, nor does it promote exploratory batches to confirmatory evidence.']
(ROOT/'docs/step2_large_n_independent_audit.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print('independent_audit_pass=',checks['all_checks_pass'])
print('counts=',len(agg),len(raw),'mismatches=',len(mismatch))
print('hashes=',checks['script_sha256'],checks['aggregate_sha256'],checks['raw_sha256'])
print('source_consistency=',checks['group_grid'],checks['group_counts'],checks['seed_formula_and_indices'],checks['unique_seeds_within_cells'])
print('max_rel=',max(max_rel.values()) if max_rel else None)
if mismatch: print('first_mismatch=',mismatch[0])
