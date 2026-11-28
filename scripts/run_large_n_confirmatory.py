# -*- coding: utf-8 -*-
"""Pre-registered confirmatory large-N run; never overwrites exploratory artifacts."""
from __future__ import annotations
import concurrent.futures
import contextlib
import csv
import hashlib
import io
import json
import math
import os
import pathlib
import platform
import sys
import time
from collections import defaultdict
import numpy as np
import scipy
from scipy.stats import norm

ROOT=pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from src.sprinkling_engine import (sprinkle_2d_diamond,sprinkle_4d_diamond,
    build_causal_matrix,count_intervals_sgemm,count_intervals_bitset_uint64)
from src.sparse_bdg import sparse_bdg_2d_diamond_top3,sparse_bdg_4d_proper_time
from src.myz_estimators import decompose_single_sprinkling_myz
from src.mecke_integrator import exact_mecke_2d_diamond,exact_mecke_4d_diamond

MASTER_SEED=20261027
BOOTSTRAP_REPLICATES=10000
SCHEDULE_2D=[1000,2500,5000,10000,25000,50000,100000]
SCHEDULE_4D=[1000,2000,4000,8000,12800]
REPS_PER_BATCH=100
BATCHES=[1,2,3]
RAW_FIELDS=['batch_id','batch_index','geometry','d','grid_id','n_bar','realization_index',
 'realization_seed','algorithm','N','F_val','S_val','S1','S2','S3','S4','S6']


def seed_for(batch,geom,grid,rep,bootstrap=False):
    geom_id=2 if geom=='diamond_2d' else 4
    rep_id=1000000 if bootstrap else int(rep)
    words=[MASTER_SEED,int(batch),geom_id,int(grid),rep_id]
    return int(np.random.SeedSequence(words).generate_state(1,dtype=np.uint32)[0])


def one_2d(n_bar,seed):
    sample=sprinkle_2d_diamond(float(n_bar),rng=np.random.default_rng(int(seed)),fixed_n=False)
    _,result=sparse_bdg_2d_diamond_top3(sample)
    return sample,result


def one_4d(n_bar,seed):
    sample=sprinkle_4d_diamond(float(n_bar),rng=np.random.default_rng(int(seed)),fixed_n=False)
    C=build_causal_matrix(sample.coords)
    rows,cols,nvals=count_intervals_sgemm(C,max_n=3)
    result=decompose_single_sprinkling_myz(sample.N,rows,cols,nvals,d=4,eps=1.0)
    return sample,result


def worker_2d(task):
    batch,grid,n_bar,rep,seed=task
    sample,z=one_2d(n_bar,seed)
    return row_of(batch,grid,n_bar,rep,seed,'null_band_top3_exact_eps1',sample,z)


def row_of(batch,grid,n_bar,rep,seed,algorithm,sample,z):
    return {'batch_id':'batch_%02d'%batch,'batch_index':int(batch),'geometry':'diamond_%dd'%(2 if algorithm.startswith('null') else 4),
        'd':2 if algorithm.startswith('null') else 4,'grid_id':int(grid),'n_bar':float(n_bar),
        'realization_index':int(rep),'realization_seed':int(seed),'algorithm':algorithm,
        'N':int(sample.N),'F_val':float(z.F_val),'S_val':float(z.S_val),'S1':float(z.S1),
        'S2':float(z.S2),'S3':float(z.S3),'S4':float(z.S4),'S6':float(z.S6)}


def bca_interval(boot,theta,jack,alpha):
    B=len(boot)
    less=float(np.sum(boot<theta)); equal=float(np.sum(boot==theta))
    prop=min(1.0-0.5/B,max(0.5/B,(less+0.5*equal)/B))
    z0=float(norm.ppf(prop))
    dif=float(np.mean(jack))-jack
    den=6.0*float(np.sum(dif*dif))**1.5
    acc=float(np.sum(dif**3))/den if den>0 else 0.0
    out=[]
    for a in alpha:
        za=float(norm.ppf(a)); term=z0+za; d=1.0-acc*term
        adj=float(norm.cdf(z0+term/d)) if abs(d)>1e-12 else (1.0 if term>0 else 0.0)
        out.append(min(1.0,max(0.0,adj)))
    return [float(x) for x in np.quantile(boot,out,method='linear')]


def aggregate(rows,batch_id,geom,n_bar,grid,exact,bootstrap_id):
    M=len(rows)
    arr={k:np.asarray([float(r[k]) for r in rows],dtype=np.float64)
         for k in ['N','F_val','S_val','S1','S2','S3','S4','S6']}
    vF=float(np.var(arr['F_val'],ddof=1)); vS=float(np.var(arr['S_val'],ddof=1))
    j1=float(np.mean(arr['S1'])); j2=float(np.mean(arr['S2'])); j3=float(np.mean(arr['S3'])); j4=float(np.mean(arr['S4']))
    j6raw=float(np.mean(arr['S6'])); meanF2=float(np.mean(arr['F_val'])**2)-vF/M; j6=j6raw-meanF2
    theta=vF/j1 if j1>0 else float('nan')
    bs=seed_for(bootstrap_id,geom,grid,0,bootstrap=True)
    rng=np.random.default_rng(bs); ix=rng.integers(0,M,size=(BOOTSTRAP_REPLICATES,M))
    Fb=arr['F_val'][ix]; S1b=arr['S1'][ix]
    vFb=np.var(Fb,axis=1,ddof=1); j1b=np.mean(S1b,axis=1)
    invalid=int(np.sum(j1b<=0))
    ratio=np.full(BOOTSTRAP_REPLICATES,np.nan,dtype=np.float64)
    valid=j1b>0; ratio[valid]=vFb[valid]/j1b[valid]
    finite=ratio[np.isfinite(ratio)]
    jack=[]
    for k in range(M):
        mask=np.ones(M,dtype=bool); mask[k]=False
        den=float(np.mean(arr['S1'][mask]))
        jack.append(float(np.var(arr['F_val'][mask],ddof=1)/den) if den>0 else float('nan'))
    jack=np.asarray(jack,dtype=np.float64)
    if invalid or len(finite)!=BOOTSTRAP_REPLICATES or not np.all(np.isfinite(jack)):
        ci95=[float('nan'),float('nan')]; lower99=float('nan')
    else:
        ci95=bca_interval(finite,theta,jack,[0.025,0.975])
        lower99=bca_interval(finite,theta,jack,[0.01])[0]
    j1_ci=[float(x) for x in np.quantile(j1b,[0.025,0.975],method='linear')]
    j1se=float(np.std(j1b,ddof=1)); ratio_est=float(theta)
    return {'batch_id':batch_id,'geometry':geom,'d':2 if geom=='diamond_2d' else 4,
      'grid_id':int(grid),'n_bar':float(n_bar),'M':M,'N_mean':float(np.mean(arr['N'])),
      'S_mean_mc':float(np.mean(arr['S_val'])),'S_mean_se':float(np.std(arr['S_val'],ddof=1)/math.sqrt(M)),
      'var_F':vF,'var_S':vS,'J1_mc':j1,'J1_se_boot':j1se,'J1_ci95_low':j1_ci[0],'J1_ci95_high':j1_ci[1],
      'J1_exact':float(exact['J1']),'J1_asymp':float(exact['J1_asymp']),
      'J1_mc_over_exact':float(j1/exact['J1']),'J1_relative_error':float(abs(j1/exact['J1']-1.0)),
      'J1_zscore':float((j1-exact['J1'])/j1se) if j1se>0 else float('nan'),
      'J1_ci95_covers_exact':bool(j1_ci[0]<=exact['J1']<=j1_ci[1]),
      'J2_mc':j2,'J3_mc':j3,'J4_mc':j4,'J6_c_mc':j6,
      'partition_residual':float(abs(vF-(j1+j2+j3+2*j4+j6))),
      'one_plus_r':ratio_est,'one_plus_r_bca95_low':ci95[0],'one_plus_r_bca95_high':ci95[1],
      'one_plus_r_bca99_lower':lower99,'bootstrap_invalid_denominator_count':invalid,
      'bootstrap_replicates':BOOTSTRAP_REPLICATES,'bootstrap_seed':int(bs),
      'accept_relative_error_lt_0p5pct':bool(abs(j1/exact['J1']-1.0)<0.005),
      'accept_bca99_lower_gt_0':bool(math.isfinite(lower99) and lower99>0 and invalid==0),
      'batch_scope':'pooled_secondary' if batch_id=='ALL_3' else 'independent_batch'}


def compare_fields(a,b):
    out={}; maxrel=0.0
    for name in ['F_val','S_val','S1','S2','S3','S4','S6']:
        x=float(getattr(a,name)); y=float(getattr(b,name))
        rel=abs(x-y)/max(1.0,abs(x),abs(y));out[name]=rel;maxrel=max(maxrel,rel)
    return maxrel,out


def algorithm_checks():
    records=[]
    for batch in BATCHES:
        # Frozen matched-sample checks: first three reps at these cells.
        grid2=SCHEDULE_2D.index(1000)
        for rep in range(3):
            seed=seed_for(batch,'diamond_2d',grid2,rep)
            sample,sparse=one_2d(1000,seed)
            C=build_causal_matrix(sample.coords)
            rd,cd,nd=count_intervals_sgemm(C)
            rb,cb,nb=count_intervals_bitset_uint64(C)
            dense=decompose_single_sprinkling_myz(sample.N,rd,cd,nd,d=2,eps=1.0)
            bitset=decompose_single_sprinkling_myz(sample.N,rb,cb,nb,d=2,eps=1.0)
            for method,other in [('sparse_top3_vs_dense_sgemm',dense),('sparse_top3_vs_bitset',bitset)]:
                maxrel,details=compare_fields(sparse,other)
                records.append({'batch_id':'batch_%02d'%batch,'geometry':'diamond_2d','n_bar':1000,
                  'realization_index':rep,'seed':seed,'comparison':method,
                  'max_relative_difference':maxrel,'tolerance':1e-7,'passed':maxrel<=1e-7,'field_relative_differences':json.dumps(details,sort_keys=True)})
        grid4=SCHEDULE_4D.index(1000)
        for rep in range(3):
            seed=seed_for(batch,'diamond_4d',grid4,rep)
            sample,dense=one_4d(1000,seed)
            C=build_causal_matrix(sample.coords)
            rb,cb,nb=count_intervals_bitset_uint64(C)
            bitset=decompose_single_sprinkling_myz(sample.N,rb,cb,nb,d=4,eps=1.0)
            _,proper=sparse_bdg_4d_proper_time(sample,mu_cut=40.0)
            for method,other in [('dense_vs_bitset',bitset),('dense_vs_proper_time',proper)]:
                maxrel,details=compare_fields(dense,other)
                records.append({'batch_id':'batch_%02d'%batch,'geometry':'diamond_4d','n_bar':1000,
                  'realization_index':rep,'seed':seed,'comparison':method,
                  'max_relative_difference':maxrel,'tolerance':1e-7,'passed':maxrel<=1e-7,'field_relative_differences':json.dumps(details,sort_keys=True)})
    if not all(r['passed'] for r in records):
        raise RuntimeError('Matched-sample cross-engine comparison failed; see records.')
    return records


def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1<<20),b''): h.update(block)
    return h.hexdigest()


def write_csv(path,rows,fields=None):
    if not rows: raise ValueError('Refusing to write empty CSV: '+str(path))
    fields=fields or list(rows[0].keys())
    tmp=path.with_suffix(path.suffix+'.tmp')
    with tmp.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    tmp.replace(path)


def main():
    start=time.time(); data=ROOT/'data'; data.mkdir(exist_ok=True)
    raw_path=data/'step2_confirmatory_realizations.csv'
    summary_path=data/'step2_confirmatory_scaling.csv'
    checks_path=data/'step2_confirmatory_algorithm_checks.csv'
    manifest_path=data/'step2_confirmatory_manifest.json'
    def append_rows(path,rows):
        if not rows: return
        exists=path.exists()
        with path.open('a',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=RAW_FIELDS)
            if not exists: w.writeheader()
            w.writerows(rows);f.flush();os.fsync(f.fileno())

    if manifest_path.exists():
        raise FileExistsError('A completed confirmatory manifest already exists; choose a new protocol/run id.')
    if raw_path.exists():
        raw=list(csv.DictReader(raw_path.open(newline='',encoding='utf-8-sig')))
        print('reusing complete raw archive; recomputing summaries and checks',len(raw),flush=True)
    else:
        partial=data/'step2_confirmatory_realizations.partial.csv'
        if partial.exists():
            raw=list(csv.DictReader(partial.open(newline='',encoding='utf-8-sig')))
        else:
            raw=[]
            with partial.open('w',newline='',encoding='utf-8') as f:
                csv.DictWriter(f,fieldnames=RAW_FIELDS).writeheader()
        done={(int(r['batch_index']),r['geometry'],int(float(r['n_bar'])),int(r['realization_index'])) for r in raw}
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(12,max(1,(os.cpu_count() or 4)-2))) as pool:
            for batch in BATCHES:
                for grid,n_bar in enumerate(SCHEDULE_2D):
                    tasks=[(batch,grid,n_bar,rep,seed_for(batch,'diamond_2d',grid,rep))
                           for rep in range(REPS_PER_BATCH) if (batch,'diamond_2d',n_bar,rep) not in done]
                    out=list(pool.map(worker_2d,tasks,chunksize=1))
                    if out:
                        append_rows(partial,out);raw.extend(out)
                        done.update((batch,'diamond_2d',n_bar,int(r['realization_index'])) for r in out)
                    print('completed 2D batch',batch,'Nbar',n_bar,'new',len(out),flush=True)
                for grid,n_bar in enumerate(SCHEDULE_4D):
                    out=[]
                    for rep in range(REPS_PER_BATCH):
                        if (batch,'diamond_4d',n_bar,rep) in done: continue
                        seed=seed_for(batch,'diamond_4d',grid,rep);sample,z=one_4d(n_bar,seed)
                        out.append(row_of(batch,grid,n_bar,rep,seed,'dense_sgemm_max_n3_exact_eps1',sample,z))
                    if out:
                        append_rows(partial,out);raw.extend(out)
                        done.update((batch,'diamond_4d',n_bar,int(r['realization_index'])) for r in out)
                    print('completed 4D batch',batch,'Nbar',n_bar,'new',len(out),flush=True)
        raw=list(csv.DictReader(partial.open(newline='',encoding='utf-8-sig')))
        expected=3*REPS_PER_BATCH*(len(SCHEDULE_2D)+len(SCHEDULE_4D))
        keys=[(int(r['batch_index']),r['geometry'],int(float(r['n_bar'])),int(r['realization_index'])) for r in raw]
        if len(raw)!=expected or len(set(keys))!=expected:
            raise AssertionError('Incomplete or duplicate realization archive: %d rows, %d unique keys, expected %d'%(len(raw),len(set(keys)),expected))
        write_csv(raw_path,raw,RAW_FIELDS)
        partial.unlink(missing_ok=True)
    groups=defaultdict(list)
    for r in raw: groups[(int(r['batch_index']),r['geometry'],int(float(r['n_bar'])))].append(r)
    summaries=[]
    for (batch,geom,n_bar),rows in sorted(groups.items()):
        grid=int(rows[0]['grid_id'])
        exact=exact_mecke_2d_diamond(n_bar,eps=1.0) if geom=='diamond_2d' else exact_mecke_4d_diamond(n_bar,eps=1.0)
        summaries.append(aggregate(rows,'batch_%02d'%batch,geom,n_bar,grid,exact,batch*100))
    # Three-batch pooled rows are secondary summaries, never replacements for batches.
    for geom,grid,nbar in [('diamond_2d',i,n) for i,n in enumerate(SCHEDULE_2D)]+[('diamond_4d',i,n) for i,n in enumerate(SCHEDULE_4D)]:
        rows=[r for r in raw if r['geometry']==geom and int(float(r['n_bar']))==nbar]
        exact=exact_mecke_2d_diamond(nbar,eps=1.0) if geom=='diamond_2d' else exact_mecke_4d_diamond(nbar,eps=1.0)
        summaries.append(aggregate(rows,'ALL_3',geom,nbar,grid,exact,9000+(2 if geom=='diamond_2d' else 4)*100+grid))
    write_csv(summary_path,summaries)
    checks=algorithm_checks();write_csv(checks_path,checks)
    if not all(x['bootstrap_invalid_denominator_count']==0 for x in summaries):
        print('WARNING: at least one bootstrap draw has nonpositive denominator; affected acceptance fails.',flush=True)
    # Distinct-seed check across all main realization streams.
    seeds=[int(r['realization_seed']) for r in raw]
    if len(set(seeds))!=len(seeds): raise AssertionError('Seed collision detected.')
    cfg=io.StringIO()
    with contextlib.redirect_stdout(cfg): np.__config__.show()
    prereg=data.parent/'docs'/'step2_mc_preregistration.md'
    manifest={'run_id':'confirmatory_seedsequence_v1','status':'COMPLETED_PENDING_INDEPENDENT_AUDIT',
      'protocol_version':'1.1','master_seed':MASTER_SEED,'batches':BATCHES,'repetitions_per_cell_per_batch':REPS_PER_BATCH,
      'schedule_2d':SCHEDULE_2D,'schedule_4d':SCHEDULE_4D,
      'seed_scheme':'SeedSequence([master_seed,batch_id,geometry_id,grid_id,realization_id]); uint32 first generated state',
      'bootstrap_scheme':'separate SeedSequence substream; 10000 resamples; percentile J1 CI; BCa 95% and one-sided 99% lower bound for 1+r',
      'algorithm_checks':'2D Nbar=1000 first three realizations per batch sparse-top3 vs dense/bitset; 4D Nbar=1000 first three per batch dense vs bitset/proper-time; all MYZ fields; tol 1e-7',
      'main_algorithms':{'diamond_2d':'sparse_bdg_2d_diamond_top3, eps=1','diamond_4d':'count_intervals_sgemm(max_n=3), eps=1'},
      'sample_count':len(raw),'aggregate_rows':len(summaries),'algorithm_check_rows':len(checks),
      'script_sha256':sha(pathlib.Path(__file__)),'protocol_sha256':sha(prereg),
      'raw_sha256':sha(raw_path),'aggregate_sha256':sha(summary_path),'algorithm_checks_sha256':sha(checks_path),
      'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform(),
      'cpu_count':os.cpu_count(),'numpy_blas_config':cfg.getvalue(),'elapsed_s':time.time()-start,
      'statistical_gate_note':'Empirical thresholds are reported; independent audit required. Passing empirical gates does not resolve analytical No-Go items.'}
    tmp=manifest_path.with_suffix('.json.tmp');tmp.write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n',encoding='utf-8');tmp.replace(manifest_path)
    print('CONFIRMATORY_ARCHIVE_COMPLETE',len(raw),'samples',len(summaries),'aggregate rows',len(checks),'cross-engine checks',flush=True)
    print('MANIFEST',manifest_path,'sha256',sha(manifest_path),flush=True)

if __name__=='__main__':
    main()
