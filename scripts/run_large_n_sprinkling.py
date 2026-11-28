"""Reproducible exploratory large-N sprinkling run with per-realization archive.

All output is one deterministic seed batch; sample counts remain below the
review's recommended inferential threshold and are not preregistered evidence.
"""
from __future__ import annotations
import concurrent.futures
import csv
import hashlib
import json
import os
import pathlib
import platform
import sys
import time
from typing import List, Tuple
import numpy as np
import scipy

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from src.sprinkling_engine import (
    sprinkle_2d_diamond, sprinkle_4d_diamond, build_causal_matrix, count_intervals_sgemm,
)
from src.sparse_bdg import sparse_bdg_2d_diamond_top3
from src.myz_estimators import (
    SingleSprinklingMYZ, decompose_single_sprinkling_myz, compute_ensemble_myz_statistics,
)
from src.mecke_integrator import exact_mecke_2d_diamond, exact_mecke_4d_diamond

SCHEDULE_2D = [(1000,120),(2500,84),(5000,60),(10000,36),(25000,24),(50000,12),(100000,12)]
# Deliberately match the currently recorded M grid, while preserving the explicit
# underpowered/exploratory status. A single exact algorithm is used at all N.
SCHEDULE_4D = [(1000,96),(2000,64),(4000,36),(8000,16),(12800,10)]
BASE_SEED = 9876543
BATCH_ID = "seed_batch_0_rebuilt"


def _run_one_2d(task: Tuple[float,int,int]):
    n_bar, idx, base = task
    seed = int(base + int(n_bar)*13 + idx*997 + 2)
    sample = sprinkle_2d_diamond(n_bar, rng=np.random.default_rng(seed), fixed_n=False)
    _, myz = sparse_bdg_2d_diamond_top3(sample)
    return idx, seed, myz


def _run_one_4d(task: Tuple[float,int,int]):
    n_bar, idx, base = task
    seed = int(base + int(n_bar)*29 + idx*997 + 4)
    sample = sprinkle_4d_diamond(n_bar, rng=np.random.default_rng(seed), fixed_n=False)
    C = build_causal_matrix(sample.coords)
    rows, cols, n_vals = count_intervals_sgemm(C, max_n=3)
    myz = decompose_single_sprinkling_myz(sample.N, rows, cols, n_vals, d=4, eps=1.0)
    return idx, seed, myz


def _raw_record(geometry, d, n_bar, idx, seed, result, algorithm):
    return {
        "batch_id": BATCH_ID, "geometry": geometry, "d": d, "n_bar": float(n_bar),
        "realization_index": int(idx), "realization_seed": int(seed), "algorithm": algorithm,
        "mu_cut": "", "max_n": 2 if d == 2 else 3,
        "N": result.N, "F_val": result.F_val, "S_val": result.S_val,
        "S1": result.S1, "S2": result.S2, "S3": result.S3,
        "S4": result.S4, "S6": result.S6,
    }


def _summary_row(geometry, d, n_bar, samples, records, mecke, stats, bootstrap_seed, elapsed):
    z_j1 = (stats["J1"] - mecke["J1"]) / max(stats["J1_se"], 1e-12)
    alg = "null_band_top3_exact" if d == 2 else "dense_sgemm_max_n3_exact_for_eps1"
    return {
        "geometry": geometry, "d": d, "n_bar": float(n_bar), "M": stats["M"],
        "N_mean": stats["N_mean"], "S_mean_mc": stats["S_mean"], "S_mean_se": stats["S_se"],
        "S_mean_exact": mecke["S_mean"], "var_F": stats["var_F"], "var_F_se": stats["var_F_se"],
        "var_S": stats["var_S"], "var_S_se": stats["var_S_se"],
        "std_S": float(np.sqrt(max(0.0, stats["var_S"]))),
        "J1_mc": stats["J1"], "J1_se": stats["J1_se"], "J1_exact": mecke["J1"],
        "J1_asymp": mecke["J1_asymp"], "J1_zscore": float(z_j1),
        "J2_mc": stats["J2"], "J3_mc": stats["J3"], "J4_mc": stats["J4"], "J6_c_mc": stats["J6_c"],
        "r_ratio": stats["r_ratio"], "r_ratio_se": stats["r_ratio_se"],
        "one_plus_r": stats["one_plus_r"], "one_plus_r_se": stats["one_plus_r_se"],
        "one_plus_r_S": stats["one_plus_r_S"], "elapsed_s": float(elapsed),
        "batch_id": BATCH_ID, "algorithm": alg, "bootstrap_seed": int(bootstrap_seed),
        "seed_scheme": "base + int(n_bar)*13 + realization_index*997 + 2 (2D); base + int(n_bar)*29 + realization_index*997 + 4 (4D)",
        "preregistration_status": "NOT_PREREGISTERED_EXPLORATORY_SINGLE_BATCH",
    }


def _write_csv_atomic(path, rows):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader(); writer.writerows(rows)
    tmp.replace(path)


def _sha256(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""): h.update(chunk)
    return h.hexdigest()


def main():
    t0=time.time(); max_workers=min(12,max(1,(os.cpu_count() or 4)-2))
    summary=[]; raw=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as pool:
        for n_bar,M in SCHEDULE_2D:
            step=time.time(); tasks=[(float(n_bar),idx,BASE_SEED) for idx in range(M)]
            records=sorted(pool.map(_run_one_2d,tasks),key=lambda x:x[0])
            samples=[x[2] for x in records]
            raw.extend(_raw_record("diamond_2d",2,n_bar,i,seed,res,"null_band_top3_exact") for i,seed,res in records)
            bootstrap_seed=BASE_SEED+int(n_bar)
            stats=compute_ensemble_myz_statistics(samples,n_boot=1000,seed=bootstrap_seed)
            mecke=exact_mecke_2d_diamond(n_bar,eps=1.0)
            summary.append(_summary_row("diamond_2d",2,n_bar,samples,records,mecke,stats,bootstrap_seed,time.time()-step))
            print(f"[2D Nbar={n_bar} M={M}] J1 ratio={stats['J1']/mecke['J1']:.6g}; 1+r={stats['one_plus_r']:.6g}",flush=True)
    for n_bar,M in SCHEDULE_4D:
        step=time.time(); tasks=[(float(n_bar),idx,BASE_SEED) for idx in range(M)]
        records=[_run_one_4d(x) for x in tasks]
        samples=[x[2] for x in records]
        raw.extend(_raw_record("diamond_4d",4,n_bar,i,seed,res,"dense_sgemm_max_n3_exact_for_eps1") for i,seed,res in records)
        bootstrap_seed=BASE_SEED+int(n_bar)+4
        stats=compute_ensemble_myz_statistics(samples,n_boot=1000,seed=bootstrap_seed)
        mecke=exact_mecke_4d_diamond(n_bar,eps=1.0)
        summary.append(_summary_row("diamond_4d",4,n_bar,samples,records,mecke,stats,bootstrap_seed,time.time()-step))
        print(f"[4D Nbar={n_bar} M={M}] J1 ratio={stats['J1']/mecke['J1']:.6g}; 1+r={stats['one_plus_r']:.6g}",flush=True)

    data=ROOT/"data";data.mkdir(exist_ok=True)
    _write_csv_atomic(data/"step2_large_n_scaling.csv",summary)
    raw_fields=["batch_id","geometry","d","n_bar","realization_index","realization_seed","algorithm","mu_cut","max_n","N","F_val","S_val","S1","S2","S3","S4","S6"]
    tmp=data/"step2_large_n_realizations.csv.tmp"
    with tmp.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=raw_fields);w.writeheader();w.writerows(raw)
    raw_path=data/"step2_large_n_realizations.csv";tmp.replace(raw_path)
    script_path=pathlib.Path(__file__)
    manifest={
        "run_id":BATCH_ID,"timestamp_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
        "status":"EXPLORATORY_ONLY_NOT_PREREGISTERED; M below recommended >=100 per cell; one batch only",
        "base_seed":BASE_SEED,"schedule_2d":SCHEDULE_2D,"schedule_4d":SCHEDULE_4D,
        "seed_schemes":{"2d":"base + int(n_bar)*13 + realization_index*997 + 2","4d":"base + int(n_bar)*29 + realization_index*997 + 4",
                         "bootstrap_2d":"base + int(n_bar)","bootstrap_4d":"base + int(n_bar) + 4"},
        "algorithms":{"diamond_2d":"null_band_top3_exact; eps=1","diamond_4d":"dense SGEMM count_intervals_sgemm(max_n=3), exact for eps=1; used for every realization, no branch switching"},
        "sample_archive":"data/step2_large_n_realizations.csv","sample_archive_rows":len(raw),
        "python":sys.version,"numpy":np.__version__,"scipy":scipy.__version__,"platform":platform.platform(),"cpu_count":os.cpu_count(),
        "script_sha256":_sha256(script_path),"aggregate_sha256":_sha256(data/"step2_large_n_scaling.csv"),"raw_sha256":_sha256(raw_path),
        "elapsed_s":time.time()-t0,
    }
    mpath=data/"step2_large_n_manifest.json"; mtmp=mpath.with_suffix(".json.tmp")
    mtmp.write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+"\n",encoding="utf-8");mtmp.replace(mpath)
    print(f"Wrote {len(summary)} aggregate rows and {len(raw)} realization rows in {time.time()-t0:.1f}s",flush=True)

if __name__ == "__main__": main()
