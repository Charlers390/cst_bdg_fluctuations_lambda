# Independent reviewer check of the ultra-large-N archive (not covered by the two audit scripts).
# Verifies SHA-256, seed derivation, per-realization F^2 identity, and aggregate recomputation.
import csv, hashlib, json, math
from pathlib import Path
from collections import defaultdict
import numpy as np

ROOT = Path(r'D:\cst_bdg_fluctuations_lambda')
DATA = ROOT / 'data'

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for x in iter(lambda: f.read(1 << 20), b''):
            h.update(x)
    return h.hexdigest()

man = json.loads((DATA / 'step2_ultra_large_n_manifest.json').read_text(encoding='utf-8'))
agg = list(csv.DictReader((DATA / 'step2_ultra_large_n_scaling.csv').open(newline='', encoding='utf-8-sig')))
raw = list(csv.DictReader((DATA / 'step2_ultra_large_n_realizations.csv').open(newline='', encoding='utf-8-sig')))

print('hash_aggregate_match =', sha(DATA / 'step2_ultra_large_n_scaling.csv') == man['aggregate_sha256'])
print('hash_raw_match       =', sha(DATA / 'step2_ultra_large_n_realizations.csv') == man['raw_sha256'])
print('rows: agg =', len(agg), ' raw =', len(raw))

MASTER = man['master_seed']
def derive(gid, grid, rep):
    return int(np.random.SeedSequence([MASTER, gid, grid, rep]).generate_state(1, dtype=np.uint64)[0])

sched = {('diamond_2d', int(n)): (i, m) for i, (n, m) in enumerate(man['schedule_2d'])}
sched.update({('diamond_4d', int(n)): (i, m) for i, (n, m) in enumerate(man['schedule_4d'])})
groups = defaultdict(list)
seed_bad = 0
ident_max = 0.0
for r in raw:
    k = (r['geometry'], int(float(r['n_bar'])))
    groups[k].append(r)
    g_idx, _ = sched[k]
    gid = 2 if r['geometry'] == 'diamond_2d' else 4
    want = derive(gid, g_idx, int(r['realization_index']))
    if int(r['realization_seed']) != want:
        seed_bad += 1
    F = float(r['F_val']); S1 = float(r['S1']); S2 = float(r['S2']); S3 = float(r['S3']); S4 = float(r['S4']); S6 = float(r['S6'])
    resid = abs(F * F - (S1 + S2 + S3 + 2 * S4 + S6)) / max(1.0, F * F)
    ident_max = max(ident_max, resid)
print('seed_mismatches =', seed_bad)
print('group_counts_ok =', all(len(groups[k]) == m for k, (_, m) in sched.items()), ' n_cells =', len(groups))
print('max_relative_F2_identity_residual =', ident_max)

mismatch = []
maxrel = 0.0
for a in agg:
    k = (a['geometry'], int(float(a['n_bar'])))
    rows = groups[k]; M = len(rows)
    X = {f: np.array([float(r[f]) for r in rows]) for f in ['N', 'F_val', 'S_val', 'S1', 'S2', 'S3', 'S4', 'S6']}
    vF = float(np.var(X['F_val'], ddof=1)); vS = float(np.var(X['S_val'], ddof=1))
    j1 = float(np.mean(X['S1'])); j2 = float(np.mean(X['S2'])); j3 = float(np.mean(X['S3'])); j4 = float(np.mean(X['S4']))
    j6 = float(np.mean(X['S6'])) - (float(np.mean(X['F_val'])) ** 2 - vF / M)
    one = vF / j1
    calc = {'M': M, 'N_mean': float(np.mean(X['N'])), 'S_mean_mc': float(np.mean(X['S_val'])),
            'var_F': vF, 'var_S': vS, 'std_S': math.sqrt(max(0.0, vS)),
            'J1_mc': j1, 'J2_mc': j2, 'J3_mc': j3, 'J4_mc': j4, 'J6_c_mc': j6, 'one_plus_r': one,
            'J1_ratio_to_mecke': j1 / float(a['J1_exact'])}
    for f, v in calc.items():
        x = float(a[f])
        rel = abs(x - v) / max(1.0, abs(v))
        maxrel = max(maxrel, rel)
        if not math.isclose(x, v, rel_tol=1e-9, abs_tol=1e-6):
            mismatch.append((k, f, x, v))
    # partition identity on aggregate
    part = abs(vF - (j1 + j2 + j3 + 2 * j4 + j6)) / max(1.0, vF)
    if part > 1e-9:
        mismatch.append((k, 'partition', part))
print('aggregate_mismatches =', len(mismatch), mismatch[:5])
print('max_relative_recalc_diff =', maxrel)
print('selfcheck_dense_vs_sparse_max_diff =', man['check_4d_n2000_dense_vs_sparse_max_diff'])
print('selfcheck_mu28_vs_mu36_count_diff =', man['check_4d_n20000_mu28_vs_mu36_count_diff'])
print('ULTRA_ARCHIVE_INDEPENDENT_CHECK', 'PASS' if (seed_bad == 0 and not mismatch and ident_max < 1e-9) else 'FAIL')
