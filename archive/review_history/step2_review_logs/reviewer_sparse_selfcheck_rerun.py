# Reviewer re-run of the two pre-run algorithmic self-checks with the archived seeds.
import sys
from pathlib import Path
ROOT = Path(r'D:\cst_bdg_fluctuations_lambda')
sys.path.insert(0, str(ROOT))
import numpy as np
from src.sprinkling_engine import sprinkle_4d_diamond, build_causal_matrix, count_intervals_sgemm
from src.sparse_bdg import sparse_bdg_4d_proper_time, sparse_bdg_2d_diamond_top3
from src.sprinkling_engine import sprinkle_2d_diamond
from src.myz_estimators import decompose_single_sprinkling_myz

# 1a. 4D dense vs sparse mu_cut=28 at N=2000 (same seed as runner)
s = sprinkle_4d_diamond(2000, rng=np.random.default_rng(123456), fixed_n=True)
C = build_causal_matrix(s.coords)
r_d, c_d, n_d = count_intervals_sgemm(C, max_n=3)
dense = decompose_single_sprinkling_myz(s.N, r_d, c_d, n_d, d=4, eps=1.0)
_, sparse = sparse_bdg_4d_proper_time(s, mu_cut=28.0)
diffs = {f: abs(getattr(dense, f) - getattr(sparse, f)) for f in ['F_val', 'S_val', 'S1', 'S2', 'S3', 'S4', 'S6']}
mx_runner_scope = max(diffs[f] for f in ['F_val', 'S1', 'S2', 'S3', 'S4'])
print('4D N=2000 dense vs sparse(mu=28): runner-scope max abs diff =', mx_runner_scope)
print('  all-field abs diffs:', diffs)
for f in diffs:
    scale = max(1.0, abs(getattr(dense, f)))
    print('  rel', f, diffs[f] / scale)
assert mx_runner_scope < 1e-8
# S6 involves F^2 cancellation; judge relatively
assert diffs['S6'] / max(1.0, abs(dense.S6)) < 1e-10
assert diffs['S_val'] / max(1.0, abs(dense.S_val)) < 1e-10

# 1b. mu_cut 28 vs 36 at N=20000 (same seed as runner)
s2 = sprinkle_4d_diamond(20000, rng=np.random.default_rng(654321), fixed_n=True)
c28, m28 = sparse_bdg_4d_proper_time(s2, mu_cut=28.0)
c36, m36 = sparse_bdg_4d_proper_time(s2, mu_cut=36.0)
cd = int(np.sum(np.abs(c36 - c28)))
print('4D N=20000 mu28 vs mu36: count diff =', cd, ' |F36-F28| =', abs(m36.F_val - m28.F_val))
assert cd == 0

# 1c. Extra reviewer check: 2D sparse Top-3 vs dense at N=3000 (not in runner)
s3 = sprinkle_2d_diamond(3000.0, rng=np.random.default_rng(777001), fixed_n=True)
C3 = build_causal_matrix(s3.coords)
r3, c3, n3 = count_intervals_sgemm(C3, max_n=2)
d3 = decompose_single_sprinkling_myz(s3.N, r3, c3, n3, d=2, eps=1.0)
_, sp3 = sparse_bdg_2d_diamond_top3(s3)
diffs3 = {f: abs(getattr(d3, f) - getattr(sp3, f)) for f in ['F_val', 'S_val', 'S1', 'S2', 'S3', 'S4', 'S6']}
mx3 = max(diffs3[f] for f in ['F_val', 'S1', 'S2', 'S3', 'S4'])
print('2D N=3000 dense vs sparse Top-3 (reviewer extra): runner-scope max abs diff =', mx3)
print('  all-field abs diffs:', diffs3)
assert mx3 < 1e-8
assert diffs3['S6'] / max(1.0, abs(d3.S6)) < 1e-10
print('SPARSE_SELFCHECK_RERUN PASS')
