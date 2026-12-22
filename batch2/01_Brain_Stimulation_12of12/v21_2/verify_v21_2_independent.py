#!/usr/bin/env python3
"""Independent raw-disk verifier for God's Code v21.2 Brain Stimulation (UNTESTED IDEA, simulated on NY Head).
Reads V_fem / V_fem_normal directly from ../data/sa_nyhead.mat. Imports no solver code.
Strict tolerances: |sum I| <= 1e-12, sum|I|/2 <= 2+1e-12, max|I| <= 1+1e-12, nnz <= K_limit,
target normal E >= E_target - 1e-12, objective recomputed from raw V_fem.
"""
import hashlib, json, os
import numpy as np, h5py

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
MAT = os.path.join(BASE, 'data', 'sa_nyhead.mat')
TOL = 1e-12

def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fp:
        for blk in iter(lambda: fp.read(1 << 24), b''):
            h.update(blk)
    return h.hexdigest()

sha = sha256(MAT)
f = h5py.File(MAT, 'r')
V = np.array(f['sa/cortex75K/V_fem'], dtype=np.float64)
Vn = np.array(f['sa/cortex75K/V_fem_normal'], dtype=np.float64)
vc = np.array(f['sa/cortex75K/vc'], dtype=np.float64)
f.close()
meta = json.load(open(os.path.join(BASE, 'data', 'targets_meta.json')))
R = json.load(open(os.path.join(HERE, 'results_v21_2_montages.json')))
d21 = json.load(open(os.path.join(BASE, 'results_v21_final.json')))
k4 = json.load(open(os.path.join(HERE, 'k4_certification.json')))

rows = []; errors = []
def check(name, method, K, S, x, Klim, Et, idx, Loff, n_off, et, expect_fail_ok=False):
    I = np.zeros(231)
    for s, v in zip(S, x):
        I[int(s)] += float(v)
    kirch = abs(float(I.sum())); tot = float(np.abs(I).sum()) / 2; mx = float(np.abs(I).max())
    nnz = int(np.sum(np.abs(I) > 1e-9))
    gI = float(et @ I)
    Eoff = Loff @ I; obj = float(Eoff @ Eoff) / n_off
    viol = []
    if kirch > TOL: viol.append(f'kirchhoff {kirch:.3e}')
    if tot > 2.0 + TOL: viol.append(f'total_current {tot:.15f}')
    if mx > 1.0 + TOL: viol.append(f'per_electrode {mx:.15f}')
    if nnz > Klim: viol.append(f'sparsity {nnz}>{Klim}')
    if gI < Et - TOL: viol.append(f'target_E {gI:.12f} < {Et}')
    if len(set(int(s) for s in S)) != len(S): viol.append('duplicate index')
    row = {'target': name, 'method': method, 'K': K, 'nnz': nnz, 'K_limit': Klim, 'kirchhoff_abs_sum': kirch,
           'total_current_mA': tot, 'max_electrode_mA': mx, 'target_normal_E_Vm': gI, 'E_target_Vm': Et,
           'offtarget_obj_raw': obj, 'violations': viol}
    rows.append(row)
    return row

for t in meta['targets']:
    name = t['name']; idx = int(t['idx_t']); Et = float(R['params']['E_targets'][name])
    off = np.linalg.norm(vc - vc[:, idx:idx + 1], axis=0) > float(t['r_excl_mm'])
    n_off = int(off.sum())
    Loff = np.ascontiguousarray(V[:, off, :].reshape(-1, 231))
    et = Vn[idx].copy()
    T = R['targets'][name]
    for key, Klim in (('ceiling_231_exact', 231), ('ring_qp_4x1_exact', 5)):
        m = T[key]; check(name, key, None, m['S'], m['x'], Klim, Et, idx, Loff, n_off, et)
    for Ks, Tk in T['K'].items():
        K = int(Ks)
        for m in ('lasso_refit_exact', 'greedy_omp_exact', 'v21_final_exact'):
            mm = Tk[m]; check(name, m, K, mm['S'], mm['x'], K, Et, idx, Loff, n_off, et)
    for key, mm in T['literature'].items():
        Klim = mm['K_limit']
        K = Klim if Klim < 231 else None
        check(name, key, K, mm['S'], mm['x'], Klim, Et, idx, Loff, n_off, et)

# Also check ORIGINAL v21 reported montages (unchanged) from results_v21_final.json for reference
orig_rows = []
for t in meta['targets']:
    name = t['name']; idx = int(t['idx_t']); Et = float(R['params']['E_targets'][name])
    off = np.linalg.norm(vc - vc[:, idx:idx + 1], axis=0) > float(t['r_excl_mm'])
    n_off = int(off.sum())
    Loff = np.ascontiguousarray(V[:, off, :].reshape(-1, 231)); et = Vn[idx].copy()
    td = d21['targets'][name]
    for Ks, kd in td['K'].items():
        for m in ('lasso_refit', 'greedy_omp', 'v21_final'):
            mm = kd[m]
            I = np.zeros(231)
            for s, v in zip(mm['S'], mm['x']): I[int(s)] += float(v)
            Eoff = Loff @ I
            orig_rows.append({'target': name, 'K': int(Ks), 'method': m, 'kirchhoff': abs(float(I.sum())),
                              'obj': float(Eoff @ Eoff) / n_off, 'reported': mm['obj']})

passed = [r for r in rows if not r['violations']]
failed = [r for r in rows if r['violations']]
report = {'verifier': 'verify_v21_2_independent.py', 'raw_sha256': sha,
          'sha_matches_official': sha == '904fc0baef1783b7bfba9fc73a7f0837265fa303d59c338d14518ed87176b30e',
          'tolerance': TOL, 'n_montages': len(rows), 'n_pass': len(passed), 'n_fail': len(failed),
          'failed': failed, 'rows': rows,
          'max_kirchhoff_passing': max(r['kirchhoff_abs_sum'] for r in passed) if passed else None,
          'max_kirchhoff_all': max(r['kirchhoff_abs_sum'] for r in rows),
          'orig_v21_rows': orig_rows}
json.dump(report, open(os.path.join(HERE, 'verify_v21_2_independent_report.json'), 'w'), indent=1)
print(json.dumps({k: report[k] for k in ('raw_sha256', 'sha_matches_official', 'n_montages', 'n_pass', 'n_fail', 'max_kirchhoff_passing', 'max_kirchhoff_all')}, indent=1))
for r in rows:
    print(f"{r['target']:22s} {r['method']:48s} K={str(r['K']):4s} nnz={r['nnz']:3d} kirch={r['kirchhoff_abs_sum']:.2e} tot={r['total_current_mA']:.6f} max={r['max_electrode_mA']:.6f} gI={r['target_normal_E_Vm']:.12f} obj={r['offtarget_obj_raw']:.9e} {'PASS' if not r['violations'] else 'FAIL ' + '; '.join(r['violations'])}")
