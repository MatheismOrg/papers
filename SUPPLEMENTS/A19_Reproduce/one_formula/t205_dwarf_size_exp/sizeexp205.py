"""SA73 T205 (PROTOCOL_T205.txt): a dwarf size exponent C_d fitted on the paper's 75 dwarfs, tested on 118 new ones.
Usage (from dmfit/): PYTHONPATH=. python3 t205_dwarf_size_exp/sizeexp205.py"""
import sys, json, io, contextlib, importlib.util
import numpy as np
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); sys.modules[name] = m; spec.loader.exec_module(m); return m
with contextlib.redirect_stdout(io.StringIO()):
    P = load('s182', 't182_f9_more/score182.py'); Q = load('s183', 't183_f9_coma/score183.py')
H = P.H; B = P.B; TH = P.TH; A_, B_, C0 = 11.7481, .8178, -.7119
C, _ = Q.sample_C(json.load(open('t183_f9_coma/sdss183.json')))
new = P.sample_V() + P.sample_A() + P.sample_B() + C; assert len(new) == 118
a_new = H.arr([d for d, _ in new]); meta = [m for _, m in new]; a_old = H.arr(H.dwarf_rows())
def err(a, c):
    B.FROZEN['abc'] = np.array([A_, B_, c]); e = np.log10(a['go'] / H.gpred('MOGF0IESBC', TH, a)); B.FROZEN['abc'] = np.array([A_, B_, C0]); return e
rms = lambda e: float(np.sqrt(np.mean(e ** 2)))
grid = np.round(np.arange(-2.50, 0.001, 0.01), 2); r75 = np.array([rms(err(a_old, c)) for c in grid]); Cd = float(grid[np.argmin(r75)])
e0, e1 = err(a_new, C0), err(a_new, Cd)
def boot(x, y, sel, seed=20261204):
    x, y = x[sel], y[sel]; n = len(x); idx = np.random.default_rng(seed).integers(0, n, (20000, n))
    d = np.sqrt((y[idx] ** 2).mean(1)) - np.sqrt((x[idx] ** 2).mean(1)); return dict(n=n, rms_formula=round(rms(x), 4), rms_Cd=round(rms(y), 4), diff=round(rms(y) - rms(x), 4), ci95=np.round(np.percentile(d, [2.5, 97.5]), 4).tolist())
def slope(e, sel, seed=20261204):
    X = np.column_stack([np.ones(sel.sum()), np.log10(a_new['re'][sel]), np.log10(a_new['ms'][sel])]); y = e[sel]
    b = np.linalg.lstsq(X, y, rcond=None)[0]; rng = np.random.default_rng(seed); n = len(y)
    bs = np.array([np.linalg.lstsq(X[i], y[i], rcond=None)[0][1] for i in (rng.integers(0, n, n) for _ in range(10000))])
    return dict(b=round(float(b[1]), 3), ci95=np.round(np.percentile(bs, [2.5, 97.5]), 3).tolist())
allm = np.ones(118, bool); compact = np.array([m['sample'] != 'A_UDG' for m in meta])
out = dict(C_d=Cd, rms75=dict(formula=round(rms(err(a_old, C0)), 4), C_d=round(float(r75.min()), 4)),
           new118=dict(boot(e0, e1, allm), slope_formula=slope(e0, allm), slope_Cd=slope(e1, allm)),
           compact103=dict(boot(e0, e1, compact), slope_formula=slope(e0, compact), slope_Cd=slope(e1, compact)))
n = out['new118']; inc = n['slope_Cd']['ci95'][0] <= 0 <= n['slope_Cd']['ci95'][1]; better = n['diff'] < 0 and n['ci95'][1] < 0
out['mark'] = 'HELPS' if (better and inc) else ('PARTLY' if better else 'NO')
print(json.dumps(out, indent=0)); json.dump(out, open('t205_dwarf_size_exp/res205.json', 'w'), indent=1)
