"""SA73 T203 (PROTOCOL_T203.txt): T156's gas step against LoCuSS weak-lensing M500 (Mulroy et al. 2019).
Usage (from dmfit/): PYTHONPATH=. python3 t203_gas_step_locuss/step203.py"""
import sys, json, re, io, contextlib, importlib.util
import numpy as np
from scipy.stats import spearmanr
from scipy.optimize import brentq
spec = importlib.util.spec_from_file_location('s198', 't198_f3_xcop/score198.py'); S = importlib.util.module_from_spec(spec); sys.modules['s198'] = S
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(S)
H = S.H; K = S.K; M = S.M; TH = S.TH
T = json.load(open('t203_gas_step_locuss/mulroy_tables.json')); t1 = {r[0]: r for r in T['table1']['rows'][2:]}; t2 = {r[0]: r for r in T['table2']['rows'][2:]}
val = lambda s: (float(re.match(r'\s*(-?\d+\.?\d*)', s).group(1)) if re.match(r'\s*-?\d', s) else None)
def r500_of(m500, z): return (3 * m500 / (4 * np.pi * 500 * 3 * H.hz(z) ** 2 / (8 * np.pi * H.G))) ** (1 / 3)   # kpc; rho_c = 3 H^2 / (8 pi G), H in km/s/kpc
def m500_from_m200(m200, z):
    c = K.c_dm14(m200, z); rv = (H.G * m200 / (100 * H.hz(z) ** 2)) ** (1 / 3); rs = rv / c; rhoc = 3 * H.hz(z) ** 2 / (8 * np.pi * H.G)
    mr = lambda r: m200 * H.ff(r / rs) / H.ff(c); r5 = brentq(lambda r: mr(r) / (4 / 3 * np.pi * r ** 3) - 500 * rhoc, 1., rv); return mr(r5)
rows = []
for name in t1:
    if name not in t2: continue
    z = val(t1[name][3]); mwl = val(t1[name][5]); mg = val(t2[name][3]); lk = val(t2[name][7])
    if None in (z, mwl, mg): continue
    m500 = mwl * 1e14; r5 = r500_of(m500, z); mgas500kpc = mg * 1e14 * float(S.F(500. / r5)) / float(S.F(1.0)); mbcg = 0.8 * lk * 1e12 if lk else 0.
    pred200 = 10 ** 1.606 * (mgas500kpc + mbcg); pred500 = m500_from_m200(pred200, z); row = dict(name=name, z=z, logM500_WL=round(float(np.log10(m500)), 3), r500=round(float(r5)), e_step=round(float(np.log10(m500 / pred500)), 3), bcg=bool(lk))
    if lk:
        a1 = H.arr([dict(name=name, kind='CLASH_outer', r=500., gb=1e-12, go=1e-12, ms=mbcg, mp=mbcg, re=20., z=z)])
        mh = float(np.atleast_1d(M.halo(TH, a1)[0])[0]); row['e_formula'] = round(float(np.log10(m500 / m500_from_m200(mh, z))), 3)
    rows.append(row)
def sc(sel, k):
    e = np.array([r[k] for r in sel]); obs = np.array([r['logM500_WL'] for r in sel]); return dict(n=len(sel), mean=round(float(e.mean()), 3), rms=round(float(np.sqrt(np.mean(e ** 2))), 3), spearman=round(float(spearmanr(obs - e, obs)[0]), 3))
out = {'gas step, all': sc(rows, 'e_step'), 'gas step, with BCG luminosity': sc([r for r in rows if r['bcg']], 'e_step'), 'formula, with BCG luminosity': sc([r for r in rows if r['bcg']], 'e_formula')}
s = out['gas step, all']; out['marks'] = dict(abs_mean_le_0p10=abs(s['mean']) <= 0.10, rms_le_0p25=s['rms'] <= 0.25, spearman_ge_0p4=s['spearman'] >= 0.4); out['marks_met'] = int(sum(out['marks'].values())); out['clusters'] = rows
for k, v in out.items():
    if k != 'clusters': print(k, json.dumps(v))
json.dump(out, open('t203_gas_step_locuss/res203.json', 'w'), indent=1)
