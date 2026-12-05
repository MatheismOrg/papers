"""SA73 T198 (PROTOCOL_T198.txt and ADDENDUM): forecast 3 on the 12 X-COP clusters: NFW total-field accelerations at 100,
200, 400 and 600 kpc against the frozen formula with the hot gas (f_gas,500 M500 times the stacked X-COP density profile)
and the brightest galaxy (2MASS K, M/L_K 0.8) counted. Usage (from dmfit/): PYTHONPATH=. python3 t198_f3_xcop/score198.py"""
import json, re, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T64 as M
H = M.H; B = M.B; T61 = M.M61; S = M.S; K = H.K
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); T61.U['t'], T61.U['k'] = .1501, .6229; TH = np.array([11.339])
d = 't198_f3_xcop/'; num = lambda s: float(re.match(r'\s*(-?\d+\.?\d*)', s.replace('\u2212', '-')).group(1))
ET = {r[0]: r for r in json.load(open(d + 'ettori_tables.json'))['table1']['rows'][2:]}
EG = {('ZW1215' if r[0] == 'ZwCl1215' else r[0]): r for r in json.load(open(d + 'eckert19_tables.json'))['table2']['rows'][2:] if r[0] != 'Median'}
GH = {r[0]: r for r in json.load(open(d + 'ghirardini_tables.json'))['table1']['rows'][2:]}
X, NE = [], []                                            # the density block only: numeric rows until x stops rising
for r in json.load(open(d + 'ghirardini_tables.json'))['table5']['rows']:
    if not re.match(r'^\d\.\d+e[-+]\d+$', r[0]): continue
    if X and float(r[0]) <= X[-1]: break
    if re.match(r'^\d\.\d+e[-+]\d+$', r[1]): X.append(float(r[0])); NE.append(float(r[1]))
X, NE = np.array(X), np.array(NE)
xx = np.concatenate([[0.], X]); nn = np.concatenate([[NE[0]], NE]); cum = np.concatenate([[0.], np.cumsum(0.5 * (nn[1:] * xx[1:] ** 2 + nn[:-1] * xx[:-1] ** 2) * np.diff(xx))])
F = lambda x: np.interp(x, xx, cum) / np.interp(1.0, xx, cum)   # gas fraction of M_gas(<R500) inside x = r / R500
XSC = json.load(open('../dl198/xsc198.json'))
def dist(z, H0=70., Om=0.3):
    zz = np.linspace(0, z, 2001); dc = 299792.458 / H0 * np.trapezoid(1 / np.sqrt(Om * (1 + zz) ** 3 + 1 - Om), zz) * 1e3; return dc * (1 + z), dc / (1 + z)   # kpc
RAD = np.array([100., 200., 400., 600.])
def rows(ml=0.8, gas=True):
    out, meta = [], []
    for name in GH:
        e = ET[name]; z = num(e[1]); c = num(e[2]); M200 = num(e[9]) * 1e14; R200 = num(e[8]) * 1e3; M500 = num(e[7]) * 1e14; R500 = num(e[6]) * 1e3
        fg = num(EG[name][3]); dl, da = dist(z); src = XSC[name]['sources'][0]; Kext = float(src['K.ext']); reff = float(src['Kr.eff'])
        LK = 10 ** (-0.4 * (Kext - 5 * np.log10(dl * 1e3 / 10) - 3.28)); ms = ml * LK; Re = reff * da * np.pi / 180 / 3600; a = Re / 1.8153
        ff = lambda x: np.log(1 + x) - x / (1 + x); rs = R200 / c
        Mt = M200 * ff(RAD / rs) / ff(c); Mg = fg * M500 * F(RAD / R500) if gas else 0. * RAD; Mb = ms * RAD ** 2 / (RAD + a) ** 2
        for i, r in enumerate(RAD):
            out.append(dict(name=name, kind='CLASH_outer', r=r, gb=H.G * (Mb[i] + Mg[i]) / r ** 2 * H.ACC, go=H.G * Mt[i] / r ** 2 * H.ACC, ms=ms, mp=ms, re=Re, z=z))
        m05 = M200 * ff(500. / rs) / ff(c)
        meta.append(dict(name=name, z=z, c200=c, logM200=round(float(np.log10(M200)), 3), f_gas500=fg, K_ext=Kext, Kr_eff_arcsec=reff, logMstar=round(float(np.log10(ms)), 3), Re_kpc=round(float(Re), 1),
                         M05_table=num(e[3]) * 1e14, M05_nfw=float(m05), check_500kpc_dex=round(float(np.log10(num(e[3]) * 1e14 / m05)), 3)))
    return out, meta
A0 = 1.2e-10; nu = lambda y: 1 / (1 - np.exp(-np.sqrt(y)))
def g_std(a):
    m = S.m_exp(a['ms'], a['z'], S.thresholds(a)); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8); c = K.c_dm14(m, a['z'])
    rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); return a['gb'] + H.G * (1 - H.FB) * m * H.ff(a['r'] * c / rv) / H.ff(c) / a['r'] ** 2 * H.ACC
def score(ml=0.8, gas=True):
    rr, meta = rows(ml, gas); a = H.arr(rr); go = a['go']
    E = {'formula': np.log10(go / H.gpred('MOGF0IESBC', TH, a)), "MOND's relation": np.log10(go / (a['gb'] * nu(a['gb'] / A0))), 'standard halos': np.log10(go / g_std(a))}
    o = {k: dict(offset=round(float(v.mean()), 4), error=round(float(np.sqrt(np.mean(v ** 2))), 4)) for k, v in E.items()}
    per = {m['name']: dict(m, e_formula=[round(float(x), 3) for x in E['formula'][4 * i:4 * i + 4]]) for i, m in enumerate(meta)}
    f = o['formula']; mark = 'HOLDS' if (abs(f['offset']) <= 0.05 and f['error'] < 0.13) else ('FAILS' if (abs(f['offset']) > 0.10 or f['error'] > 0.16) else 'NOT DECIDED')
    return dict(n_points=len(rr), n_clusters=len(meta), scores=o, mark=mark, clusters=per)
out = {'primary (M/L_K 0.8, gas counted)': score(), 'check M/L_K 0.6': score(0.6), 'check M/L_K 1.0': score(1.0), 'check gas left out': score(0.8, False)}
for k, v in out.items(): print(k, json.dumps({x: v[x] for x in ('n_clusters', 'scores', 'mark')}))
for n, c in out['primary (M/L_K 0.8, gas counted)']['clusters'].items():
    print('  %-8s z %.4f logM200 %.2f c %.2f fgas %.3f K %.2f logM* %.2f Re %5.1f | e at 100,200,400,600: %s | 500 kpc check %+.3f' % (n, c['z'], c['logM200'], c['c200'], c['f_gas500'], c['K_ext'], c['logMstar'], c['Re_kpc'], c['e_formula'], c['check_500kpc_dex']))
json.dump(out, open('t198_f3_xcop/res198.json', 'w'), indent=1)
