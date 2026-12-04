"""SA73 T126: PROTOCOL_T126.txt. Usage: PYTHONPATH=<dmfit> python3 reyes126.py"""
import json, io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T61 as M61
    import harness as H0
H = M61.H; B = M61.B; S = M61.S; G43 = M61.G43
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); TH = np.array([11.339]); M61.U['t'], M61.U['k'] = 0.1501, 0.6229
d = H0.arr(H0.disk_rows(H0.disks())); g = {}
for n, ms, mp, re_ in zip(d['name'], d['ms'], d['mp'], d['re']): g[n] = (ms, mp, re_)
ms0 = np.array([v[0] for v in g.values()]); mp0 = np.array([v[1] for v in g.values()]); re0 = np.array([v[2] for v in g.values()])
pre = np.polyfit(np.log10(ms0), np.log10(re0), 1); pgas = np.polyfit(np.log10(ms0), np.log10(mp0 / ms0), 1)
hf = 0.7 / 0.671
XL = [9.14, 9.44, 9.74, 10.07, 10.34, 10.65, 10.95, 11.20]; XG = [-0.242, -0.459, -0.748, -0.869, -1.175, -1.231, -1.475, -1.589]
BINS = [(9.792, 0.0555, 1.61, 0.13), (10.428, 0.0744, 1.36, 0.09), (10.814, 0.0762, 1.42, 0.13)]
out = dict(size_fit=pre.round(4).tolist(), gas_fit=pgas.round(4).tolist(), bins=[])
cf = cs = 0.
for lm, z, lr, er in BINS:
    ms = 10 ** lm * hf ** 2; obs = np.log10(10 ** (lm + lr) * hf); re_ = 10 ** np.polyval(pre, np.log10(ms)); mp = ms * (1 + 1.33 * 10 ** np.interp(np.log10(ms), XL, XG))
    a = dict(ms=np.array([ms]), mp=np.array([mp]), re=np.array([re_]), z=np.array([z]))
    m = float(G43.mass(TH, a['ms'], a['mp'], a['re'], a['z'], 0.)[0]); w = float(M61.gl(a['ms'], a['mp'], a['re'], 0.)[0]); mc = m * 10 ** (M61.U['t'] * w)
    me = float(S.m_exp(a['ms'], a['z'], 0.)[0]); abc = B.FROZEN['abc']; ste = 10 ** abc[0] * (ms / 1e10) ** abc[1] * (re_ / 3) ** abc[2]; out.setdefault('terms', []).append(dict(logMstar=round(float(np.log10(ms)), 3), gas_term=round(float(mp / H.FB / m), 3), stellar_term=round(float(ste / m), 3)))
    df, ds = np.log10(mc) - obs, np.log10(me) - obs; cf += (df / er) ** 2; cs += (ds / er) ** 2
    out['bins'].append(dict(logMstar=round(float(np.log10(ms)), 3), obs_logM200=round(float(obs), 3), err=er, formula=round(float(np.log10(mc)), 3), formula_no_core=round(float(np.log10(m)), 3),
                            standard=round(float(np.log10(me)), 3), dev_formula=round(float(df), 3), dev_standard=round(float(ds), 3), Re_kpc=round(float(re_), 2), Mp_over_Ms=round(float(mp / ms), 3), w=round(w, 3)))
out['chi2'] = dict(formula=round(cf, 2), standard=round(cs, 2))
top = out['bins'][-1]
out['marks'] = {'1_chi2_le_7.81': bool(cf <= 7.81), '2_top_bin_within_1sigma': bool(abs(top['dev_formula']) <= top['err']), '3_within_1_of_standard': bool(cf <= cs + 1.0)}
json.dump(out, open('t142_gas/res142.json', 'w'), indent=1); print(json.dumps(out, indent=1))
