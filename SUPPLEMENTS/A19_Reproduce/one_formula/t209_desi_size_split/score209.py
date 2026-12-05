"""SA73 T209 (PROTOCOL_T209.txt): the formula's size term against the DESI size split (Treiber et al. 2025, Figure 9).
Usage (from dmfit/): PYTHONPATH=. python3 t209_desi_size_split/score209.py"""
import json, importlib.util, io, contextlib, sys
import numpy as np
spec = importlib.util.spec_from_file_location('d207', 't207_desi_dwarf_lensing/desi207.py')
D = importlib.util.module_from_spec(spec); sys.modules['d207'] = D
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(D)          # T207's frozen formula, SPARC relations and Table 1 bins (rewrites res207.json identically)
M = D.M; H = D.H; T61 = D.T61; TH = D.TH
dig = json.load(open('t209_desi_size_split/digitized209.json'))['points']; hist = json.load(open('t209_desi_size_split/hist209.json'))
DLT = hist['delta_logRe']
desi = sorted([b for b in D.bins if b['sample'] == 'DESI'], key=lambda b: -b['logMstar'])     # rows 1..6 top to bottom
def halo_gas(lm, re_):
    ms = 10 ** lm; mhi = 10 ** np.polyval(D.coeff[1], lm); mp = ms + 1.33 * mhi
    a1 = H.arr([dict(name='d', kind='disk', r=1., gb=1e-12, go=1e-12, ms=ms, mp=mp, re=re_, z=0.1)])
    m0 = float(np.atleast_1d(M.halo(TH, a1)[0])[0]); w = float(np.atleast_1d(T61.gl(a1['ms'], a1['mp'], a1['re'], 0.))[0])
    return np.log10(m0) + T61.U['t'] * w, w
out = {'delta_logRe': DLT, 'delta_mu': hist['delta_mu_large_minus_small']}
for lab, shift in (('primary (+0.14 dex to SPARC scale)', 0.14), ('check (no shift)', 0.0)):
    rows = []
    for i, b in enumerate(desi, start=1):
        s = [p for p in dig if p['row'] == i and p['sample'] == 'small'][0]; l = [p for p in dig if p['row'] == i and p['sample'] == 'large'][0]
        lm = b['logMstar'] + shift; rr = 10 ** np.polyval(D.coeff[0], lm)
        ms_, ws = halo_gas(lm, rr * 10 ** (-DLT / 2)); ml_, wl = halo_gas(lm, rr * 10 ** (DLT / 2))
        es = 0.5 * (s['err_lo'] + s['err_hi']); el = 0.5 * (l['err_lo'] + l['err_hi'])
        xs = np.hypot(es, s.get('lo_extra_dex', 0.) + s.get('hi_extra_dex', 0.)); xl = np.hypot(el, l.get('lo_extra_dex', 0.) + l.get('hi_extra_dex', 0.))
        rows.append(dict(row=i, bin=b['bin'], logMstar=b['logMstar'], logM_small=s['logM'], logM_large=l['logM'], d_obs=round(s['logM'] - l['logM'], 3),
                         err=round(float(np.hypot(es, el)), 3), err_with_hidden=round(float(np.hypot(xs, xl)), 3), Re_rel=round(float(rr), 2),
                         w_small=round(ws, 3), w_large=round(wl, 3), d_pred=round(float(ms_ - ml_), 3)))
    res = {}
    for ek in ('err', 'err_with_hidden'):
        for sel_lab, sel in (('all 6', rows), ('dwarfs (3 bins below 9.25)', [r for r in rows if r['logMstar'] < 9.25])):
            d = np.array([r['d_obs'] for r in sel]); e = np.array([r[ek] for r in sel]); p = np.array([r['d_pred'] for r in sel]); w = 1 / e ** 2
            mean = float((w * d).sum() / w.sum()); E = float(w.sum() ** -0.5); Dp = float((w * p).sum() / w.sum())
            mark = 'SUPPORTS' if (abs(mean - Dp) <= E and mean > 2 * E) else ('AGAINST' if mean < Dp - 2 * E else 'NOT DECIDED')
            res[f'{sel_lab} | {ek}'] = dict(n=len(sel), mean_d_obs=round(mean, 3), E=round(E, 3), D_pred=round(Dp, 3), chi2_formula=round(float((((d - p) / e) ** 2).sum()), 2), chi2_zero=round(float(((d / e) ** 2).sum()), 2), mark=mark)
    out[lab] = dict(rows=rows, scores=res); print(lab)
    for r in rows: print('   row %d %-11s logM* %.2f | small %.2f large %.2f d_obs %+.2f +- %.2f | pred %+.3f (w %.2f/%.2f)' % (r['row'], r['bin'][:11], r['logMstar'], r['logM_small'], r['logM_large'], r['d_obs'], r['err'], r['d_pred'], r['w_small'], r['w_large']))
    for k, v in res.items(): print('   ', k, v)
json.dump(out, open('t209_desi_size_split/res209.json', 'w'), indent=1)
