"""T96 (PROTOCOL_T96.txt): blind test of the final formula's cluster branch, with the hot gas counted, on the XXL-N
clusters with HSC lensing: predicted halo mass from the brightest galaxy's stars and the gas mass inside 500 kpc against
the temperature mass calibrated on lensing (M200MT) and, by rank, against the lensing mass. Nothing fitted.
Usage: python3 -I blind_xxl_T96.py <dir with the five VizieR tables> <out.json>"""
import sys, json, re, io, contextlib, hashlib, os
sys.path.insert(0, '/tmp/claude-0/-home-claude/0a1f618d-0405-5db3-a0ab-84f1f9545369/scratchpad/dmfit')
import numpy as np
from scipy.stats import spearmanr
with contextlib.redirect_stdout(io.StringIO()): import final_T62 as F
H = F.P.H; R = F.T; B = F.P.B; S37 = F.P.S; Y = S37.Y
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); TH = np.array([11.339]); MASS = R.G43.mass
DATA, OUT = sys.argv[1], sys.argv[2]
def read_tsv(name):
    raw = open(os.path.join(DATA, name), 'rb').read(); t = raw.decode('utf-8', 'replace').split('\n')
    for i, l in enumerate(t):
        if l and not l.startswith('#') and i + 2 < len(t) and re.match(r'^[-\t ]+$', t[i + 2] or 'x'):
            names = l.split('\t')
            return [dict(zip(names, [x.strip() for x in r.split('\t')])) for r in t[i + 3:] if r.strip() and not r.startswith('#')], hashlib.sha256(raw).hexdigest()
    raise SystemExit('no table in ' + name)
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return float('nan')
def xid(s): return int(re.search(r'(\d+)', s).group(1))
d1, h1 = read_tsv('xxl365gc.tsv'); d2, h2 = read_tsv('xxlnbcg.tsv'); d3, h3 = read_tsv('xxlngal.tsv'); d4, h4 = read_tsv('xxl100bc.tsv'); d5, h5 = read_tsv('umetsu2020_table2.tsv')
GC = {xid(r['XLSSC']): r for r in d1}; BCG = {xid(r['XLSSC']): r for r in d2}; LAV = {xid(r['XLSSC']): fl(r['BGCMass']) for r in d4}
gra = np.array([fl(r['RAJ2000']) for r in d3]); gde = np.array([fl(r['DEJ2000']) for r in d3]); gz = np.array([fl(r['z']) for r in d3]); gm = np.array([fl(r['Mass']) for r in d3])
man = {(r['ms'], r['re']) for r in H.cluster_rows() if r['kind'] == 'MaNGA_BCG'}
P_RE = np.polyfit(np.log10([a for a, _ in man]), np.log10([b for _, b in man]), 1)
rows = []; count = dict(D5=len(d5), with_gas=0, with_bcg_entry=0, with_bcg_mass=0)
for r in d5:
    k = xid(r['XLSSC'])
    if k not in GC or not fl(GC[k]['Mgas500kpc']) > 0: continue
    count['with_gas'] += 1
    if k not in BCG: continue
    count['with_bcg_entry'] += 1
    ra, de, zc = fl(BCG[k]['RAdegBCG']), fl(BCG[k]['DEdegBCG']), fl(GC[k]['z'])
    sep = np.hypot((gra - ra) * np.cos(np.radians(de)), gde - de) * 3600.
    ok = (sep <= 2.0) & (np.abs(gz - zc) <= 0.02) & np.isfinite(gm) & (gm > 0)
    if not ok.any(): continue
    j = int(np.argmin(np.where(ok, sep, np.inf))); count['with_bcg_mass'] += 1
    rows.append(dict(id=k, z=zc, cls=int(fl(r['Cl'])), ms=10 ** gm[j], mgas=fl(GC[k]['Mgas500kpc']) * 1e11, sep=float(sep[j]), flag=BCG[k]['flag'],
                     m200=fl(r['M200']) * 1e14, e200=fl(r['e_M200']) * 1e14, sn=fl(r['S/N']), mt=fl(r['M200MT']) * 1e14, lav=LAV.get(k, float('nan')) * 1e11 * 0.61))
rows.sort(key=lambda x: x['id']); N = len(rows)
A = {k: np.array([x[k] for x in rows], float) for k in ('z', 'ms', 'mgas', 'm200', 'e200', 'sn', 'mt', 'lav')}
T = np.isfinite(A['mt']) & (A['mt'] > 0); L = np.isfinite(A['m200']) & (A['m200'] > 0)
def lim(z, shift=0.): return 10 ** (13.5 + 0.8 * (z - 0.1) / 0.9 + shift) / 0.7
def predict(ms, mgas, z, hfac=1.):
    re_ = 10 ** np.polyval(P_RE, np.log10(ms)); thr = lim(z) * hfac; mp = ms + mgas
    return {'formula_gas': MASS(TH, ms, mp, re_, z, thr), 'formula_no_gas': MASS(TH, ms, ms.copy(), re_, z, thr),
            'gas_term_only': mp / H.FB, 'moster_mean_inversion': np.asarray(Y.moster(ms, z), float),
            'formula_gas_no_selection': MASS(TH, ms, mp, re_, z, np.zeros(len(ms))),
            'formula_gas_line_minus_0p2': MASS(TH, ms, mp, re_, z, lim(z, -.2) * hfac), 'formula_gas_line_plus_0p2': MASS(TH, ms, mp, re_, z, lim(z, .2) * hfac),
            'formula_gas_fixed_1e14': MASS(TH, ms, mp, re_, z, np.full(len(ms), 1e14))}
P = predict(A['ms'], A['mgas'], A['z'])
# gas-only power law, five folds by rank of XLSSC number modulo 5, on set T
iT = np.where(T)[0]; fold = np.arange(len(iT)) % 5; cv = np.full(N, np.nan); coef = []
for f in range(5):
    tr, te = iT[fold != f], iT[fold == f]; c = np.polyfit(np.log10(A['mgas'][tr]), np.log10(A['mt'][tr]), 1); coef.append([float(v) for v in c])
    cv[te] = 10 ** np.polyval(c, np.log10(A['mgas'][te]))
P['gas_only_power_law_cv'] = cv
rng = np.random.default_rng(20261201); nT, nL = int(T.sum()), int(L.sum()); bT = rng.integers(0, nT, (4000, nT)); bL = rng.integers(0, nL, (4000, nL))
obsT = np.log10(A['mt'][T]); wl = A['m200'][L]
def rms(x, axis=None): return np.sqrt(np.mean(x ** 2, axis=axis))
def ci(x): return [round(float(v), 4) for v in np.percentile(x, [2.5, 50, 97.5])]
def rho_boot(p):
    return np.array([spearmanr(p[i], wl[i])[0] for i in bL])
def stats(p, full=True):
    d = np.log10(p[T]) - obsT; o = dict(N=int(len(d)), mean=round(float(d.mean()), 4), median=round(float(np.median(d)), 4), rms=round(float(rms(d)), 4),
        rms_about_median=round(float(rms(d - np.median(d))), 4), within_0p3=round(float(np.mean(np.abs(d) < .3)), 3),
        corr_d_logMstar=round(float(np.corrcoef(d, np.log10(A['ms'][T]))[0, 1]), 3), corr_d_logMgas=round(float(np.corrcoef(d, np.log10(A['mgas'][T]))[0, 1]), 3),
        spearman_M200MT=round(float(spearmanr(p[T], A['mt'][T])[0]), 3))
    if np.all(np.isfinite(p[L])):
        o['spearman_lensing_M200'] = round(float(spearmanr(p[L], wl)[0]), 3)
        if full: o['spearman_lensing_M200_ci95'] = ci(rho_boot(p[L]))
        for s in (2, 3):
            k = L & (A['sn'] >= s) & np.isfinite(p)
            o['median_log_ratio_to_lensing_SN_ge_%d' % s] = [int(k.sum()), round(float(np.median(np.log10(p[k] / A['m200'][k]))), 3) if k.any() else None]
    return o
res = dict(protocol_sha256=hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'PROTOCOL_T96.txt'), 'rb').read()).hexdigest(),
           data_sha256=dict(xxl365gc=h1, xxlnbcg=h2, xxlngal=h3, xxl100bc=h4, umetsu2020_table2=h5), counts=count, N=N, N_setT=nT, N_setL=nL,
           P_RE=[round(float(v), 4) for v in P_RE], f_b=float(H.FB),
           ranges=dict(z=[float(A['z'].min()), float(np.median(A['z'])), float(A['z'].max())], logMstar=[round(float(v), 2) for v in np.percentile(np.log10(A['ms']), [0, 50, 100])],
                       logMgas=[round(float(v), 2) for v in np.percentile(np.log10(A['mgas']), [0, 50, 100])], logM200MT=[round(float(v), 2) for v in np.percentile(obsT, [0, 50, 100])],
                       lensing_SN=[round(float(v), 2) for v in np.percentile(A['sn'][L], [0, 50, 100])], bcg_flags={f: int(sum(1 for x in rows if x['flag'] == f)) for f in set(x['flag'] for x in rows)}),
           predictors={k: stats(v) for k, v in P.items()}, gas_only_coefficients_by_fold=coef)
d0 = np.median(obsT) - obsT; res['constant_median'] = dict(N=nT, rms=round(float(rms(d0)), 4))
dF = np.log10(P['formula_gas'][T]) - obsT
base_b = np.array([rms(np.median(obsT[i]) - obsT[i]) for i in bT]); form_b = rms(dF[bT], axis=1)
res['mark_c_formula_minus_constant_ci95'] = ci(form_b - base_b)
for k in ('gas_only_power_law_cv', 'formula_no_gas', 'gas_term_only', 'moster_mean_inversion'):
    dk = np.log10(P[k][T]) - obsT; res['formula_minus_%s_rms_ci95' % k] = ci(form_b - rms(dk[bT], axis=1))
res['spearman_lensing_M200_of_Mgas'] = [round(float(spearmanr(A['mgas'][L], wl)[0]), 3), ci(rho_boot(A['mgas'][L]))]
res['spearman_lensing_M200_of_Mstar'] = [round(float(spearmanr(A['ms'][L], wl)[0]), 3), ci(rho_boot(A['ms'][L]))]
res['spearman_M200MT_of_Mgas_and_Mstar'] = [round(float(spearmanr(A['mgas'][T], A['mt'][T])[0]), 3), round(float(spearmanr(A['ms'][T], A['mt'][T])[0]), 3)]
# D4 masses (Salpeter x 0.61) on the shared clusters, beside the D3 masses on the same clusters
kl = np.isfinite(A['lav']) & (A['lav'] > 0) & T
if kl.sum() >= 5:
    pl = predict(A['lav'][kl], A['mgas'][kl], A['z'][kl])['formula_gas']; dl = np.log10(pl) - np.log10(A['mt'][kl]); dd = np.log10(P['formula_gas'][kl]) - np.log10(A['mt'][kl])
    res['lavoie_masses_shared_clusters'] = dict(N=int(kl.sum()), with_D4=dict(mean=round(float(dl.mean()), 4), rms=round(float(rms(dl)), 4)), with_D3=dict(mean=round(float(dd.mean()), 4), rms=round(float(rms(dd)), 4)),
                                                 median_log_D4_over_D3=round(float(np.median(np.log10(A['lav'][kl] / A['ms'][kl]))), 3))
# h = 0.70 -> 0.671
ph = predict(A['ms'] * 1.088, A['mgas'] * 1.112, A['z'], 1.043)['formula_gas']; dh = np.log10(ph[T]) - (obsT + np.log10(1.043))
res['h_converted'] = dict(mean=round(float(dh.mean()), 4), rms=round(float(rms(dh)), 4))
f = res['predictors']['formula_gas']; rho = f.get('spearman_lensing_M200_ci95', [0, 0, 0])
res['marks'] = dict(a_abs_mean_le_0p10=bool(abs(f['mean']) <= .10), b_rms_le_0p30=bool(f['rms'] <= .30),
                    c_below_constant_interval_below_zero=bool(f['rms'] < res['constant_median']['rms'] and res['mark_c_formula_minus_constant_ci95'][2] < 0),
                    d_rank_with_lensing_interval_above_zero=bool(f.get('spearman_lensing_M200', 0) > 0 and rho[0] > 0))
res['passes'] = bool(all(res['marks'].values()))
json.dump(res, open(OUT, 'w'), indent=1); print(json.dumps(res, indent=1)); print('T96 passes:', res['passes'])
