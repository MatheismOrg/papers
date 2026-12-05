"""SA73 T211 (PROTOCOL_T211.txt): T210's rebuild (run/f6_sga.py) with a single-Sersic fit in another band or mode
(fit211.py); M* = NSA Sersic mass times the fit's flux in that band (Galactic transmission of the same band) over NSA's
Sersic flux in that band. Usage (from this folder): python3 -I f6_band.py <dmfit dir> <nsa_manga_bcg.csv> <t176 sga_manga.csv>
<sersic211_X.csv> <nsa_grz.csv> <band g|r|z> <out.json>"""
import sys, csv, re, json
dm, nsa_csv, sga_csv, fit_csv, grz_csv, BAND, out_json = sys.argv[1:8]; LOOK = False
sys.argv = sys.argv[:1] + ['/dev/null']; exec(open('jeans53.py').read().split('rows = []')[0])
sys.path.insert(0, dm)
import numpy as np
from scipy.optimize import brentq
from colossus.cosmology import cosmology
import harness_T48 as M8
M = M8.P; H = M.H; B = M.B; B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); th = np.array([11.339])
nsa = {r['plateifu']: {k: float(v) for k, v in r.items() if k != 'plateifu'} for r in csv.DictReader(open(nsa_csv))}
sga = {r['plateifu']: r for r in csv.DictReader(open(sga_csv))}
fitd = {r['plateifu']: r for r in csv.DictReader(open(fit_csv)) if r.get('status') == 'fit'}
NSAB = {r['plateifu']: float(r['sersic_nmgy_' + BAND]) for r in csv.DictReader(l for l in open(grz_csv) if not l.startswith('#'))}
tab = {}
for l in open(H.PKG / 'data/Clusters/manga_bcg_table1_extracted.txt'):
    if not l.strip(): continue
    ident, rest = l.strip().split(maxsplit=1); v = [float(t) for t in re.findall(r'[-+]?\d+(?:\.\d+)?', rest)]
    tab[ident.replace('\u2217', '').replace('*', '')] = dict(z=v[0], n=v[1], re=v[2], xl=v[3], m=v[4], b=v[5], lgM=v[6], sig=v[8], lgb=v[10], lgo=v[12])
A = H.arr([r for r in H.cluster_rows() if r['kind'] == 'MaNGA_BCG']); ids_all = [n.replace('MaNGA_', '') for n in A['name']]
c70 = cosmology.setCosmology('flat70', dict(flat=True, H0=70., Om0=0.3, Ob0=0.049, sigma8=0.81, ns=0.96))
def free(i): return i in fitd
def inputs(i, use_sga):
    kpa = c70.angularDiameterDistance(nsa[i]['nsa_z']) / 0.7 * 1e3 * np.pi / 180 / 3600
    if use_sga:
        f = fitd[i]; s = sga[i]
        if LOOK:     # look (not scored): curve-of-growth total, R_SMA50 and NSA's n
            fl = 10 ** (-0.4 * (float(f['cog_mtot']) - 22.5)) / float(f['mw_r']); ratio = fl / float(s['nsa_sersic_nmgy_r'])
            return float(f['R_SMA50']) * kpa, nsa[i]['nsa_sersic_n'], nsa[i]['nsa_sersic_mass'] / 0.7 ** 2 * ratio, ratio
        fl = 10 ** (-0.4 * (float(f['mtot']) - 22.5)) / float(f['mw']); ratio = fl / NSAB[i]
        return float(f['re_arcsec']) * kpa, float(f['n']), nsa[i]['nsa_sersic_mass'] / 0.7 ** 2 * ratio, ratio
    return nsa[i]['nsa_sersic_th50'] * kpa, nsa[i]['nsa_sersic_n'], nsa[i]['nsa_sersic_mass'] / 0.7 ** 2, 1.
def run(sel, fill):
    k_idx = [k for k, i in enumerate(ids_all) if (free(i) or fill) and i in nsa]
    ids = [ids_all[k] for k in k_idx]; a = {key: (v[k_idx] if hasattr(v, '__len__') and len(v) == len(ids_all) else v) for key, v in A.items()}
    vals = [inputs(i, free(i)) for i in ids]; reS = np.array([v[0] for v in vals]); nS = np.array([v[1] for v in vals]); MS = np.array([v[2] for v in vals])
    reT = np.array([tab[i]['re'] for i in ids]); nT = np.array([tab[i]['n'] for i in ids]); MT = 10 ** np.array([tab[i]['lgM'] for i in ids])
    rs = np.array([brentq(lambda x, q=tab[i]: np.log10(G * 10 ** q['lgM'] * f2d(x, q['n']) / (x * q['re']) ** 2 * ACC) - q['lgb'], .01, 50) for i in ids]) * reT
    fb = (MS * f2d(rs / reS, nS)) / (MT * f2d(rs / reT, nT))
    go = np.array([gobs(rs[k], nS[k], reS[k], tab[i]['sig'], tab[i]['m'], tab[i]['b'], reT[k]) / gobs(rs[k], nT[k], reT[k], tab[i]['sig'], tab[i]['m'], tab[i]['b'], reT[k]) for k, i in enumerate(ids)])
    b = dict(a); b['gb'] = a['gb'] * fb; b['ms'] = MS; b['mp'] = MS; b['re'] = reS; b['r'] = rs; gob = a['go'] * go
    S = M.S; K = H.K; A0 = 1.2e-10; nu = lambda y: 1 / (1 - np.exp(-np.sqrt(y)))
    def g_lcdm(bb):
        m = S.m_exp(bb['ms'], bb['z'], S.thresholds(bb)); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8)
        c = K.c_dm14(m, bb['z']); rv = (H.G * m / (100 * H.hz(bb['z']) ** 2)) ** (1 / 3)
        return bb['gb'] + H.G * (1 - H.FB) * m * H.ff(bb['r'] * c / rv) / H.ff(c) / bb['r'] ** 2 * H.ACC
    rng = np.random.default_rng(5353); n = len(ids); IDX = rng.integers(0, n, (20000, n)); res = dict(n=n, n_sga_free=int(sum(free(i) for i in ids)))
    for mod, g in (('formula', H.gpred(M.MODEL, th, b)), ('standard halos', g_lcdm(b)), ('MOND', b['gb'] * nu(b['gb'] / A0))):
        e = np.log10(gob / g); cb = np.array([np.corrcoef(np.log10(reS)[ix], e[ix])[0, 1] for ix in IDX]); rb = np.sqrt((e[IDX] ** 2).mean(1))
        res[mod] = dict(rms=round(float(np.sqrt(np.mean(e ** 2))), 4), rms_boot95=np.round(np.percentile(rb, [2.5, 97.5]), 4).tolist(), mean=round(float(e.mean()), 3),
                        corr_logRe=round(float(np.corrcoef(np.log10(reS), e)[0, 1]), 3), corr_boot95=np.round(np.percentile(cb, [2.5, 97.5]), 3).tolist())
    res['flux_ratio_sga_over_nsa'] = dict(median=round(float(np.median([v[3] for v, i in zip(vals, ids) if free(i)] or [np.nan])), 3))
    res['log_re_ratio_sga_over_nsa'] = round(float(np.median([np.log10(v[0] / inputs(i, False)[0]) for v, i in zip(vals, ids) if free(i)] or [np.nan])), 3)
    res['n_sga_minus_nsa'] = round(float(np.median([v[1] - inputs(i, False)[1] for v, i in zip(vals, ids) if free(i)] or [np.nan])), 3)
    return res
out = {'primary: SGA ellipse single-Sersic fits only': run('free', False), 'secondary: all 50, NSA values where no SGA fit': run('free', True)}
for k, v in out.items(): print(k, json.dumps(v))
f = out['primary: SGA ellipse single-Sersic fits only']['formula']
out['verdict_primary'] = 'holds' if (f['rms'] < .10 and f['corr_logRe'] < .3) else ('fails' if (f['rms'] > .116 or f['corr_logRe'] > .45) else 'undecided')
print('verdict (primary):', out['verdict_primary']); json.dump(out, open(out_json, 'w'), indent=1)
