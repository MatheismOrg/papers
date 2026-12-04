"""SA73 T165: PROTOCOL_T165.txt. Usage: PYTHONPATH=<dmfit> python3 score165.py <auger.tsv> <mpa_masses.json> <out.json>
T107's code (slacs107.py) with one change: the stellar mass given to the halo can be the VAGC-scale mass from SDSS."""
import sys, os, json, numpy as np
import harness_T45 as M5
c46 = open(os.path.join(os.path.dirname(M5.__file__), 'compare46.py')).read().split("\nres = {}")[0].split('"""', 2)[2]
C = {'__name__': 'c46'}; exec(compile(c46, 'compare46_defs', 'exec'), C)          # definitions only (no rerun, no file written)
H = C['H']; S = C['S']; K = H.K; B = S.B
L = [l.rstrip('\n') for l in open(sys.argv[1], encoding='utf-8')]
i = [k for k, l in enumerate(L) if l.startswith('#Table')][1]; body = [l for l in L[i:] if l and not l.startswith('#')]
h = body[0].split('\t'); rows = [dict(zip(h, [x.strip() for x in r.split('\t')])) for r in body[3:]]
def re_arc(r):
    for k in ('Re(V)', 'Re(I)', 'Re(B)'):
        if r[k]: return float(r[k])
    return None
use = [r for r in rows if r['Mass'] and r['RE'] and r['logMc'] and r['logMs'] and r['sigma'] and re_arc(r)]
MPA = {o['name']: o for o in json.load(open(sys.argv[2]))}
XM = np.array([10.39, 10.70, 10.97, 11.20, 11.38, 11.56, 11.75]); OFF = np.array([.11, .12, .11, .10, .09, .08, .07])
def vagc(name):
    o = MPA.get(name)
    if not o or 'lgm_p50' not in o or not (o['lgm_p50'] > 0): return None
    return o['lgm_p50'] - float(np.interp(o['lgm_p50'], XM, OFF))
def dA_kpc_per_arcsec(z, h0=0.7, om=0.3):
    zz = np.linspace(0, z, 2001); dc = np.trapezoid(1 / np.sqrt(om * (1 + zz) ** 3 + 1 - om), zz) * 299792.458 / (100 * h0)
    return dc / (1 + z) * 1e3 * np.pi / 180 / 3600
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119])
r = np.logspace(-2, np.log10(3e4), 6000)
def cyl(Msph, R):
    k = r >= R; rr = np.concatenate([[R], r[k]]); mm = np.concatenate([[np.interp(R, r, Msph)], Msph[k]])
    rm = np.sqrt(rr[1:] * rr[:-1]); return mm[0] + np.sum(np.diff(mm) * (1 - np.sqrt(np.clip(1 - R ** 2 / rm ** 2, 0, 1))))
def lens_setup(q):
    z = float(q['zlens']); re = re_arc(q) * dA_kpc_per_arcsec(z); R = float(q['RE'])
    mpull = 10 ** float(q['logMs']) * 10 ** (0.38 * np.log10(float(q['sigma']) / 200) - 0.06)
    a = re / 1.8153; Mb = mpull * r ** 2 / (r + a) ** 2
    return dict(name=q['SDSS'], type=q['MType'], z=z, re=re, R=R, obs=float(q['Mass']), logMc=float(q['logMc']), Mb=Mb)
def nfw(m, z):
    c = float(K.c_dm14(m, z)); rv = float((H.G * m / (100 * H.hz(z) ** 2)) ** (1 / 3)); return (1 - H.FB) * m * H.ff(np.minimum(r, rv) * c / rv) / H.ff(c)
def errors(lenses, lms_key, lmt):
    th = np.array([lmt]); out = {'formula': [], 'standard': [], 'MOND': [], 'stars': []}
    for d in lenses:
        ms = 10 ** d[lms_key]; z = d['z']
        mf = float(M5.P.G.mass(th, np.array([ms]), np.array([ms]), np.array([d['re']]), np.array([z]), 0.)[0]); me = float(S.m_exp(np.array([ms]), np.array([z]), 0.)[0])
        gN = H.G * d['Mb'] / r ** 2 * H.ACC
        pred = dict(formula=cyl(d['Mb'] + nfw(mf, z), d['R']), standard=cyl(d['Mb'] + nfw(me, z), d['R']), MOND=cyl(d['Mb'] * C['nu'](gN / C['A0']), d['R']), stars=cyl(d['Mb'], d['R']))
        for k, v in pred.items(): out[k].append(d['obs'] - np.log10(v))
    return {k: np.array(v) for k, v in out.items()}
rms = lambda e: float(np.sqrt(np.mean(e ** 2)))
def summary(E, seed):
    n = len(E['formula']); idx = np.random.default_rng(seed).integers(0, n, (4000, n))
    d = np.sqrt((E['formula'][idx] ** 2).mean(1)) - np.sqrt((E['standard'][idx] ** 2).mean(1))
    return dict(n=n, rms={k: round(rms(v), 4) for k, v in E.items()}, mean={k: round(float(v.mean()), 4) for k, v in E.items()},
                formula_minus_standard=dict(diff=round(rms(E['formula']) - rms(E['standard']), 4), ci95=np.percentile(d, [2.5, 97.5]).round(4).tolist()))
ALL = [lens_setup(q) for q in use]
res = dict(check_T107_all=summary(errors(ALL, 'logMc', 11.339), 20261201))
SUB = []
for d in ALL:
    v = vagc(d['name'])
    if v is not None: d['logMv'] = v; SUB.append(d)
res['dropped_no_sdss_mass'] = [d['name'] for d in ALL if 'logMv' not in d]
dif = np.array([d['logMc'] - d['logMv'] for d in SUB])
res['auger_minus_vagc'] = dict(median=round(float(np.median(dif)), 3), mean=round(float(dif.mean()), 3), std=round(float(dif.std()), 3),
                               p16_p84=np.percentile(dif, [16, 84]).round(3).tolist(), median_logMc=round(float(np.median([d['logMc'] for d in SUB])), 3),
                               median_logM_vagc=round(float(np.median([d['logMv'] for d in SUB])), 3))
res['auger_inputs'] = summary(errors(SUB, 'logMc', 11.339), 20261204)
res['vagc_inputs'] = summary(errors(SUB, 'logMv', 11.339), 20261204)
LOOK = [10.6, 11.0, 11.2, 11.339, 11.5, 11.7]
res['look_formula_rms'] = {key: {str(t): round(rms(errors(SUB, key, t)['formula']), 4) for t in LOOK} for key in ('logMc', 'logMv')}
gap = {key: round(v['11.339'] - min(v.values()), 4) for key, v in res['look_formula_rms'].items()}
res['look_gap'] = gap
s = res['vagc_inputs']
res['marks'] = {'1_formula_le_standard_plus_0.004': bool(s['rms']['formula'] <= s['rms']['standard'] + 0.004),
                '2_gap_smaller_than_auger': bool(gap['logMv'] < gap['logMc']), '3_mean_within_0.10': bool(abs(s['mean']['formula']) <= 0.10)}
res['lenses'] = [dict(name=d['name'], type=d['type'], logMc=d['logMc'], logM_vagc=round(d.get('logMv', np.nan), 3) if 'logMv' in d else None) for d in ALL]
json.dump(res, open(sys.argv[3], 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'lenses'}, indent=1))
