"""SA73 T107: PROTOCOL_T107.txt. Usage: PYTHONPATH=<dmfit> python3 slacs107.py <auger.tsv> <out.json>"""
import sys, json, numpy as np
import harness_T45 as M5
import compare46 as C
H = C.H; S = C.S; K = H.K; B = S.B
L = [l.rstrip('\n') for l in open(sys.argv[1], encoding='utf-8')]
i = [k for k, l in enumerate(L) if l.startswith('#Table')][1]; body = [l for l in L[i:] if l and not l.startswith('#')]
h = body[0].split('\t'); rows = [dict(zip(h, [x.strip() for x in r.split('\t')])) for r in body[3:]]
def re_arc(r):
    for k in ('Re(V)', 'Re(I)', 'Re(B)'):
        if r[k]: return float(r[k])
    return None
use = [r for r in rows if r['Mass'] and r['RE'] and r['logMc'] and r['logMs'] and r['sigma'] and re_arc(r)]
def dA_kpc_per_arcsec(z, h0=0.7, om=0.3):
    zz = np.linspace(0, z, 2001); dc = np.trapezoid(1 / np.sqrt(om * (1 + zz) ** 3 + 1 - om), zz) * 299792.458 / (100 * h0)
    return dc / (1 + z) * 1e3 * np.pi / 180 / 3600
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); th = np.array([11.339])
r = np.logspace(-2, np.log10(3e4), 6000)
def cyl(Msph, R):
    k = r >= R; rr = np.concatenate([[R], r[k]]); mm = np.concatenate([[np.interp(R, r, Msph)], Msph[k]])
    rm = np.sqrt(rr[1:] * rr[:-1]); return mm[0] + np.sum(np.diff(mm) * (1 - np.sqrt(np.clip(1 - R ** 2 / rm ** 2, 0, 1))))
out_rows = []
for q in use:
    z = float(q['zlens']); re = re_arc(q) * dA_kpc_per_arcsec(z); R = float(q['RE']); ms = 10 ** float(q['logMc'])
    mpull = 10 ** float(q['logMs']) * 10 ** (0.38 * np.log10(float(q['sigma']) / 200) - 0.06)
    a = re / 1.8153; Mb = mpull * r ** 2 / (r + a) ** 2
    def nfw(m):
        c = float(K.c_dm14(m, z)); rv = float((H.G * m / (100 * H.hz(z) ** 2)) ** (1 / 3)); return (1 - H.FB) * m * H.ff(np.minimum(r, rv) * c / rv) / H.ff(c)
    mf = float(M5.P.G.mass(th, np.array([ms]), np.array([ms]), np.array([re]), np.array([z]), 0.)[0]); me = float(S.m_exp(np.array([ms]), np.array([z]), 0.)[0])
    gN = H.G * Mb / r ** 2 * H.ACC
    pred = dict(formula=cyl(Mb + nfw(mf), R), standard=cyl(Mb + nfw(me), R), MOND=cyl(Mb * C.nu(gN / C.A0), R), stars=cyl(Mb, R))
    out_rows.append(dict(name=q['SDSS'], type=q['MType'], z=z, RE_kpc=R, Re_kpc=round(re, 2), log_obs=float(q['Mass']), logMc=float(q['logMc']), log_halo_formula=round(np.log10(mf), 3), log_halo_standard=round(np.log10(me), 3),
                         **{'e_' + k: round(float(q['Mass']) - np.log10(v), 4) for k, v in pred.items()}))
E = {k: np.array([x['e_' + k] for x in out_rows]) for k in ('formula', 'standard', 'MOND', 'stars')}; n = len(out_rows); isE = np.array([x['type'] == 'E' for x in out_rows])
rms = lambda e: float(np.sqrt(np.mean(e ** 2))); rng = np.random.default_rng(20261201); idx = rng.integers(0, n, (4000, n))
def ci(a, b): d = np.sqrt((E[a][idx] ** 2).mean(1)) - np.sqrt((E[b][idx] ** 2).mean(1)); return np.percentile(d, [2.5, 97.5]).round(4).tolist()
res = dict(n=n, n_E=int(isE.sum()), rms={k: round(rms(v), 4) for k, v in E.items()}, mean={k: round(float(v.mean()), 4) for k, v in E.items()},
           rms_about_mean={k: round(float(v.std()), 4) for k, v in E.items()}, rms_E_only={k: round(rms(v[isE]), 4) for k, v in E.items()},
           formula_minus_standard=dict(diff=round(rms(E['formula']) - rms(E['standard']), 4), ci95=ci('formula', 'standard')),
           formula_minus_MOND=dict(diff=round(rms(E['formula']) - rms(E['MOND']), 4), ci95=ci('formula', 'MOND')),
           median_RE_over_Re=round(float(np.median([x['RE_kpc'] / x['Re_kpc'] for x in out_rows])), 2), median_log_halo=dict(formula=float(np.median([x['log_halo_formula'] for x in out_rows])), standard=float(np.median([x['log_halo_standard'] for x in out_rows]))))
best = min(res['rms']['standard'], res['rms']['MOND'])
res['marks'] = {'1_matches_or_beats': bool(res['rms']['formula'] <= best + 0.004), '2_mean_within_0.10': bool(abs(res['mean']['formula']) <= 0.10), '3_rms_le_0.15': bool(res['rms']['formula'] <= 0.15)}
json.dump(dict(summary=res, lenses=out_rows), open(sys.argv[2], 'w'), indent=1); print(json.dumps(res, indent=1))
