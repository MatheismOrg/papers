"""SA73 T111 look after PROTOCOL_T107's result (NOT a test; chosen after seeing the loss to standard halos): how the
strong-lens error depends on the switch-over mass M_t, everything else frozen. Usage: PYTHONPATH=<dmfit> python3 look111.py <auger.tsv>"""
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
use = [r for r in rows if r['Mass'] and r['RE'] and r['logMc'] and r['logMs'] and r['sigma'] and re_arc(r)]
def dA(z, h0=0.7, om=0.3):
    zz = np.linspace(0, z, 2001); return np.trapezoid(1 / np.sqrt(om * (1 + zz) ** 3 + 1 - om), zz) * 299792.458 / (100 * h0) / (1 + z) * 1e3 * np.pi / 180 / 3600
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); r = np.logspace(-2, np.log10(3e4), 6000)
def cyl(Ms, R):
    k = r >= R; rr = np.concatenate([[R], r[k]]); mm = np.concatenate([[np.interp(R, r, Ms)], Ms[k]]); rm = np.sqrt(rr[1:] * rr[:-1])
    return mm[0] + np.sum(np.diff(mm) * (1 - np.sqrt(np.clip(1 - R ** 2 / rm ** 2, 0, 1))))
pre = []
for q in use:
    z = float(q['zlens']); re = re_arc(q) * dA(z); ms = 10 ** float(q['logMc']); mp = 10 ** float(q['logMs']) * 10 ** (0.38 * np.log10(float(q['sigma']) / 200) - 0.06)
    pre.append((z, re, float(q['RE']), ms, mp * r ** 2 / (r + re / 1.8153) ** 2, float(q['Mass'])))
out = {}
for lmt in (10.6, 10.8, 11.0, 11.1, 11.2, 11.31, 11.339, 11.41, 11.5):
    e = []
    for z, re, R, ms, Mb, obs in pre:
        m = float(M5.P.G.mass(np.array([lmt]), np.array([ms]), np.array([ms]), np.array([re]), np.array([z]), 0.)[0]); c = float(K.c_dm14(m, z)); rv = float((H.G * m / (100 * H.hz(z) ** 2)) ** (1 / 3))
        e.append(obs - np.log10(cyl(Mb + (1 - H.FB) * m * H.ff(np.minimum(r, rv) * c / rv) / H.ff(c), R)))
    e = np.array(e); out[str(lmt)] = dict(rms=round(float(np.sqrt(np.mean(e ** 2))), 4), mean=round(float(e.mean()), 4)); print(lmt, out[str(lmt)], flush=True)
out['median_logMstar_Chabrier'] = float(np.median([np.log10(p[3]) for p in pre]))
json.dump(out, open('t107_slacs/res111_look.json', 'w'), indent=1); print(out['median_logMstar_Chabrier'])
