"""SA73 T200 (PROTOCOL_T200.txt): the Milky Way's rotation curve from the final formula and McMillan's (2017) baryons,
against Eilers et al. (2019) and Ou, Eilers and Frebel (2023). Baryons as dmfit/diag_milkyway.py.
Usage (from dmfit/): PYTHONPATH=. python3 t200_milkyway/mw200.py"""
import json, re, io, contextlib
import numpy as np
from scipy.special import ellipk
from scipy.optimize import brentq
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T64 as M
H = M.H; B = M.B; T61 = M.M61; K = H.K
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); T61.U['t'], T61.U['k'] = .1501, .6229; TH = np.array([11.339])
G = 4.30091e-6
def disc_v2(R, sig0, rd, rm, z0, rmax=60., n=6000):
    a = np.linspace(1e-3, rmax, n); da = a[1] - a[0]; sig = sig0 * 1e6 * np.exp(-rm / a - a / rd); m = 2 * np.pi * a * sig * da
    def phi(r):
        k2 = 4 * a * r / ((r + a) ** 2 + z0 ** 2); return np.sum(-2 * G * m / np.pi * ellipk(k2) / np.sqrt((r + a) ** 2 + z0 ** 2))
    h = 1e-3; return np.array([r * (phi(r + h) - phi(r - h)) / (2 * h) for r in R])
DISCS = {'thin': (896., 2.50, 0., .3), 'thick': (183., 3.02, 0., .9), 'HI': (53.1, 7., 4., .085), 'H2': (2180., 1.5, 12., .045)}
a_ = np.linspace(1e-3, 60, 6000); MGAS = sum(2 * np.pi * np.sum(a_ * p[0] * 1e6 * np.exp(-p[2] / a_ - a_ / p[1])) * (a_[1] - a_[0]) for k, p in DISCS.items() if k in ('HI', 'H2'))
MSTAR = 5.43e10; MP = MSTAR + MGAS; RE = 5.75
def curves():
    e = np.loadtxt('t200_milkyway/eilers2019_table1.txt'); out = {'Eilers 2019': (e[:, 0], e[:, 1])}
    rows = json.load(open('t200_milkyway/ou23_tables.json'))['table1']['rows']; R, V = [], []
    for r in rows:
        try: R.append(float(r[0])); V.append(float(re.match(r'\s*(-?\d+\.?\d*)', r[1]).group(1)))
        except (ValueError, AttributeError, IndexError): continue
    out['Ou 2023'] = (np.array(R), np.array(V)); return out
def model(R):
    v2b = G * 9.23e9 / R + sum(disc_v2(R, *p) for p in DISCS.values()); gb = v2b / R * H.ACC
    a = H.arr([dict(name='MW', kind='disk', r=float(r), gb=float(g), go=float(g), ms=MSTAR, mp=MP, re=RE, z=0.) for r, g in zip(R, gb)])
    return gb, H.gpred('MOGF0IESBC', TH, a), a
def nfw_match(R, gb, gobs):
    def g_of(lm):
        m = 10 ** lm; c = K.c_dm14(m, 0.); rv = (H.G * m / (100 * H.hz(0.) ** 2)) ** (1 / 3); return gb + H.G * (1 - H.FB) * m * H.ff(R * c / rv) / H.ff(c) / R ** 2 * H.ACC
    return 10 ** brentq(lambda lm: np.mean(np.log10(gobs / g_of(lm))), 10.0, 13.5)
out = {'gas mass': float(MGAS), 'M_p': float(MP)}
for lab, (R, V) in curves().items():
    gb, gm, a = model(R); go = V ** 2 / R * H.ACC; vm = np.sqrt(gm / H.ACC * R)
    m, c, rv = (float(np.atleast_1d(x)[0]) for x in M.halo(TH, {k: np.asarray(v)[:1] for k, v in a.items()}))
    res = dict(n=len(R), R_range=[float(R.min()), float(R.max())], formula_halo_logM=round(np.log10(m), 3), c=round(c, 2))
    for part, k in (('inside 15 kpc', R <= 15), ('beyond 15 kpc', R > 15), ('all', R > 0)):
        if k.sum() == 0: continue
        res[part] = dict(n=int(k.sum()), mean_vmodel_over_vobs=round(float(np.mean(vm[k] / V[k])), 3), rms_log_g=round(float(np.sqrt(np.mean(np.log10(go[k] / gm[k]) ** 2))), 3),
                         mean_log_g=round(float(np.mean(np.log10(go[k] / gm[k]))), 3))
    k = R > 15
    if k.sum() > 2: res['NFW mass matching beyond 15 kpc'] = '%.3e' % nfw_match(R[k], gb[k], go[k])
    res['per_point'] = [dict(R=float(r), v_obs=float(v), v_model=round(float(x), 1)) for r, v, x in zip(R, V, vm)]
    out[lab] = res; print(lab, json.dumps({x: y for x, y in res.items() if x != 'per_point'}))
json.dump(out, open('t200_milkyway/res200.json', 'w'), indent=1)
