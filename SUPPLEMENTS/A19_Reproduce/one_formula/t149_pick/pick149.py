"""SA73 T148: PROTOCOL_T148.txt. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t148_gasrich/rich148.py <out.json>"""
import sys, csv, json, numpy as np
import szc136 as Q
H, B, K, G43, T61 = Q.H, Q.B, Q.K, Q.G43, Q.T61
P = {'FC': 1.25, 'DM': -0.236}; ON = {'on': False}
def gate(th, ms, mp, re, thr): return (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - Q.qsw(th, ms, mp, re, thr))
Q.cfac = lambda th, ms, mp, re, thr: P['FC'] ** gate(th, ms, mp, re, thr)
_mass = G43.mass
def mass(th, ms, mp, re, z, thr):
    m = _mass(th, ms, mp, re, z, thr)
    return m * 10 ** (P['DM'] * gate(th, ms, mp, re, thr)) if ON['on'] else m
G43.mass = mass
_g, _e = Q.H.gpred, Q.H.esd
def gp(model, th, a):
    ON['on'] = model == Q.MODEL
    try: return _g(model, th, a)
    finally: ON['on'] = False
def es(model, th, st):
    ON['on'] = model == Q.MODEL
    try: return _e(model, th, st)
    finally: ON['on'] = False
H.gpred, H.esd = gp, es
sys.path.insert(0, str(H.PKG / 'code')); import A19_Lensing_v8 as L8
MB = [r for r in csv.DictReader(open(H.PKG / 'data/Lensing/mandelbaum2016_central_halos.csv')) if r['color'] == 'blue']
(p1, p0), (q1, q0) = H.pop_coeff(H.disks())
def pred(model, f, lm, z, mp_of):
    Q.set_state(f, model); th = np.array([f['lmt']]); ms = np.array([10 ** lm]); re = 10 ** (p0 + p1 * lm); mp = mp_of(ms, lm)
    ON['on'] = model == Q.MODEL; w = T61.gl(ms, mp, re, 0.); m = float((G43.mass(th, ms, mp, re, np.array([z]), 0.) * 10 ** (T61.U['t'] * w))[0]); ON['on'] = False
    c = float(K.c_dm14(m, z) * (Q.cfac(th, ms, mp, re, 0.)[0] if model == Q.MODEL else 1.)); return m, c
def blue(model, f):
    c2 = 0.; dev = []
    for r in MB:
        m, c = pred(model, f, float(r['logMs_eff_VAGC']), float(r['z_eff']), lambda ms, lm: ms + 1.33 * 10 ** (q0 + q1 * lm))
        d = L8.to_m200m(m, c, float(r['z_eff'])) - float(r['logM200m_hinv']); dev.append(round(d, 3)); c2 += (d / float(r['err_plus'] if d > 0 else r['err_minus'])) ** 2
    return round(c2, 2), dev
XL = [9.14, 9.44, 9.74, 10.07, 10.34, 10.65, 10.95, 11.20]; XG = [-0.242, -0.459, -0.748, -0.869, -1.175, -1.231, -1.475, -1.589]
def reyes(model, f):
    hf = .7 / .671; c2 = 0.; dev = []
    for lm, z, lr, er in [(9.792, 0.0555, 1.61, 0.13), (10.428, 0.0744, 1.36, 0.09), (10.814, 0.0762, 1.42, 0.13)]:
        L = np.log10(10 ** lm * hf ** 2); m, _ = pred(model, f, L, z, lambda ms, l: ms * (1 + 1.33 * 10 ** np.interp(l, XL, XG)))
        d = np.log10(m) - np.log10(10 ** (lm + lr) * hf); dev.append(round(float(d), 3)); c2 += (d / er) ** 2
    return round(float(c2), 2), dev

from scipy.optimize import least_squares
d0 = H.arr(H.disk_rows(H.disks()))
def gplain(p, a, fc):
    m = a['mp'] / H.FB + 10 ** p[0] * (a['ms'] / 1e10) ** p[1] * (a['re'] / 3) ** p[2]
    c = fc * 10 ** (.905 - .101 * np.log10(m * H.h / 1e12)); rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); x = a['r'] * c / rv
    return a['gb'] + H.G * (1 - H.FB) * m * H.ff(x) / H.ff(c) / a['r'] ** 2 * H.ACC
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); SS0 = Q.KS.setup(H.disks())
line = []
for fc in np.round(np.arange(1.0, 1.4001, .025), 3):
    o = least_squares(lambda p: d0['hw'] * np.log10(d0['go'] / gplain(p, d0, fc)) / .15, [11.75, .82, -.71], bounds=([9, -.5, -2.5], [14.5, 2, 1.5]), ftol=1e-10, xtol=1e-10)
    P['FC'], P['DM'] = float(fc), float(o.x[0] - 11.7481); Q.set_state(f0, Q.MODEL); ck = Q.KS.check(Q.MODEL, np.array([11.339]), SS0)
    line.append(dict(fc=float(fc), DM=round(P['DM'], 4), rms=round(float(np.sqrt(o.fun @ o.fun) * .15), 4), chi2_late=round(ck['colour']['chi2_late'] + ck['sersic']['chi2_late'], 2))); print(line[-1], flush=True)
best = min(line, key=lambda r: r['chi2_late']); P['FC'], P['DM'] = best['fc'], best['DM']; print('BEST', best, flush=True)
gs = H.disks(); folds = list(csv.DictReader(open(H.PKG / 'data/SPARC/A19_Disk_Folds.csv')))
maps = json.load(open(H.AST / 'T56_fold_maps.json'))['external_fold_maps']; cl = H.cluster_rows()
ext = {'dwarfs': H.arr(H.dwarf_rows()), 'ETG': H.arr(H.etg_rows()), 'MaNGA': H.arr([r for r in cl if r['kind'] == 'MaNGA_BCG']), 'CLASH': H.arr([r for r in cl if r['kind'] != 'MaNGA_BCG'])}
R = {'base': [], 'R': []}
for asg in sorted(maps):
    for fold in range(5):
        held = {r['galaxy'] for r in folds if r[asg] == str(fold)}; tr = [g for g in gs if g['name'] not in held]; te = [g for g in gs if g['name'] in held]
        dtr, dte = H.arr(H.disk_rows(tr)), H.arr(H.disk_rows(te)); etr, ete = {}, {}
        for p, a in ext.items():
            k = np.array([maps[asg][p][n] == fold for n in a['name']]); etr[p] = H.sub(a, ~k); ete[p] = H.sub(a, k)
        lens = H.Lens(tr, False); fb = T61.fit(Q.BASE, None, dtr, etr, lens, [0, 1, 2]); fb = dict(abc=fb['abc'], t=fb['t'], kappa=fb['kappa'], lmt=fb['th'][0], ks=0., p=[0., 0.])
        R['base'].append(Q.score(Q.BASE, fb, dte, ete, lens)); R['R'].append(Q.score(Q.MODEL, fb, dte, ete, lens))
res = {'line': line, 'best': best, 'held_out': {k: Q.summarize(v, 3) for k, v in R.items()}}
SS = SS0
for v, model in (('base', Q.BASE), ('R', Q.MODEL)):
    res.setdefault('blue_centrals', {})[v] = blue(model, f0); res.setdefault('reyes', {})[v] = reyes(model, f0)
    Q.set_state(f0, model); ON['on'] = False; res.setdefault('kids_split', {})[v] = Q.KS.check(model, np.array([11.339]), SS)['S_model']
b, F = res['held_out']['base'], res['held_out']['R']
res['marks'] = {'1': bool(F['disk'] <= 1.02 * b['disk']), '2': bool(F['dwarfs'] <= b['dwarfs'] + .01), '3': {p: bool(F[p] <= b[p] + .005) for p in ('ETG', 'MaNGA', 'CLASH_centre', 'CLASH_outer')},
    '4': bool(F['lensing'] <= b['lensing'] + 1.), '5': bool(res['blue_centrals']['R'][0] < res['blue_centrals']['base'][0]), '6': bool(abs(res['kids_split']['R'] - .185) < abs(res['kids_split']['base'] - .185)), '7': bool(res['reyes']['R'][0] <= 7.81)}
json.dump(res, open(sys.argv[1], 'w'), indent=1, default=float); print(json.dumps(res, indent=0, default=float))
