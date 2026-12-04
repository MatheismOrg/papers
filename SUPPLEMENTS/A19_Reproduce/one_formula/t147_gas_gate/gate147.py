"""SA73 T147: PROTOCOL_T147.txt. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t144_fc_heldout/fc144.py <out.json>"""
import sys, csv, json, numpy as np
from scipy.optimize import least_squares
sys.argv = [sys.argv[0]] + sys.argv[1:]
import szc136 as Q
H, B, K, G43, T61 = Q.H, Q.B, Q.K, Q.G43, Q.T61
FC = 1.25
def cfac(th, ms, mp, re, thr): return FC ** ((1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - Q.qsw(th, ms, mp, re, thr)))
Q.cfac = cfac
def fit_rule(dtr, cfree):
    def g(p, a):
        m = a['mp'] / H.FB + 10 ** p[0] * (a['ms'] / 1e10) ** p[1] * (a['re'] / 3) ** p[2]
        c = FC * 10 ** (.905 - .101 * np.log10(m * H.h / 1e12)); rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); x = a['r'] * c / rv
        return a['gb'] + H.G * (1 - H.FB) * m * H.ff(x) / H.ff(c) / a['r'] ** 2 * H.ACC
    o = least_squares(lambda p: dtr['hw'] * np.log10(dtr['go'] / g(p, dtr)) / .15, [11.5, .83, -.73], bounds=([9, -.5, -2.5], [14.5, 2, 1.5]), ftol=1e-9, xtol=1e-9, gtol=1e-9)
    return list(o.x), 0., float(o.fun @ o.fun), []
Q.fit_rule = fit_rule
import sys as _s; _s.path.insert(0, str(H.PKG / 'code')); import A19_Lensing_v8 as L8
MB = [r for r in csv.DictReader(open(H.PKG / 'data/Lensing/mandelbaum2016_central_halos.csv')) if r['color'] == 'blue']
def blue_chi2(model, f):
    Q.set_state(f, model); (p1, p0), (q1, q0) = H.pop_coeff(H.disks()); th = np.array([f['lmt']]); c2 = 0.; dev = []
    for r in MB:
        lm, z = float(r['logMs_eff_VAGC']), float(r['z_eff']); ms = np.array([10 ** lm]); re = 10 ** (p0 + p1 * np.log10(ms)); mp = ms + 1.33 * 10 ** (q0 + q1 * np.log10(ms))
        w = T61.gl(ms, mp, re, 0.); m = float((G43.mass(th, ms, mp, re, np.array([z]), 0.) * 10 ** (T61.U['t'] * w))[0])
        c = float(K.c_dm14(m, z) * (cfac(th, ms, mp, re, 0.)[0] if model == Q.MODEL else 1.))
        d = L8.to_m200m(m, c, z) - float(r['logM200m_hinv']); dev.append(round(d, 3)); c2 += (d / float(r['err_plus'] if d > 0 else r['err_minus'])) ** 2
    return round(c2, 2), dev
gs = H.disks(); folds = list(csv.DictReader(open(H.PKG / 'data/SPARC/A19_Disk_Folds.csv')))
maps = json.load(open(H.AST / 'T56_fold_maps.json'))['external_fold_maps']; cl = H.cluster_rows()
ext = {'dwarfs': H.arr(H.dwarf_rows()), 'ETG': H.arr(H.etg_rows()), 'MaNGA': H.arr([r for r in cl if r['kind'] == 'MaNGA_BCG']), 'CLASH': H.arr([r for r in cl if r['kind'] != 'MaNGA_BCG'])}
R = {'base': [], 'F': []}; fits = {'base': [], 'F': []}
for asg in sorted(maps):
    for fold in range(5):
        held = {r['galaxy'] for r in folds if r[asg] == str(fold)}; tr = [g for g in gs if g['name'] not in held]; te = [g for g in gs if g['name'] in held]
        dtr, dte = H.arr(H.disk_rows(tr)), H.arr(H.disk_rows(te)); etr, ete = {}, {}
        for p, a in ext.items():
            k = np.array([maps[asg][p][n] == fold for n in a['name']]); etr[p] = H.sub(a, ~k); ete[p] = H.sub(a, k)
        lens = H.Lens(tr, False); fb = T61.fit(Q.BASE, None, dtr, etr, lens, [0, 1, 2]); fb = dict(abc=fb['abc'], t=fb['t'], kappa=fb['kappa'], lmt=fb['th'][0])
        R['base'].append(Q.score(Q.BASE, fb, dte, ete, lens)); fits['base'].append(fb)
        f = Q.fit_variant(dtr, tr, True); R['F'].append(Q.score(Q.MODEL, f, dte, ete, lens)); fits['F'].append(f)
        print(asg, fold, np.round(f['abc'], 3), flush=True)
res = {'held_out': {k: Q.summarize(v, 3) for k, v in R.items()}}
fall = {'base': dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339), 'F': Q.fit_variant(H.arr(H.disk_rows(gs)), gs, True)}
res['all_disk_fits'] = fall; SS = Q.KS.setup(gs)
for v in ('base', 'F'):
    model = Q.BASE if v == 'base' else Q.MODEL; res.setdefault('blue_centrals', {})[v] = blue_chi2(model, fall[v])
    Q.set_state(fall[v], model); res.setdefault('kids_split', {})[v] = Q.KS.check(model, np.array([fall[v]['lmt']]), SS)['S_model']
b, F = res['held_out']['base'], res['held_out']['F']
res['marks'] = {'1_disks_2pct': bool(F['disk'] <= 1.02 * b['disk']), '2_dwarfs_0.010': bool(F['dwarfs'] <= b['dwarfs'] + .01),
    '3_others_0.005': {p: bool(F[p] <= b[p] + .005) for p in ('ETG', 'MaNGA', 'CLASH_centre', 'CLASH_outer')}, '4_lensing_1.0': bool(F['lensing'] <= b['lensing'] + 1.),
    '5_blue_centrals_better': bool(res['blue_centrals']['F'][0] < res['blue_centrals']['base'][0]),
    '6_split_closer': bool(abs(res['kids_split']['F'] - 0.185) < abs(res['kids_split']['base'] - 0.185))}
res['partition_fits'] = fits; json.dump(res, open(sys.argv[1], 'w'), indent=1, default=float)
print(json.dumps({k: res[k] for k in ('held_out', 'blue_centrals', 'kids_split', 'marks')}, indent=1)); print({k: v for k, v in fall['F'].items() if k != 'p'})
