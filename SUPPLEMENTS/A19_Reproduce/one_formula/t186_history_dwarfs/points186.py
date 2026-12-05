"""SA73 T186 (PROTOCOL_T186.txt): the benchmark's dwarf points (one acceleration per galaxy at 4/3 R_e) under T65's readings
for 27 dwarfs with a star-formation time (T65's 20 with Weisz et al. 2015 times, T185's Andromeda times where given), and
the combined reading with the densities at 150 pc. Usage (from dmfit/t65_history):
PYTHONPATH=..:. python3 ../t186_history_dwarfs/points186.py"""
import json, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import lib65 as L
H = L.H; TU = 13.8; R150 = np.array([0.15])
wz = json.load(open('sfh65_inputs.json'))['weisz2015']; fit = json.load(open('res65_alldata_fit.json')); TK = (fit['t'], fit['kappa'])
sidm = {n: o for p, n, o in json.load(open('../t64_particles/res64_sidm_points.json')) if p == 'dwarfs'}
t185 = json.load(open('../t185_f10_m31/res185.json'))['galaxies']; t185_by_key = {v['lvdb']: (nm, v) for nm, v in t185.items()}
dens65 = json.load(open('res65_density.json'))['galaxies']
d = H.arr(H.dwarf_rows()); KINDS = ('G', 'H1', 'H2', 'P')
keys = {v: ('Weisz', k) for k, v in L.WEISZ.items()}
for key in t185_by_key: keys.setdefault(key, ('T185', t185_by_key[key][0]))
rows = {}
for key, (src, label) in keys.items():
    k = d['name'] == key; assert k.sum() == 1, key; a = {kk: np.asarray(v)[k] for kk, v in d.items()}; r = a['r']
    if key in t185_by_key: tsf = t185_by_key[key][1]['t_SF']; tsrc = 'T185'
    else: tsf = max(TU - 10 ** wz[label]['tau90'] / 1e9, 0.05); tsrc = 'Weisz 2015'
    g = {kk: float((a['gb'] + H.G * L.reading(a, r, kk, tsf=tsf, tk=TK)[0] / r ** 2 * H.ACC)[0]) for kk in ('G', 'H1', 'H2')}; go = float(a['go'][0])
    e = {kk: float(np.log10(go / g[kk])) for kk in g}; e['P'] = float(sidm[key]['by_s0']['1.0']['er'][0])
    m31 = key.startswith('andromeda') or key in ('lacerta_1', 'cassiopeia_3')
    rows[key] = dict(label=label, t_SF=round(float(tsf), 3), t_source=tsrc, andromeda=m31, err={kk: round(v, 4) for kk, v in e.items()})
    print('%-14s %-4s t_SF %5.2f (%s) | %s' % (key, 'M31' if m31 else '', tsf, tsrc, ' '.join('%s %+.3f' % (kk, e[kk]) for kk in KINDS)), flush=True)
def scores(names, seed=20261204):
    E = {kk: np.array([rows[n]['err'][kk] for n in names]) for kk in KINDS}; idx = np.random.default_rng(seed).integers(0, len(names), (10000, len(names)))
    o = dict(n=len(names), rms={kk: round(float(np.sqrt(np.mean(v ** 2))), 4) for kk, v in E.items()}, mean={kk: round(float(np.mean(v)), 4) for kk, v in E.items()})
    for kk in ('H1', 'H2', 'P'):
        dd = np.sqrt((E[kk][idx] ** 2).mean(1)) - np.sqrt((E['G'][idx] ** 2).mean(1))
        o[kk + '_minus_G'] = dict(diff=round(float(np.sqrt(np.mean(E[kk] ** 2)) - np.sqrt(np.mean(E['G'] ** 2))), 4), ci95=np.round(np.percentile(dd, [2.5, 97.5]), 4).tolist(),
                                  n_better=int(np.sum(np.abs(E[kk]) < np.abs(E['G']))), n_worse=int(np.sum(np.abs(E[kk]) > np.abs(E['G']))))
    return o
allk = list(rows); out = {'all 27 (primary)': scores(allk), 'Andromeda': scores([n for n in allk if rows[n]['andromeda']]), 'others': scores([n for n in allk if not rows[n]['andromeda']])}
for kk in ('H1', 'H2'):
    lo, hi = out['all 27 (primary)'][kk + '_minus_G']['ci95']
    out['mark_' + kk] = 'keeps' if hi < 0.03 else ('costs' if lo > 0 else 'undecided')
# combined reading: densities at 150 pc (Read's eight dSphs from T65, T185's eleven with H2 computed here) and the 27 points
dens = {}
for nm in ('UMi', 'Draco', 'Sculptor', 'Sextans', 'Leo I', 'Leo II', 'Carina', 'Fornax'):
    dens['Read: ' + nm] = {kk: dens65[nm]['err'][kk] for kk in KINDS}
for nm, v in t185.items():
    k = d['name'] == v['lvdb']; a = {kk: np.asarray(x)[k] for kk, x in d.items()}
    h2 = float(L.reading(a, R150, 'H2', tsf=v['t_SF'], tk=TK)[1][0]); e = dict(v['err']); e['H2'] = float(np.log10(v['rho150_obs'] / h2)); dens['T185: ' + nm] = {kk: e[kk] for kk in KINDS}
Ed = {kk: np.array([dens[n][kk] for n in dens]) for kk in KINDS}; Ep = {kk: np.array([rows[n]['err'][kk] for n in allk]) for kk in KINDS}
out['combined (reported, not marked)'] = {kk: dict(density_rms=round(float(np.sqrt(np.mean(Ed[kk] ** 2))), 3), density_mean=round(float(np.mean(Ed[kk])), 3),
                                                   points_rms=round(float(np.sqrt(np.mean(Ep[kk] ** 2))), 3), all_46_rms=round(float(np.sqrt(np.mean(np.concatenate([Ed[kk], Ep[kk]]) ** 2))), 3)) for kk in KINDS}
out['combined (reported, not marked)']['n_density'] = len(dens)
for k, v in out.items(): print(k, json.dumps(v))
json.dump(dict(out, galaxies=rows, densities=dens), open('../t186_history_dwarfs/res186.json', 'w'), indent=1)
