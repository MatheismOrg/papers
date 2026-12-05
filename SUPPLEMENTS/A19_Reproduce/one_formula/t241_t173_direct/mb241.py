"""SA73 T241 (PROTOCOL_T241.txt): T173's Mandelbaum et al. (2016) blue-central deviations (its mb_dev, re-entered without
the KiDS host profiles) at the direct-ladder steps. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t241_t173_direct/mb241.py"""
import sys, csv, json, numpy as np
import szc136 as Q
H, B, K, G43, T61 = Q.H, Q.B, Q.K, Q.G43, Q.T61
P = {'FC': 1.15, 'DM': -0.1495}; ON = {'on': False}
def gate(th, ms, mp, re, thr): return (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - Q.qsw(th, ms, mp, re, thr))
Q.cfac = lambda th, ms, mp, re, thr: P['FC'] ** gate(th, ms, mp, re, thr)
_mass = G43.mass
def mass(th, ms, mp, re, z, thr):
    m = _mass(th, ms, mp, re, z, thr)
    return m * 10 ** (P['DM'] * gate(th, ms, mp, re, thr)) if ON['on'] else m
G43.mass = mass
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.])
sys.path.insert(0, str(H.PKG / 'code')); import A19_Lensing_v8 as L8
MB = [r for r in csv.DictReader(open(H.PKG / 'data/Lensing/mandelbaum2016_central_halos.csv')) if r['color'] == 'blue']
(p1, p0), (q1, q0) = H.pop_coeff(H.disks()); thv = np.array([11.339])
def mb_dev(model, shift):
    out = []
    for r in MB:
        lm = float(r['logMs_eff_VAGC']) + shift; z = float(r['z_eff']); ms = np.array([10 ** lm]); re = np.array([10 ** (p0 + p1 * lm)])
        mp = ms + 1.33 * 10 ** (q0 + q1 * lm); Q.set_state(f0, model); ON['on'] = model == Q.MODEL
        w = T61.gl(ms, mp, re, 0.); m = float((G43.mass(thv, ms, mp, re, np.array([z]), 0.) * 10 ** (T61.U['t'] * w))[0]); ON['on'] = False
        c = float(K.c_dm14(m, z) * (Q.cfac(thv, ms, mp, re, 0.)[0] if model == Q.MODEL else 1.))
        out.append(round(float(L8.to_m200m(m, c, z) - float(r['logM200m_hinv'])), 3))
    return out
res = {'bins_logMs_VAGC': [float(r['logMs_eff_VAGC']) for r in MB]}
for lab, shift in (('VAGC as published (T173 reproduced)', 0.), ('T173 SPARC scale (+0.177, reproduced)', 0.177), ('direct, elpetro route (+0.062)', 0.062), ('direct, Sersic route (+0.068)', 0.068)):
    res[lab] = {}
    for nm, model in (('STASH', Q.BASE), ('STASH-2', Q.MODEL)):
        a = mb_dev(model, shift); res[lab][nm] = dict(dev=a, mean_3to10e10=round(float(np.mean(a[1:3])), 3), mean_all=round(float(np.mean(a)), 3))
    m = res[lab]['STASH']['mean_3to10e10']; res[lab]['forecast4_reading'] = 'as forecast' if 0.1 <= m <= 0.3 else ('larger than forecast' if m > 0.3 else 'smaller than forecast')
    print(lab, json.dumps(res[lab]))
json.dump(res, open('t241_t173_direct/res241.json', 'w'), indent=1)
