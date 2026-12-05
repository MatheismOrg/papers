"""SA73 T216 (PROTOCOL_T216.txt): the frozen STASH-2 candidate on T61's outside check (d), Iorio et al.'s eight dwarf
irregulars outside SPARC, every point; STASH and MOND alongside. Usage (from dmfit/):
PYTHONPATH=.:t59_outside python3 t216_stash2_iorio/iorio216.py t59_outside"""
import sys, os, json
import numpy as np
import harness_T61 as M
import compare46 as C
import model59 as L
H = M.H; B = M.B; T59 = sys.argv[1]; G43 = M.G43
ABC = np.array([11.7481, .8178, -.7119]); th = np.array([11.339]); TK = (0.1501, 0.6229); KL, KR = 1.172, 1.424
DM, FC = -0.1495, 1.15                  # FREEZE_STASH2.txt
gal = json.load(open(os.path.join(T59, 'lt59_inputs.json')))
def rows(names, cut):                   # outside61.py's rows(), unchanged
    out = []
    for nm in names:
        g = gal[nm]
        if g['f36'] is None or g['inc'] < 30: continue
        R = np.array(g['R']); V = np.array(g['Vc']); eV = np.array(g['eVc'])
        Ms = 0.5 * L.l36(g['f36'][0], g['D']) / KL; Re = 1.678 * g['read']['Rstar'] * g['D'] / g['read']['D'] / KR
        vg2, mhi, mcut = L.gas(R, g['Sd'], 'exp'); vb2 = vg2 + L.stars_v2(R, Ms, Re / 1.678)
        k = (R > 0) & (V > 0) & (eV / np.where(V > 0, V, 1) <= cut) & (vb2 > 0); Mp = Ms + 1.33 * mhi
        out += [dict(name=nm, kind='disk', r=a, gb=b, go=c, ms=Ms, mp=Mp, re=Re, z=0.) for a, b, c in zip(R[k], vb2[k] / R[k] * H.ACC, V[k] ** 2 / R[k] * H.ACC)]
    return H.arr(out)
_mass = G43.mass; ON = {'on': False}
def gate(ms, mp, re, thr):
    q = np.where(np.asarray(thr) > 0, 1., G43.Z.switch('MOG', th, ms, mp, re)); return (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - q)
def mass2(t_, ms, mp, re, z, thr):
    m = _mass(t_, ms, mp, re, z, thr); return m * 10 ** (DM * gate(ms, mp, re, thr)) if ON['on'] else m
G43.mass = mass2
def g_stash2(a):
    a2 = dict(a); thr = M.S.thresholds(a); gt = gate(a['ms'], a['mp'], a['re'], thr); a2['fac'] = FC ** np.broadcast_to(gt, np.shape(a['ms']))
    ON['on'] = True
    try: return H.gpred('MOGF0IESBC', th, a2), gt
    finally: ON['on'] = False
rng = np.random.default_rng(2160)
def score(a, lab):
    B.FROZEN['abc'] = ABC; M.U['t'], M.U['k'] = TK
    g2, gt = g_stash2(a)
    e = dict(STASH=np.log10(a['go'] / H.gpred('MOGF0IESBC', th, a)), STASH2=np.log10(a['go'] / g2), MOND=np.log10(a['go'] / C.g_mond(a)))
    un, gi = np.unique(a['name'], return_inverse=True); ct = np.bincount(gi); f = {m: np.bincount(gi, v ** 2) / ct for m, v in e.items()}; idx = rng.integers(0, len(un), (10000, len(un)))
    o = dict(galaxies=len(un), points=int(len(gi)), gate_min=round(float(np.min(gt)), 4), **{m: round(float(np.sqrt(v.mean())), 4) for m, v in f.items()},
             mean=dict(**{m: round(float(np.mean(v)), 3) for m, v in e.items()}), per_galaxy={n: {m: round(float(np.sqrt(f[m][i])), 4) for m in f} for i, n in enumerate(un)})
    dd = np.sqrt(f['STASH2'][idx].mean(1)) - np.sqrt(f['STASH'][idx].mean(1)); r95 = np.percentile(dd, [2.5, 97.5])
    o['STASH2_minus_STASH'] = dict(diff=round(float(np.sqrt(f['STASH2'].mean()) - np.sqrt(f['STASH'].mean())), 4), boot95=np.round(r95, 4).tolist(), n_lower=int(np.sum(f['STASH2'] < f['STASH'])), n_higher=int(np.sum(f['STASH2'] > f['STASH'])))
    o['mark'] = 'STASH-2 better' if r95[1] < 0 else ('STASH-2 worse' if r95[0] > 0 else 'tied')
    print(lab, json.dumps({k: v for k, v in o.items() if k != 'per_galaxy'}), flush=True); return o
test = [n for n, g in gal.items() if g['sparc'] is None]; shared = [n for n, g in gal.items() if g['sparc'] is not None]
out = dict(frozen=dict(t=TK[0], kappa=TK[1], DM=DM, FC=FC))
out['d_iorio_outside_all_points (primary)'] = score(rows(test, 9.), '(d) Iorio outside, every point')
out['look: iorio_outside_benchmark_cut'] = score(rows(test, .1), 'look: Iorio outside, 10 percent cut')
out['look: iorio_shared_all_points'] = score(rows(shared, 9.), 'look: Iorio shared with SPARC, every point')
json.dump(out, open('t216_stash2_iorio/res216.json', 'w'), indent=1)
