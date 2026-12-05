"""SA73 T187 (PROTOCOL_T187.txt): does the history of star formation matter, or would a core in every gas-free dwarf do as
well? The history recipe's form with each dwarf's own t_SF (H1), with t_SF = 13.8 Gyr for all (C_full), with the set's
median for all (C_med), and with t_SF permuted among the dwarfs (PERM, 2,000 permutations). Usage (from dmfit/t65_history):
PYTHONPATH=..:. python3 ../t187_history_control/control187.py"""
import json, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import lib65 as L
H = L.H; TU = 13.8; R150 = np.array([0.15])
fit = json.load(open('res65_alldata_fit.json')); TK = (fit['t'], fit['kappa'])
read = json.load(open('sfh65_inputs.json'))['read2019']; t185 = json.load(open('../t185_f10_m31/res185.json'))['galaxies']
t186 = json.load(open('../t186_history_dwarfs/res186.json'))['galaxies']; d = H.arr(H.dwarf_rows())
def row(key): k = d['name'] == key; assert k.sum() == 1, key; return {kk: np.asarray(v)[k] for kk, v in d.items()}
dens = []   # (name, a, obs, own t_SF)
for nm, key in L.DSPH.items(): dens.append(('Read: ' + nm, row(key), read[nm]['rho150'] * 1e8, TU - read[nm]['t_trunc']))
for nm, v in t185.items(): dens.append(('T185: ' + nm, row(v['lvdb']), v['rho150_obs'], v['t_SF']))
pts = [(key, row(key), float(row(key)['go'][0]), v['t_SF']) for key, v in t186.items()]
def dens_err(a, obs, tsf): return float(np.log10(obs / L.reading(a, R150, 'H1', tsf=tsf, tk=TK)[1][0]))
def pt_err(a, go, tsf):
    r = a['r']; g = float((a['gb'] + H.G * L.reading(a, r, 'H1', tsf=tsf, tk=TK)[0] / r ** 2 * H.ACC)[0]); return float(np.log10(go / g))
def analyse(items, fn, label, seed=20261204):
    n = len(items); ts = np.array([max(t, 0.05) for _, _, _, t in items])
    M = np.array([[fn(a, obs, tj) for tj in ts] for _, a, obs, _ in items])          # M[i, j]: dwarf i with dwarf j's time
    rms = lambda e: float(np.sqrt(np.mean(np.square(e))))
    own = np.diag(M); full = np.array([fn(a, obs, TU) for _, a, obs, _ in items]); med_t = float(np.median(ts)); med = np.array([fn(a, obs, med_t) for _, a, obs, _ in items])
    G = np.array([fn(a, obs, 1e-6) for _, a, obs, _ in items])                          # t_SF -> 0: no core, the formula's cusp
    rng = np.random.default_rng(seed); perm = np.array([rms(M[np.arange(n), rng.permutation(n)]) for _ in range(2000)])
    o = dict(n=n, rms=dict(H1=round(rms(own), 4), C_full=round(rms(full), 4), C_med=round(rms(med), 4), cusp_t0=round(rms(G), 4)), median_t_SF=round(med_t, 2),
             mean=dict(H1=round(float(own.mean()), 3), C_full=round(float(full.mean()), 3), C_med=round(float(med.mean()), 3), cusp_t0=round(float(G.mean()), 3)),
             PERM=dict(median_rms=round(float(np.median(perm)), 4), p_at_or_below_H1=round(float(np.mean(perm <= rms(own) + 1e-12)), 4), range95=np.round(np.percentile(perm, [2.5, 97.5]), 4).tolist()),
             per_dwarf=[dict(name=nm, t_SF=round(float(t), 2), H1=round(float(e1), 3), C_full=round(float(e2), 3), C_med=round(float(e3), 3)) for (nm, _, _, t), e1, e2, e3 in zip(items, own, full, med)])
    print(label, json.dumps({k: v for k, v in o.items() if k != 'per_dwarf'}), flush=True); return o
out = {'densities (primary)': analyse(dens, dens_err, 'densities'), 'points': analyse(pts, pt_err, 'points')}
o = out['densities (primary)']; h, f, m, p = o['rms']['H1'], o['rms']['C_full'], o['rms']['C_med'], o['PERM']['p_at_or_below_H1']
out['mark'] = 'HISTORY MATTERS' if (f - h >= 0.02 and m - h >= 0.02 and p < 0.05) else 'A CORE IS NEEDED BUT HISTORY IS NOT SHOWN'
print('mark:', out['mark']); json.dump(out, open('../t187_history_control/res187.json', 'w'), indent=1)
