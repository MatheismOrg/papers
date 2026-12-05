"""SA73 T189 (PROTOCOL_T189.txt): the history test of T187 with other teams' densities (Hayashi et al. 2020, classical
dwarfs) and more dwarfs (Hayashi et al. 2023, ultra-faint dwarfs), and on the extended set. Usage (from dmfit/t65_history):
PYTHONPATH=..:. python3 ../t189_density_more/dens189.py"""
import json, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import lib65 as L
H = L.H; TU = 13.8; R150 = np.array([0.15])
fit = json.load(open('res65_alldata_fit.json')); TK = (fit['t'], fit['kappa'])
sfh = json.load(open('sfh65_inputs.json')); read = sfh['read2019']; wz = sfh['weisz2015']
t185 = json.load(open('../t185_f10_m31/res185.json'))['galaxies']; hy = json.load(open('../t189_density_more/dens189_inputs.json'))
d = H.arr(H.dwarf_rows()); names75 = set(d['name'])
def row(key): k = d['name'] == key; assert k.sum() == 1, key; return {kk: np.asarray(v)[k] for kk, v in d.items()}
def dens_err(a, obs, tsf): return float(np.log10(obs / L.reading(a, R150, 'H1', tsf=tsf, tk=TK)[1][0]))
rmsf = lambda e: float(np.sqrt(np.mean(np.square(e))))
def analyse(items, label, seed=20261204):
    n = len(items); ts = np.array([max(t, 0.05) for _, _, _, t in items])
    M = np.array([[dens_err(a, obs, tj) for tj in ts] for _, a, obs, _ in items]); own = np.diag(M)
    full = np.array([dens_err(a, obs, TU) for _, a, obs, _ in items]); med_t = float(np.median(ts)); med = np.array([dens_err(a, obs, med_t) for _, a, obs, _ in items])
    G = np.array([dens_err(a, obs, 1e-6) for _, a, obs, _ in items]); rng = np.random.default_rng(seed)
    perm = np.array([rmsf(M[np.arange(n), rng.permutation(n)]) for _ in range(2000)])
    o = dict(n=n, rms=dict(H1=round(rmsf(own), 4), C_full=round(rmsf(full), 4), C_med=round(rmsf(med), 4), cusps_G=round(rmsf(G), 4)), median_t_SF=round(med_t, 2),
             mean=dict(H1=round(float(own.mean()), 3), C_full=round(float(full.mean()), 3), C_med=round(float(med.mean()), 3), cusps_G=round(float(G.mean()), 3)),
             PERM=dict(median_rms=round(float(np.median(perm)), 4), p_at_or_below_H1=round(float(np.mean(perm <= rmsf(own) + 1e-12)), 4)),
             per_dwarf=[dict(name=nm, t_SF=round(float(t), 2), obs=float('%.3g' % obs), H1=round(float(e1), 3), C_full=round(float(e2), 3), C_med=round(float(e3), 3), G=round(float(e4), 3))
                        for (nm, _, obs, t), e1, e2, e3, e4 in zip(items, own, full, med, G)])
    print(label, json.dumps({k: v for k, v in o.items() if k != 'per_dwarf'}), flush=True); return o
HZ = {'Draco': 'Draco', 'Ursa Minor': 'UMi', 'Carina': 'Carina', 'Sextans': 'Sextans', 'Leo I': 'Leo I', 'Leo II': 'Leo II', 'Sculptor': 'Sculptor', 'Fornax': 'Fornax'}
partA = [('H20: ' + nm, row(L.DSPH[rn]), hy['hayashi2020'][nm]['parsed'][0] * 1e7, TU - read[rn]['t_trunc']) for nm, rn in HZ.items()]
UFD = {'Antlia 2': 'antlia_2', 'Bo \\ddot{\\mathrm{o}} tes I': 'bootes_1', 'Canes Venatici I': 'canes_venatici_1', 'Canes Venatici II': 'canes_venatici_2', 'Coma Berenices': 'coma_berenices_1',
       'Crater 2': 'crater_2', 'Eridanus II': 'eridanus_2', 'Reticulum II': 'reticulum_2', 'Segue 1': 'segue_1', 'Ursa Major I': 'ursa_major_1', 'Ursa Major II': 'ursa_major_2', 'Willman 1': 'willman_1',
       'Grus 2': 'grus_2', 'Segue 2': 'segue_2', 'Tucana 3': 'tucana_3', 'Leo T': 'leo_t'}
WZK = {v: k for k, v in L.WEISZ.items()}; partB, sel = [], []
for nm, v in hy['hayashi2023'].items():
    key = UFD.get(nm); why = None
    if not v['bold']: why = 'not bold'
    elif key is None or key not in names75: why = 'not among the 75'
    elif key == 'leo_t': why = 'gas-rich'
    else:
        a = row(key)
        if float(a['re'][0]) < 0.1: why = 'R_e %.3f kpc below 0.1' % float(a['re'][0])
    if why: sel.append((nm, why)); continue
    tsf = TU - 10 ** wz[WZK[key]]['tau90'] / 1e9 if key in WZK else 1.0
    partB.append(('H23: ' + nm.replace('Bo \\ddot{\\mathrm{o}} tes', 'Bootes'), a, 10 ** v['parsed'][0], tsf))
print('Part B kept:', [p[0] for p in partB]); print('left out:', sel)
out = {'Part A, Hayashi 2020 on the classical eight': analyse(partA, 'A'), 'Part B, ultra-faint dwarfs': analyse(partB, 'B')}
ext = [('Read: ' + nm, row(key), read[nm]['rho150'] * 1e8, TU - read[nm]['t_trunc']) for nm, key in L.DSPH.items()]
ext += [('T185: ' + nm, row(v['lvdb']), v['rho150_obs'], v['t_SF']) for nm, v in t185.items()] + partB
out['EXTENDED (primary)'] = analyse(ext, 'EXTENDED'); o = out['EXTENDED (primary)']
h, f, m, p = o['rms']['H1'], o['rms']['C_full'], o['rms']['C_med'], o['PERM']['p_at_or_below_H1']
out['mark'] = 'HISTORY HOLDS' if (f - h >= 0.02 and m - h >= 0.02 and p < 0.05) else 'NOT SHOWN ON THE EXTENDED SET'; out['part_B_left_out'] = sel
print('mark:', out['mark']); json.dump(out, open('../t189_density_more/res189.json', 'w'), indent=1)
