"""SA73 T183 (PROTOCOL_T183.txt): forecast 9 on Coma cluster early-type dwarfs (Kourkchi et al. 2012a,b; stellar masses
from SDSS DR17 g - i by Taylor et al. 2011), and the compact dwarf early types pooled (T181 Virgo, T182 Fornax, Coma).
Usage (from dmfit/): PYTHONPATH=. python3 t183_f9_coma/score183.py <sdss183.json>"""
import sys, json, re, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s182', 't182_f9_more/score182.py'); P = importlib.util.module_from_spec(spec); sys.modules['s182'] = P; spec.loader.exec_module(P)
BLUE = {'3146', '3141', '3119', '2877', '2808', '2780', '2655', '2563'}   # Kourkchi et al. 2012a Table 9
DM = 35.00; LOGM_MAX = 9.7
def sample_C(sdss):
    rows = [r for r in json.load(open('t183_f9_coma/coma2_tables.json'))['table1']['rows'] if re.fullmatch(r'\d+', r[0])]
    out, log = [], dict(listed=len(rows), blue=0, no_sdss=0, above_mass_cut=0)
    for r in rows:
        gmp = r[0]
        if gmp in BLUE: log['blue'] += 1; continue
        c = sdss[gmp]['csv']
        if len(c) < 2: log['no_sdss'] += 1; continue
        h = c[0].split(','); v = dict(zip(h, c[1].split(',')))
        g0 = float(v['modelMag_g']) - float(v['extinction_g']); i0 = float(v['modelMag_i']) - float(v['extinction_i'])
        lm = 1.15 + 0.70 * (g0 - i0) - 0.4 * (i0 - DM)
        if lm > LOGM_MAX: log['above_mass_cut'] += 1; continue
        Re = P.nums(r[8])[0]; sig = P.nums(r[10])[0]
        out.append(P.row('GMP ' + gmp, Re, 10 ** lm, sig, 'C_Coma', dict(g_i=round(g0 - i0, 3), match_arcmin=round(float(v['distance']), 4))))
    return out, log
def others(E, info):
    f = E['formula']; n = len(f); idx = np.random.default_rng(20261204).integers(0, n, (20000, n)); res = {}
    for k in ('MOND (no external field)', 'standard halos'):
        o = E[k]; d = np.sqrt((f[idx] ** 2).mean(1)) - np.sqrt((o[idx] ** 2).mean(1))
        res['formula minus ' + k] = dict(diff=round(float(np.sqrt((f ** 2).mean()) - np.sqrt((o ** 2).mean())), 4), ci95=np.percentile(d, [2.5, 97.5]).round(4).tolist())
    res['fraction r inside r1'] = round(float(np.mean([4 / 3 * g['Re_kpc'] < g['r1_kpc'] for g in info])), 3)
    return res
if __name__ == '__main__':
    sdss = json.load(open(sys.argv[1])); C, log = sample_C(sdss); out = {'sample C selection': log}
    with Pool(8) as pool:
        parts = {}
        for key, rr in (('V_SMAKCED (T181)', P.sample_V()), ('A_UDG (T182)', P.sample_A()), ('B_Fornax (T182)', P.sample_B()), ('C_Coma', C)):
            E, info, fl = P.errors(rr, pool); parts[key] = (E, info, fl)
    out['C_Coma'] = dict(P.score(*parts['C_Coma']), **others(*parts['C_Coma'][:2]), galaxies=parts['C_Coma'][1])
    def pooled(keys):
        seen, Ep, ip, fp = set(), {m: [] for m in parts['C_Coma'][0]}, [], []
        for k in keys:
            E, info, fl = parts[k]
            for i, g in enumerate(info):
                if g['name'] in seen: continue
                seen.add(g['name']); ip.append(g); fp.append(fl[i]); [Ep[m].append(E[m][i]) for m in Ep]
        Ep = {m: np.array(v) for m, v in Ep.items()}; return dict(P.score(Ep, ip, fp), **others(Ep, ip))
    out['SUMMARY 1 (primary): compact dwarf early types, Virgo + Fornax + Coma'] = pooled(['V_SMAKCED (T181)', 'B_Fornax (T182)', 'C_Coma'])
    out['SUMMARY 2: everything so far, Virgo + UDGs + Fornax + Coma'] = pooled(['V_SMAKCED (T181)', 'A_UDG (T182)', 'B_Fornax (T182)', 'C_Coma'])
    for k in ('V_SMAKCED (T181)', 'A_UDG (T182)', 'B_Fornax (T182)'):
        out[k + ' (reproduced)'] = dict(P.score(*parts[k]), **others(*parts[k][:2]))
    for k, v in out.items(): print(k, json.dumps({x: v[x] for x in v if x != 'galaxies'}))
    json.dump(out, open('t183_f9_coma/res183.json', 'w'), indent=1)
