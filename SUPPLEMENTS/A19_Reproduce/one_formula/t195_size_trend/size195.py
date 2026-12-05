"""SA73 T195 (PROTOCOL_T195.txt): slope of the residuals with log R_e at fixed log M* on the 118 new gas-poor dwarfs.
Usage: python3 -I size195.py <res182.json> <res183.json>"""
import sys, json
import numpy as np
R2 = json.load(open(sys.argv[1])); R3 = json.load(open(sys.argv[2]))
gal = R2['V_SMAKCED (T181, reproduced)']['galaxies'] + R2['A_UDG']['galaxies'] + R2['B_Fornax']['galaxies'] + R3['C_Coma']['galaxies']
names = [g['name'] for g in gal]; assert len(set(names)) == len(names) == 118
MODELS = {'formula': 'e_formula', "MOND's relation": 'e_MOND', 'standard halos': 'e_standard', 'SIDM 1 cm2/g': 'e_SIDM'}
def fit(sel, key, seed=20261204):
    X = np.column_stack([np.ones(len(sel)), np.log10([g['Re_kpc'] for g in sel]), [g['logMstar'] for g in sel]]); y = np.array([g[key] for g in sel])
    b = np.linalg.lstsq(X, y, rcond=None)[0]; rng = np.random.default_rng(seed); bs = []
    for _ in range(10000):
        i = rng.integers(0, len(sel), len(sel)); bs.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0])
    bs = np.array(bs); return dict(n=len(sel), slope_logRe=round(float(b[1]), 3), ci95_logRe=np.round(np.percentile(bs[:, 1], [2.5, 97.5]), 3).tolist(),
                                   slope_logMstar=round(float(b[2]), 3), ci95_logMstar=np.round(np.percentile(bs[:, 2], [2.5, 97.5]), 3).tolist())
out = {}
for lab, sel in (('all 118 (primary)', gal), ('103 compact (no UDGs)', [g for g in gal if g['sample'] != 'A_UDG'])):
    out[lab] = {m: fit(sel, k) for m, k in MODELS.items()}
    for m, v in out[lab].items(): print(lab, '|', m, json.dumps(v))
f = out['all 118 (primary)']['formula']; lo, hi = f['ci95_logRe']
out['mark'] = 'PATTERN EXTENDS' if (f['slope_logRe'] < 0 and hi < 0) else ('REVERSED' if (f['slope_logRe'] > 0 and lo > 0) else 'NOT SEEN')
print('mark:', out['mark']); json.dump(out, open('res195.json', 'w'), indent=1)
