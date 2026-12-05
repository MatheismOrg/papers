"""SA73 T193 (PROTOCOL_T193.txt): the paper's second MOND answer for dwarfs outside the MW and M31 systems (isolated
deep-MOND sigma, A19_Combined_v4) on T182-T183's new dwarfs. Reads res183.json (per-galaxy errors and inputs).
Usage: python3 -I mond193.py <res183.json> <res182.json>"""
import sys, json
import numpy as np
G = 4.30091e-6; ACC = 3.24078e-14; A0 = 1.21e-10
R183 = json.load(open(sys.argv[1])); R182 = json.load(open(sys.argv[2]))
gal = {}
for k in ('V_SMAKCED (T181)', 'B_Fornax (T182)', 'C_Coma'):
    src = R183[k]['galaxies'] if 'galaxies' in R183.get(k, {}) else None
    if src is None: src = R182['V_SMAKCED (T181, reproduced)']['galaxies'] if k.startswith('V') else R182['B_Fornax']['galaxies']
    for g in src: gal[g['name']] = dict(g, set='compact')
for g in R182['A_UDG']['galaxies']: gal[g['name']] = dict(g, set='UDG')
def iso_err(g):
    ms = 10 ** g['logMstar']; r = 4 / 3 * g['Re_kpc']; s4 = 4 / 81 * G * ms * A0 / ACC; giso = 3 * np.sqrt(s4) / r * ACC
    gobs = 3 * g['sigma'] ** 2 / r * ACC; return float(np.log10(gobs / giso))
rows = [dict(name=n, set=g['set'], f=g['e_formula'], rar=g['e_MOND'], iso=iso_err(g)) for n, g in gal.items()]
def sc(sel):
    f = np.array([r['f'] for r in sel]); idx = np.random.default_rng(20261204).integers(0, len(sel), (20000, len(sel))); out = dict(n=len(sel))
    for k in ('rar', 'iso'):
        o = np.array([r[k] for r in sel]); d = np.sqrt((f[idx] ** 2).mean(1)) - np.sqrt((o[idx] ** 2).mean(1))
        out['rms_' + k] = round(float(np.sqrt(np.mean(o ** 2))), 4); out['mean_' + k] = round(float(o.mean()), 3)
        out['formula_minus_' + k] = dict(diff=round(float(np.sqrt(np.mean(f ** 2)) - np.sqrt(np.mean(o ** 2))), 4), ci95=np.round(np.percentile(d, [2.5, 97.5]), 4).tolist())
    out['rms_formula'] = round(float(np.sqrt(np.mean(f ** 2))), 4); return out
res = {'compact 103': sc([r for r in rows if r['set'] == 'compact']), 'UDG 15': sc([r for r in rows if r['set'] == 'UDG']), 'all 118': sc(rows)}
for k, v in res.items(): print(k, json.dumps(v))
json.dump(dict(res, rows=rows), open('res193.json', 'w'), indent=1)
