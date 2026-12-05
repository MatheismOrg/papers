"""SA73 T182 look (made after the results, not in PROTOCOL_T182): the formula against MOND's relation (no external field)
and standard halos on the same galaxies, paired bootstrap of the rms difference (20,000 draws, seed 20261204).
Reads res182.json. Usage: python3 -I look182_others.py"""
import json, numpy as np
R = json.load(open('res182.json')); out = {}
sets = {k: R[k]['galaxies'] for k in ('V_SMAKCED (T181, reproduced)', 'A_UDG', 'B_Fornax')}
seen, pooled = set(), []
for k, gs in sets.items():
    for g in gs:
        if g['name'] not in seen: seen.add(g['name']); pooled.append(g)
sets['pooled'] = pooled; sets['pooled without A (UDGs)'] = [g for g in pooled if g['sample'] != 'A_UDG']
rms = lambda e: np.sqrt((e ** 2).mean(-1))
for k, gs in sets.items():
    f = np.array([g['e_formula'] for g in gs]); n = len(f); idx = np.random.default_rng(20261204).integers(0, n, (20000, n)); out[k] = {'n': n}
    for other in ('MOND', 'standard', 'SIDM'):
        o = np.array([g['e_' + other] for g in gs]); d = rms(f[idx]) - rms(o[idx])
        out[k]['formula minus ' + other] = dict(diff=round(float(rms(f) - rms(o)), 4), ci95=np.percentile(d, [2.5, 97.5]).round(4).tolist())
    print(k, json.dumps(out[k]))
json.dump(out, open('look182_others.json', 'w'), indent=1)
