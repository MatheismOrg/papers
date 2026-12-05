"""SA73 T232 look added after the run (not in the plan): Rys et al. (2014) sigma_e against the dispersions forecast 9 used
for the same galaxies (SMAKCED in T181/T182, Geha et al. 2003 in T225), and the forecast-9 errors of those galaxies.
Usage (from dmfit/): python3 -I t232_rys_split/look232_sigma.py"""
import json, re
import numpy as np
def norm(n): n = n.replace(' ', ''); return 'VCC' + n[3:].lstrip('0') if n.startswith('VCC') else n
rys = {norm(r[0]): float(r[8]) for r in json.load(open('t232_rys_split/rys14_tables.json'))['table1']['rows'][3:]}
res = json.load(open('t232_rys_split/res232.json'))['primary (Virgo, (M/L)_pop as given)']
eb = {norm(k): v['formula'] for k, v in res['b_dispersion']['per_galaxy'].items()}
f9 = {}
def walk(x, src):
    if isinstance(x, dict):
        if 'name' in x and 'sigma' in x and 'e_formula' in x and norm(str(x['name'])) in rys:
            f9.setdefault(norm(x['name']), (src, x.get('sample'), float(x['sigma']), float(x['e_formula'])))
        for v in x.values(): walk(v, src)
    elif isinstance(x, list):
        for v in x: walk(v, src)
for f in ('t182_f9_more/res182.json', 't225_f9_more/res225.json'): walk(json.load(open(f)), f.split('/')[0])
rows = []
for n, (src, sample, sig, ef) in sorted(f9.items()):
    rows.append(dict(galaxy=n, forecast9_sample=sample, sigma_forecast9=sig, sigma_rys=rys[n], dlog_sigma2=round(2 * np.log10(rys[n] / sig), 3),
                     e_formula_forecast9=round(ef, 3), e_formula_rys_dispersion=eb.get(n)))
for r in rows: print(r)
d = np.array([r['dlog_sigma2'] for r in rows]); out = dict(n=len(rows), mean_dlog_sigma2=round(float(d.mean()), 3), median_dlog_sigma2=round(float(np.median(d)), 3),
    mean_e_forecast9=round(float(np.mean([r['e_formula_forecast9'] for r in rows])), 3), mean_e_rys=round(float(np.mean([r['e_formula_rys_dispersion'] for r in rows])), 3), rows=rows)
print(json.dumps({k: v for k, v in out.items() if k != 'rows'})); json.dump(out, open('t232_rys_split/look232_sigma.json', 'w'), indent=1)
