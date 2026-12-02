"""T96, after the test (not part of it): why only 34 of 102 brightest galaxies found a stellar mass, and two descriptive ratios.
Usage: python3 -I t96_after.py <data dir>"""
import sys, re, os, json
import numpy as np
DATA = sys.argv[1]
def read_tsv(name):
    t = open(os.path.join(DATA, name), 'rb').read().decode('utf-8', 'replace').split('\n')
    for i, l in enumerate(t):
        if l and not l.startswith('#') and i + 2 < len(t) and re.match(r'^[-\t ]+$', t[i + 2] or 'x'):
            names = l.split('\t'); return [dict(zip(names, [x.strip() for x in r.split('\t')])) for r in t[i + 3:] if r.strip() and not r.startswith('#')]
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return float('nan')
def xid(s): return int(re.search(r'(\d+)', s).group(1))
d1, d2, d3, d5 = read_tsv('xxl365gc.tsv'), read_tsv('xxlnbcg.tsv'), read_tsv('xxlngal.tsv'), read_tsv('umetsu2020_table2.tsv')
GC = {xid(r['XLSSC']): r for r in d1}; BCG = {xid(r['XLSSC']): r for r in d2}
gra = np.array([fl(r['RAJ2000']) for r in d3]); gde = np.array([fl(r['DEJ2000']) for r in d3]); gz = np.array([fl(r['z']) for r in d3]); gm = np.array([fl(r['Mass']) for r in d3])
out = dict(galaxies=len(gm), galaxies_with_mass=int(np.sum(np.isfinite(gm) & (gm > 0))), cases={}, zc=[])
seps = []; why = dict(no_galaxy_within_2=0, within_2_but_no_mass=0, within_2_mass_but_z_off=0, matched=0); flags = {}
for r in d5:
    k = xid(r['XLSSC'])
    if k not in GC or not fl(GC[k]['Mgas500kpc']) > 0 or k not in BCG: continue
    ra, de, zc = fl(BCG[k]['RAdegBCG']), fl(BCG[k]['DEdegBCG']), fl(GC[k]['z'])
    sep = np.hypot((gra - ra) * np.cos(np.radians(de)), gde - de) * 3600.; j = int(np.argmin(sep)); seps.append(float(sep[j]))
    near = sep <= 2.0; hasm = np.isfinite(gm) & (gm > 0); zok = np.abs(gz - zc) <= 0.02
    if not near.any(): c = 'no_galaxy_within_2'
    elif not (near & hasm).any(): c = 'within_2_but_no_mass'
    elif not (near & hasm & zok).any(): c = 'within_2_mass_but_z_off'
    else: c = 'matched'
    why[c] += 1; flags.setdefault((BCG[k]['flag'], c), 0); flags[(BCG[k]['flag'], c)] += 1; out['zc'].append((zc, c))
seps = np.array(seps); out['why'] = why; out['nearest_sep_percentiles'] = [round(float(v), 2) for v in np.percentile(seps, [10, 25, 50, 75, 90])]
out['nearest_within'] = {str(a): int(np.sum(seps <= a)) for a in (1, 2, 3, 5, 10)}
out['flag_by_case'] = {'%s/%s' % k: v for k, v in sorted(flags.items())}
z = np.array([a for a, _ in out['zc']]); m = np.array([c == 'matched' for _, c in out['zc']])
out['median_z_matched_unmatched'] = [round(float(np.median(z[m])), 3), round(float(np.median(z[~m])), 3)]; del out['zc']
print(json.dumps(out, indent=1))
