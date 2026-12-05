"""SA73 T240 (PROTOCOL_T240.txt): SPARC 0.5 L[3.6] against SAGA-recipe masses from SGA-2020 g, r curve-of-growth totals.
Usage (from dmfit/): PYTHONPATH=. python3 t240_sparc_saga/ladder240.py ../dl173/sparc_table1.tsv ../dl176/SGA-2020.fits"""
import sys, os, json, types, io, contextlib
import numpy as np
sys.path.insert(0, 't176_f6'); import fitsext as F
L = [l for l in open(sys.argv[1], encoding='utf-8').read().splitlines() if l and not l.startswith('#')]
h = L[0].split('\t'); sp = [dict(zip(h, [x.strip() for x in r.split('\t')])) for r in L[3:]]
E = F.read_ext(sys.argv[2], 'ELLIPSE', ['RA', 'DEC', 'D26', 'G_COG_PARAMS_MTOT', 'R_COG_PARAMS_MTOT', 'ELLIPSEBIT'])
T = F.read_ext(sys.argv[2], 'TRACTOR', ['MW_TRANSMISSION_G', 'MW_TRANSMISSION_R'])
ra, de = np.asarray(E['RA'], float), np.asarray(E['DEC'], float)
rows = []
for s in sp:
    try: r0, d0, D, L36, q = float(s['_RA']), float(s['_DE']), float(s['Dist']), float(s['L3.6']), int(s['Qual'])
    except (ValueError, KeyError): continue
    near = np.flatnonzero((np.abs(de - d0) < 0.01) & (np.abs((ra - r0) * np.cos(np.radians(d0))) < 0.01))
    if near.size == 0: continue
    sep = np.hypot((ra[near] - r0) * np.cos(np.radians(d0)), de[near] - d0) * 3600; k = near[np.argmin(sep)]
    if sep.min() > 30 or int(E['ELLIPSEBIT'][k]) != 0: continue
    g, r = float(E['G_COG_PARAMS_MTOT'][k]), float(E['R_COG_PARAMS_MTOT'][k]); tg, tr = float(T['MW_TRANSMISSION_G'][k]), float(T['MW_TRANSMISSION_R'][k])
    if not (np.isfinite(g) and np.isfinite(r) and g > 0 and r > 0 and tg > 0 and tr > 0) or L36 <= 0: continue
    g, r = g + 2.5 * np.log10(tg), r + 2.5 * np.log10(tr); Mr = r - 5 * np.log10(D * 1e5)
    ls = 1.254 + 1.098 * (g - r) - 0.4 * Mr; lsp = np.log10(0.5 * L36 * 1e9)
    rows.append(dict(name=s['Name'], qual=q, sep=round(float(sep.min()), 1), D=D, g_r=round(g - r, 3), Mr=round(Mr, 2), log_sparc=round(lsp, 3), log_saga=round(float(ls), 3), delta=round(float(lsp - ls), 3)))
rng = np.random.default_rng(20261205)
def med(d):
    d = np.asarray(d); b = [np.median(d[rng.integers(0, len(d), len(d))]) for _ in range(2000)]; lo, hi = np.percentile(b, [2.5, 97.5])
    return dict(n=int(len(d)), median=round(float(np.median(d)), 3), ci95=[round(float(lo), 3), round(float(hi), 3)], spread_16_84=[round(float(np.percentile(d, 16)), 3), round(float(np.percentile(d, 84)), 3)])
out = dict(n_sparc=len(sp), n_matched=len(rows))
out['all'] = med([r['delta'] for r in rows]); out['quality 1-2'] = med([r['delta'] for r in rows if r['qual'] <= 2])
out['below 10^9.5'] = med([r['delta'] for r in rows if r['log_sparc'] < 9.5]); out['above 10^9.5'] = med([r['delta'] for r in rows if r['log_sparc'] >= 9.5])
out['median_g_r'] = round(float(np.median([r['g_r'] for r in rows])), 3)
src7 = open('t207_desi_dwarf_lensing/desi207.py').read(); src7 = src7[:src7.index("out = {'n_SPARC_for_relations'")]
D7 = types.ModuleType('d207')
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src7, 't207_desi_dwarf_lensing/desi207.py', 'exec'), D7.__dict__)
src12 = open('t212_stash2_desi/stash2_212.py').read(); src12 = src12[src12.index('M = D.M'):src12.index("out = {'DM'")]
N = dict(D=D7, np=np); exec(compile(src12, 't212_stash2_desi/stash2_212.py', 'exec'), N); halos = N['halos']
step = out['all']['median']; res = []
for b in D7.bins:
    l1, l2, gg, w = halos(b['logMstar'] + step); lmo = D7.moster(b['logMstar']); res.append(dict(d_stash=b['logMhalo'] - l1, d_stash2=b['logMhalo'] - l2, d_moster=b['logMhalo'] - lmo, err=b['err']))
sc = {}
for rec in ('stash', 'stash2', 'moster'):
    d = np.array([x['d_' + rec] for x in res]); e = np.array([x['err'] for x in res]); mean, chi2 = float(d.mean()), float(np.mean((d / e) ** 2))
    sc[rec] = dict(mean_d=round(mean, 3), chi2_per_bin=round(chi2, 2), mark='AGREES' if (abs(mean) <= 0.20 and chi2 <= 2) else ('DISAGREES' if abs(mean) > 0.30 else 'MIXED'))
out['T212 at Delta (all)'] = dict(step=step, scores=sc)
print(json.dumps(out, indent=1)); json.dump(dict(summary=out, rows=rows), open('t240_sparc_saga/res240.json', 'w'), indent=1)
