"""T173 step 2: SPARC 0.5 L[3.6] against NSA elliptical-Petrosian (and Sersic) masses at the SPARC distance.
Usage: python3 -I match173.py <dl173> <out.json>"""
import sys, os, csv, json, math, numpy as np
DL = sys.argv[1]
L = [l for l in open(os.path.join(DL, 'sparc_table1.tsv'), encoding='utf-8').read().splitlines() if l and not l.startswith('#')]
h = L[0].split('\t'); sp = [dict(zip(h, [x.strip() for x in r.split('\t')])) for r in L[3:]]
nsa = list(csv.DictReader(open(os.path.join(DL, 'nsa_near_sparc.csv'))))
bench = {d['name'] for d in json.load(open(os.path.join(DL, 'bench_disks.json')))}
C = 299792.458; rows = []
for r in sp:
    ra, de = float(r['_RA']), float(r['_DE']); best = None
    for n in nsa:
        sep = math.hypot((float(n['ra']) - ra) * math.cos(math.radians(de)), float(n['dec']) - de) * 3600
        if sep <= 30 and (best is None or sep < best[0]): best = (sep, n)
    if best is None: continue
    n = best[1]; D = float(r['Dist']); dh = float(n['zdist']) * C / 100
    if dh <= 0 or float(n['elpetro_mass']) <= 0: continue
    sc = (D / dh) ** 2; ms = 0.5 * float(r['L3.6']) * 1e9
    rows.append(dict(name=r['Name'], bench=r['Name'] in bench, sep=round(best[0], 1), D=D, quality=int(r['Qual']), log_sparc=round(math.log10(ms), 3),
                     log_nsa_elpetro=round(math.log10(float(n['elpetro_mass']) * sc), 3), log_nsa_sersic=round(math.log10(float(n['sersic_mass']) * sc), 3) if float(n['sersic_mass']) > 0 else None))
print('matched:', len(rows), 'benchmark disks among them:', sum(r['bench'] for r in rows))
rng = np.random.default_rng(20261204)
def summ(sel, key):
    d = np.array([r['log_sparc'] - r[key] for r in sel if r[key] is not None])
    if len(d) == 0: return None
    bs = [np.median(rng.choice(d, len(d))) for _ in range(2000)]
    return dict(n=len(d), median=round(float(np.median(d)), 3), ci68=np.percentile(bs, [16, 84]).round(3).tolist(), mean=round(float(d.mean()), 3), spread=round(float((np.percentile(d, 84) - np.percentile(d, 16)) / 2), 3))
res = {}
for lab, sel in (('all', rows), ('benchmark', [r for r in rows if r['bench']])):
    res[lab] = dict(elpetro=summ(sel, 'log_nsa_elpetro'), sersic=summ(sel, 'log_nsa_sersic'))
    by = []
    for lo, hi in ((7, 9), (9, 10), (10, 10.5), (10.5, 12)):
        g = [r for r in sel if lo <= r['log_sparc'] < hi]; by.append(dict(bin=[lo, hi], elpetro=summ(g, 'log_nsa_elpetro')))
    res[lab]['by_mass'] = by
json.dump(dict(summary=res, matches=rows), open(sys.argv[2], 'w'), indent=1); print(json.dumps(res, indent=1))
