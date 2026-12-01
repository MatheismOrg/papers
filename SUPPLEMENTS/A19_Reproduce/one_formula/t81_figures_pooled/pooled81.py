"""SA73 T81: one pooled number for the title's "beats". compare62_boot.py's definitions unchanged; each of the 310 systems
weighs equally (a CLASH cluster's center and 100 to 600 kpc errors are averaged); paired bootstrap of systems, 4000 draws.
A summary computed after the results were known, under no protocol. -> res81_pooled.json"""
import json, numpy as np, io, contextlib
H = __import__('harness_T15_hashed'); gs = H.disks()
def pops(etg_rows, cluster_rows):
    cl = cluster_rows()
    return {'disk': H.arr(H.disk_rows(gs)), 'dwarfs': H.arr(H.dwarf_rows()), 'ETG': H.arr(etg_rows()),
            'MaNGA': H.arr([r for r in cl if r['kind'] == 'MaNGA_BCG']), 'CLASH_centre': H.arr([r for r in cl if r['kind'] == 'CLASH_centre']),
            'CLASH_outer': H.arr([r for r in cl if r['kind'] == 'CLASH_outer'])}
RAW = pops(H.etg_rows, H.cluster_rows)
with contextlib.redirect_stdout(io.StringIO()): import compare46 as C
IMF = C.IMF
best = {'MOND': {'disk': RAW, 'dwarfs': RAW, 'ETG': IMF, 'MaNGA': IMF, 'CLASH_centre': RAW, 'CLASH_outer': RAW},
        'LCDM': {'disk': RAW, 'dwarfs': RAW, 'ETG': IMF, 'MaNGA': IMF, 'CLASH_centre': IMF, 'CLASH_outer': IMF}}
gf = {'MOND': C.g_mond, 'LCDM': C.g_lcdm}
recs = json.load(open('res61_MOGF0IESBC_primary.json'))['records']
P = ['disk', 'dwarfs', 'ETG', 'MaNGA', 'CLASH_centre', 'CLASH_outer']; per = {}
for p in P:
    pooled = {}
    for r in recs:
        for h, v in r['losses'][p].items(): pooled.setdefault(h, []).append(v)
    for h in sorted(pooled):
        e = {'formula': float(np.mean(pooled[h]))}
        for m in ('MOND', 'LCDM'):
            a = best[m][p][p]; er = np.log10(a['go'] / gf[m](a)); e[m] = float(np.mean(er[a['name'] == h] ** 2))
        per.setdefault(('CLASH' if p.startswith('CLASH') else p, h), []).append(e)
keys = sorted(per); M = {m: np.array([np.mean([e[m] for e in per[k]]) for k in keys]) for m in ('formula', 'MOND', 'LCDM')}
n = len(keys); rng = np.random.default_rng(20261201); idx = rng.integers(0, n, (4000, n)); out = {'systems': n}
for m in ('formula', 'MOND', 'LCDM'): out[m] = round(float(np.sqrt(M[m].mean())), 4)
for m in ('MOND', 'LCDM'):
    d = np.sqrt(M['formula'][idx].mean(1)) - np.sqrt(M[m][idx].mean(1))
    out[f'formula_minus_{m}'] = round(out['formula'] - out[m], 4); out[f'ci95_{m}'] = [round(float(x), 4) for x in np.percentile(d, [2.5, 97.5])]
    out[f'systems_formula_lower_than_{m}'] = int((M['formula'] < M[m]).sum())
print(json.dumps(out)); json.dump(out, open('res81_pooled.json', 'w'), indent=1)
