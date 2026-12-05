"""SA73 T190 (PROTOCOL_T190.txt): density residuals at 150 pc (T189) of Milky Way dwarfs against Gaia pericenters (Pace,
Erkal and Li 2022, Table 3). Usage (from dmfit/t190_pericenter): python3 -I peri190.py"""
import json, re
import numpy as np
from scipy.stats import spearmanr
P = {r[0]: r for r in json.load(open('pace_tables.json'))['table3']['rows'][2:]}
def v(s): return float(re.match(r'\s*(-?\d+\.?\d*)', s).group(1))
R = json.load(open('../t189_density_more/res189.json'))
ext = {p['name']: p for p in R['EXTENDED (primary)']['per_dwarf']}; ha = {p['name']: p for p in R['Part A, Hayashi 2020 on the classical eight']['per_dwarf']}
MAP = {'Read: UMi': 'UMi', 'Read: Draco': 'Dra', 'Read: Sculptor': 'Scl', 'Read: Sextans': 'Sxt', 'Read: Leo I': 'Leo I', 'Read: Leo II': 'Leo II', 'Read: Carina': 'Car', 'Read: Fornax': 'For',
       'H23: Antlia 2': 'Ant II', 'H23: Bootes I': 'Boo I', 'H23: Canes Venatici I': 'CVn I', 'H23: Crater 2': 'Cra II', 'H23: Eridanus II': 'Eri II', 'H23: Ursa Major I': 'UMa I'}
HMAP = {'Read: UMi': 'H20: Ursa Minor', 'Read: Draco': 'H20: Draco', 'Read: Sculptor': 'H20: Sculptor', 'Read: Sextans': 'H20: Sextans', 'Read: Leo I': 'H20: Leo I', 'Read: Leo II': 'H20: Leo II', 'Read: Carina': 'H20: Carina', 'Read: Fornax': 'H20: Fornax'}
rows = [dict(name=n, pace=p, rperi=v(P[p][1]), rperi_nL=v(P[p][5]), G=ext[n]['G'], H1=ext[n]['H1'], G_hay=(ha[HMAP[n]]['G'] if n in HMAP else ext[n]['G']), H1_hay=(ha[HMAP[n]]['H1'] if n in HMAP else ext[n]['H1'])) for n, p in MAP.items()]
def test(sel, res, peri, seed=20261204):
    x = np.log10([r[peri] for r in sel]); y = np.array([r[res] for r in sel]); rho = float(spearmanr(x, y)[0])
    rng = np.random.default_rng(seed); perm = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(10000)])
    return dict(n=len(sel), spearman=round(rho, 3), p_pos=round(float(np.mean(perm >= rho)), 4), p_neg=round(float(np.mean(perm <= rho)), 4))
out = {'rows': rows}; no2 = [r for r in rows if r['name'] not in ('H23: Antlia 2', 'H23: Crater 2')]
for lab, sel in (('all 14', rows), ('without Antlia 2 and Crater 2', no2)):
    out[lab] = {f'{res} vs {peri}': test(sel, res, peri) for res in ('G', 'H1', 'G_hay', 'H1_hay') for peri in ('rperi', 'rperi_nL')}
    for k, t in out[lab].items(): print(lab, '|', k, json.dumps(t))
pm = out['all 14']['G vs rperi']; out['mark'] = 'TIDAL SIGNAL' if (pm['spearman'] > 0 and pm['p_pos'] < 0.05) else ('OPPOSITE SIGNAL' if (pm['spearman'] < 0 and pm['p_neg'] < 0.05) else 'NONE')
for r in rows: print('  %-22s r_peri %6.1f (MW only %6.1f)  G %+.2f  H1 %+.2f  G_hay %+.2f' % (r['name'], r['rperi'], r['rperi_nL'], r['G'], r['H1'], r['G_hay']))
print('mark:', out['mark']); json.dump(out, open('res190.json', 'w'), indent=1)
