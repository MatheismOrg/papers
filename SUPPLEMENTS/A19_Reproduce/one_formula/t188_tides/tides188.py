"""SA73 T188 (PROTOCOL_T188.txt): do the dwarfs nearer their host have lower central densities than predicted? Residuals
at 150 pc from T187 (H1 own times) and T185/T65 (G cusps) against log distance_host (LVDB). Usage (from dmfit/t65_history):
PYTHONPATH=..:. python3 ../t188_tides/tides188.py"""
import json, csv, io, contextlib
import numpy as np
from scipy.stats import spearmanr
with contextlib.redirect_stdout(io.StringIO()):
    import lib65 as L
H = L.H
lv = {r['key']: r for r in csv.DictReader(open(str(H.PKG / 'data/LVDB/dwarf_all.csv')))}
t187 = {p['name']: p for p in json.load(open('../t187_history_control/res187.json'))['densities (primary)']['per_dwarf']}
t185 = json.load(open('../t185_f10_m31/res185.json'))['galaxies']; d65 = json.load(open('res65_density.json'))['galaxies']
rows = []
for nm, key in L.DSPH.items(): rows.append(dict(name='Read: ' + nm, key=key, host='MW', eH1=t187['Read: ' + nm]['H1'], eG=d65[nm]['err']['G']))
for nm, v in t185.items(): rows.append(dict(name='T185: ' + nm, key=v['lvdb'], host='M31', eH1=t187['T185: ' + nm]['H1'], eG=v['err']['G']))
for r in rows: r['d_host_kpc'] = float(lv[r['key']]['distance_host'])
def test(sel, which, seed=20261204):
    x = np.log10([r['d_host_kpc'] for r in sel]); y = np.array([r[which] for r in sel]); rho = spearmanr(x, y)[0]
    rng = np.random.default_rng(seed); perm = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(10000)])
    return dict(n=len(sel), spearman=round(float(rho), 3), p_one_sided=round(float(np.mean(perm >= rho)), 4))
m31 = [r for r in rows if r['host'] == 'M31']; out = {'rows': rows}
for nm, sel in (('Andromeda 11 (primary)', m31), ('all 19', rows), ('Milky Way 8', [r for r in rows if r['host'] == 'MW'])):
    out[nm] = {w: test(sel, w) for w in ('eH1', 'eG')}; print(nm, json.dumps(out[nm]))
h = out['Andromeda 11 (primary)']['eH1']; out['mark'] = 'TIDAL SIGNAL' if (h['spearman'] > 0 and h['p_one_sided'] < 0.05) else 'NONE SEEN'
for r in rows: print('  %-16s %-3s d_host %6.1f  eH1 %+.2f  eG %+.2f' % (r['name'], r['host'], r['d_host_kpc'], r['eH1'], r['eG']))
print('mark:', out['mark']); json.dump(out, open('../t188_tides/res188.json', 'w'), indent=1)
