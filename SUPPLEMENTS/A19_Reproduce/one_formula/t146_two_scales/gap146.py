"""SA73 T146. Usage (from dmfit/): PYTHONPATH=. python3 t146_two_scales/gap146.py"""
import json, io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T61 as T61, kids_split as KS
H, B, G43 = T61.H, T61.B, T61.G43
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); T61.U['t'], T61.U['k'] = .1501, .6229; th = np.array([11.339]); MODEL = 'MOGF0IESBC'
gs = H.disks(); SS = KS.setup(gs); k = SS['k']; _mass = G43.mass; SC = {'s': 0.}
G43.mass = lambda *a, **kw: _mass(*a, **kw) * 10 ** SC['s']
def chi(prof, which, lab, off):
    C = SS['C'][lab]; c = C[off:off + 15, off:off + 15][np.ix_(k, k)]; ci = np.linalg.inv(c); d = SS['D'][prof]
    grid = np.round(np.arange(-1, 1.0001, .005), 3); out = []
    for s in grid:
        SC['s'] = s; e = H.esd(MODEL, th, SS['st'][which]); r = (d - e)[k]; out.append(float(r @ ci @ r))
    SC['s'] = 0.; out = np.array(out); i = int(np.argmin(out)); ok = grid[out <= out[i] + 1]
    return dict(s=float(grid[i]), lo=float(ok.min()), hi=float(ok.max()), chi2_min=round(float(out[i]), 2), chi2_at_0=round(float(out[np.argmin(abs(grid))]), 2), n=int(k.sum()))
res = {'kids_late_mean_logM': None}
res['blue_colour'] = chi('blue', 'late', 'colour', 0); res['disc_sersic'] = chi('disc', 'late', 'sersic', 0)
res['red_colour'] = chi('red', 'early', 'colour', 15); res['bulge_sersic'] = chi('bulge', 'early', 'sersic', 15)
st = SS['st']['late']; res['kids_late_mean_logM'] = round(float(np.log10(np.sum(st.w[:, None] * st.ms) / np.sum(st.w[:, None]))), 3) if np.ndim(st.ms) > 1 else round(float(np.log10(np.mean(st.ms))), 3)
r126 = json.load(open('t126_reyes/res126.json')); r144 = json.load(open('t144_fc_heldout/res144.json'))
import csv
MB = [r for r in csv.DictReader(open(H.PKG / 'data/Lensing/mandelbaum2016_central_halos.csv')) if r['color'] == 'blue']
xm = [float(r['logMs_eff_VAGC']) for r in MB]; dm = r144['blue_centrals']['base'][1]
xr = [b['logMstar'] for b in r126['bins']]; dr = [b['dev_formula'] for b in r126['bins']]
L = res['kids_late_mean_logM']
res['sdss_measured_over_STASH'] = dict(mandelbaum_blue=round(-float(np.interp(L, xm, dm)), 3), reyes=round(-float(np.interp(L, xr, dr)), 3))
print(json.dumps(res, indent=1)); json.dump(res, open('t146_two_scales/res146.json', 'w'), indent=1)
