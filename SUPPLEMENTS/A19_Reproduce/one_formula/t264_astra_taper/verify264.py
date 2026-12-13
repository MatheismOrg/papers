"""SA73 T264: independent rebuild (own code; Astra's scripts not run) of the taper formula reported in SO73 T88:
M_new(r) = Y + (X - Y)(1 - t)^4 (1 + 4t), t = min(r / R200_new, 1); halo lighter by 0.25757 dex times the gas gate.
Part A: SPARC rotation curves, frozen coefficients, error averaged within galaxy. Part B: dwarf lensing halo masses.
Usage (from dmfit/): PYTHONPATH=. python3 t264_astra_taper/verify264.py"""
import json, types, io, contextlib
import numpy as np
import harness_T61 as M61, harness_T64 as M
M61.B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); M61.U['t'], M61.U['k'] = 0.1501, 0.6229
H = M61.H; K = H.K; G43 = M61.G43; th = np.array([11.339]); DROP = 0.25757
rows = []
for d in H.disks():
    for r_, go_, gb_ in zip(d['r'], d['gobs'], d['gbar']): rows.append(dict(name=d['name'], kind='disk', r=r_, gb=gb_, go=go_, ms=d['Ms'], mp=d['Mp'], re=d['Re'], z=0.))
a = H.arr(rows); un, gi = np.unique(a['name'], return_inverse=True)
def rms(e): return float(np.sqrt((np.bincount(gi, e ** 2) / np.bincount(gi)).mean()))
g0 = H.gpred('MOGF0IESBC', th, a); thr = M.S.thresholds(a)
q = np.where(np.asarray(thr) > 0, 1., G43.Z.switch('MOG', th, a['ms'], a['mp'], a['re'])); gate = (1 - np.clip(a['ms'] / a['mp'], 0, 1) ** 50) * (1 - q)
m, c, rv = (np.asarray(x, float) for x in M.halo(th, a)); w = M61.gl(a['ms'], a['mp'], a['re'], 0.); m = m * 10 ** (M61.U['t'] * w); rv = rv * (10 ** (M61.U['t'] * w)) ** (1 / 3)
def taper_ratio(drop):
    m2 = m * 10 ** (-drop * gate); c2 = c * K.c_dm14(m2, a['z']) / K.c_dm14(m, a['z']); rv2 = rv * (m2 / m) ** (1 / 3)
    yx = (m2 * H.ff(a['r'] * c2 / rv2) / H.ff(c2)) / (m * H.ff(a['r'] * c / rv) / H.ff(c)); t = np.minimum(a['r'] / rv2, 1.); wt = (1 - t) ** 4 * (1 + 4 * t)
    return yx + (1 - yx) * wt, yx, t
gdm = g0 - a['gb']; out = dict(n_galaxies=int(len(un)), n_points=int(len(gi)), gate_mean=round(float(gate.mean()), 3))
r_t, yx, t = taper_ratio(DROP)
out['SPARC'] = dict(STASH=round(rms(np.log10(a['go'] / g0)), 5), taper=round(rms(np.log10(a['go'] / (a['gb'] + gdm * r_t))), 5), uniform_lighter=round(rms(np.log10(a['go'] / (a['gb'] + gdm * yx))), 5),
                    median_t=round(float(np.median(t)), 3), max_t=round(float(t.max()), 3), median_change_in_dark_mass=round(float(np.median(r_t)), 4), min_ratio=round(float(r_t.min()), 4))
src7 = open('t207_desi_dwarf_lensing/desi207.py').read(); src7 = src7[:src7.index("out = {'n_SPARC_for_relations'")]
D = types.ModuleType('d207')
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src7, 't207_desi_dwarf_lensing/desi207.py', 'exec'), D.__dict__)
src12 = open('t212_stash2_desi/stash2_212.py').read(); src12 = src12[src12.index('M = D.M'):src12.index("out = {'DM'")]
N = dict(D=D, np=np); exec(compile(src12, 't212_stash2_desi/stash2_212.py', 'exec'), N); halos = N['halos']
res = []
for b in D.bins:
    l1, l2, g, w_ = halos(b['logMstar'] + 0.14); res.append(dict(sample=b['sample'], stash=l1 - b['logMhalo'], stash2=l2 - b['logMhalo'], gate=g, moster=D.moster(b['logMstar']) - b['logMhalo']))
des = [x for x in res if x['sample'] == 'DES']; desi = [x for x in res if x['sample'] == 'DESI']; fit = float(np.mean([x['stash'] for x in des]))
r_ = lambda v: round(float(np.sqrt(np.mean(np.square(v)))), 3)
out['lensing'] = dict(DES_fit_own=round(fit, 4), n_DES=len(des), n_DESI=len(desi))
for lab, sel in (('DES (calibration)', des), ('DESI', desi)):
    out['lensing'][lab] = dict(STASH=r_([x['stash'] for x in sel]), STASH2=r_([x['stash2'] for x in sel]), taper_own_fit=r_([x['stash'] - fit * x['gate'] for x in sel]), taper_astra_fit=r_([x['stash'] - DROP * x['gate'] for x in sel]), Moster=r_([x['moster'] for x in sel]))
print(json.dumps(out, indent=1)); json.dump(out, open('t264_astra_taper/res264.json', 'w'), indent=1)
