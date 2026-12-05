"""SA73 T212 (PROTOCOL_T212.txt): the frozen STASH-2 candidate (FREEZE_STASH2.txt) on the DESI and DES dwarf lensing
masses (Treiber et al. 2025, Table 1), beside STASH with its gas term (T208) and Moster. Usage (from dmfit/):
PYTHONPATH=. python3 t212_stash2_desi/stash2_212.py"""
import json, importlib.util, io, contextlib, sys
import numpy as np
spec = importlib.util.spec_from_file_location('d207', 't207_desi_dwarf_lensing/desi207.py')
D = importlib.util.module_from_spec(spec); sys.modules['d207'] = D
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(D)          # T207's frozen STASH, SPARC relations, Table 1 bins (rewrites res207.json identically)
M = D.M; H = D.H; T61 = D.T61; TH = D.TH; G43 = M.M61.G43
DM, FC = -0.1495, 1.15                  # FREEZE_STASH2.txt
def halos(lm_sparc, z=0.1):
    ms = 10 ** lm_sparc; re_ = 10 ** np.polyval(D.coeff[0], lm_sparc); mhi = 10 ** np.polyval(D.coeff[1], lm_sparc); mp = ms + 1.33 * mhi
    a1 = H.arr([dict(name='d', kind='disk', r=1., gb=1e-12, go=1e-12, ms=ms, mp=mp, re=re_, z=z)])
    thr = M.S.thresholds(a1); m0 = float(np.atleast_1d(G43.mass(TH, a1['ms'], a1['mp'], a1['re'], a1['z'], thr))[0])
    w = float(np.atleast_1d(T61.gl(a1['ms'], a1['mp'], a1['re'], 0.))[0])
    q = float(np.atleast_1d(np.where(np.asarray(thr) > 0, 1., G43.Z.switch('MOG', TH, a1['ms'], a1['mp'], a1['re'])))[0])
    g = (1 - min(ms / mp, 1.) ** 50) * (1 - q)
    l1 = np.log10(m0) + T61.U['t'] * w; l2 = l1 + DM * g
    return l1, l2, g, w
out = {'DM': DM, 'FC': FC}
for lab, shift in (('primary (+0.14 dex to SPARC scale)', 0.14), ('check (no shift)', 0.0)):
    res = []
    for b in D.bins:
        l1, l2, g, w = halos(b['logMstar'] + shift); lmo = D.moster(b['logMstar'])
        res.append(dict(b, gate=round(g, 4), w=round(w, 3), logM_stash=round(l1, 3), logM_stash2=round(l2, 3), d_stash=round(b['logMhalo'] - l1, 3), d_stash2=round(b['logMhalo'] - l2, 3), d_moster=round(b['logMhalo'] - lmo, 3)))
    sc = {}
    for rec in ('stash', 'stash2', 'moster'):
        for sl, sel in (('all', res), ('DESI', [x for x in res if x['sample'] == 'DESI']), ('DES', [x for x in res if x['sample'] == 'DES'])):
            d = np.array([x['d_' + rec] for x in sel]); e = np.array([x['err'] for x in sel])
            sc[f'{rec} {sl}'] = dict(n=len(sel), mean_d=round(float(d.mean()), 3), chi2_per_bin=round(float(np.mean((d / e) ** 2)), 2))
        a = sc[f'{rec} all']; sc[f'{rec} mark'] = 'AGREES' if (abs(a['mean_d']) <= 0.20 and a['chi2_per_bin'] <= 2) else ('DISAGREES' if abs(a['mean_d']) > 0.30 else 'MIXED')
    out[lab] = dict(scores=sc, bins=res); print(lab); [print('   ', k, v) for k, v in sc.items()]
for b in out['primary (+0.14 dex to SPARC scale)']['bins']:
    print('  %-4s %-11s logM* %.2f obs %.2f +- %.2f | gate %.3f | STASH d %+.2f | STASH-2 d %+.2f | Moster d %+.2f' % (b['sample'], b['bin'][:11], b['logMstar'], b['logMhalo'], b['err'], b['gate'], b['d_stash'], b['d_stash2'], b['d_moster']))
json.dump(out, open('t212_stash2_desi/res212.json', 'w'), indent=1)
