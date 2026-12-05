"""SA73 T208 (PROTOCOL_T208.txt): T207 corrected with the frozen formula's gas term 10^(t w) (harness_T61.gl, threshold 0),
as the paper's own lensing prediction (harness_T61.esd). Usage (from dmfit/): PYTHONPATH=. python3 t208_desi_gas_term/fix208.py"""
import json, importlib.util, io, contextlib, sys
import numpy as np
spec = importlib.util.spec_from_file_location('d207', 't207_desi_dwarf_lensing/desi207.py')
D = importlib.util.module_from_spec(spec); sys.modules['d207'] = D
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(D)          # rebuilds T207 exactly (bins, relations, frozen numbers); rewrites res207.json identically
M = D.M; H = D.H; T61 = D.T61; TH = D.TH
def stash_gas(lm_sparc, z=0.1):
    ms = 10 ** lm_sparc; re_ = 10 ** np.polyval(D.coeff[0], lm_sparc); mhi = 10 ** np.polyval(D.coeff[1], lm_sparc); mp = ms + 1.33 * mhi
    a1 = H.arr([dict(name='d', kind='disk', r=1., gb=1e-12, go=1e-12, ms=ms, mp=mp, re=re_, z=z)])
    m0 = float(np.atleast_1d(M.halo(TH, a1)[0])[0]); w = float(np.atleast_1d(T61.gl(a1['ms'], a1['mp'], a1['re'], 0.))[0])
    return float(np.log10(m0)), float(np.log10(m0) + T61.U['t'] * w), w, float(re_), float(np.log10(mhi))
out = {'t': T61.U['t'], 'k': T61.U['k'], 'abc': list(map(float, D.B.FROZEN['abc']))}
for shift_lab, shift in (('primary (+0.14 dex to SPARC scale)', 0.14), ('check (no shift)', 0.0)):
    res = []
    for b in D.bins:
        l0, l1, w, re_, lhi = stash_gas(b['logMstar'] + shift); lmo = D.moster(b['logMstar'])
        res.append(dict(b, w=round(w, 3), logM_T207=round(l0, 3), logM_T208=round(l1, 3), Re_kpc=round(re_, 2), logMHI=round(lhi, 2),
                        d_T207=round(b['logMhalo'] - l0, 3), d_T208=round(b['logMhalo'] - l1, 3), d_moster=round(b['logMhalo'] - lmo, 3)))
    sc = {}
    for rec in ('T207', 'T208', 'moster'):
        for lab, sel in (('all', res), ('DESI', [x for x in res if x['sample'] == 'DESI']), ('DES', [x for x in res if x['sample'] == 'DES'])):
            d = np.array([x['d_' + rec] for x in sel]); e = np.array([x['err'] for x in sel])
            sc[f'{rec} {lab}'] = dict(n=len(sel), mean_d=round(float(d.mean()), 3), chi2_per_bin=round(float(np.mean((d / e) ** 2)), 2))
        a = sc[f'{rec} all']; sc[f'{rec} mark'] = 'AGREES' if (abs(a['mean_d']) <= 0.20 and a['chi2_per_bin'] <= 2) else ('DISAGREES' if abs(a['mean_d']) > 0.30 else 'MIXED')
    out[shift_lab] = dict(scores=sc, bins=res); print(shift_lab); [print('  ', k, v) for k, v in sc.items()]
for b in out['primary (+0.14 dex to SPARC scale)']['bins']:
    print('  %-4s %-11s logM* %.2f obs %.2f +- %.2f | w %.3f | T207 %.2f d %+.2f | T208 %.2f d %+.2f | Moster d %+.2f' % (b['sample'], b['bin'][:11], b['logMstar'], b['logMhalo'], b['err'], b['w'], b['logM_T207'], b['d_T207'], b['logM_T208'], b['d_T208'], b['d_moster']))
json.dump(out, open('t208_desi_gas_term/res208.json', 'w'), indent=1)
