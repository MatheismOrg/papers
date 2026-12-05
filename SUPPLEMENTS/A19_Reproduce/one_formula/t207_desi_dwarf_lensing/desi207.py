"""SA73 T207 (PROTOCOL_T207.txt): dwarf halo masses from DESI/DES lensing (Treiber et al. 2025, Table 1) against the frozen
formula's halos (SPARC population relations for size and gas) and the Moster relation. Usage (from dmfit/):
PYTHONPATH=. python3 t207_desi_dwarf_lensing/desi207.py"""
import json, re, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T64 as M
H = M.H; B = M.B; T61 = M.M61; S = M.S
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); T61.U['t'], T61.U['k'] = .1501, .6229; TH = np.array([11.339])
gs = []
for line in open(str(H.PKG / 'data/SPARC/SPARC_Lelli2016c.mrt')):
    t = line.split()
    if len(t) < 18 or not re.match(r'^\d+$', t[1]): continue
    try: L36, Reff, MHI = float(t[7]), float(t[9]), float(t[13])
    except ValueError: continue
    gs.append(dict(Ms=0.5 * L36 * 1e9, Re=Reff, Mp=0.5 * L36 * 1e9 + 1.33 * MHI * 1e9))
coeff = H.pop_coeff(gs)
def pv(s):
    m = re.match(r'\s*(-?\d+\.?\d*)\s*(?:\^\{\+?(-?\d+\.?\d*)\}_\{-?(\d+\.?\d*)\}|_\{-?(\d+\.?\d*)\}\^\{\+?(-?\d+\.?\d*)\})?', s)
    v = float(m.group(1)); up = m.group(2) or m.group(5); dn = m.group(3) or m.group(4); return v, (float(up) if up else np.nan), (float(dn) if dn else np.nan)
rows = json.load(open('t207_desi_dwarf_lensing/treiber_tables.json'))['table1']['rows'][2:]
bins = []
for r in rows:
    for lab, k in (('DESI', 1), ('DES', 5)):
        if '\\dots' in r[k + 1] or '...' in r[k + 1]: continue
        lm, _, _ = pv(r[k + 1]); lh, up, dn = pv(r[k + 2]); bins.append(dict(sample=lab, bin=r[0], logMstar=lm, logMhalo=lh, err=0.5 * (up + dn)))
def stash(lm_sparc, z=0.1):
    ms = 10 ** lm_sparc; re_ = 10 ** np.polyval(coeff[0], lm_sparc); mhi = 10 ** np.polyval(coeff[1], lm_sparc)
    a1 = H.arr([dict(name='d', kind='disk', r=1., gb=1e-12, go=1e-12, ms=ms, mp=ms + 1.33 * mhi, re=re_, z=z)])
    return float(np.log10(np.atleast_1d(M.halo(TH, a1)[0])[0])), float(re_), float(np.log10(mhi))
def moster(lm, z=0.1):
    a1 = H.arr([dict(name='d', kind='disk', r=1., gb=1e-12, go=1e-12, ms=10 ** lm, mp=10 ** lm, re=3., z=z)])
    m = S.m_exp(a1['ms'], a1['z'], S.thresholds(a1)); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8); return float(np.log10(np.atleast_1d(m)[0]))
out = {'n_SPARC_for_relations': len(gs), 'LFLOOR': float(S.LFLOOR)}
for shift_lab, shift in (('primary (+0.14 dex to SPARC scale)', 0.14), ('check (no shift)', 0.0)):
    res = []
    for b in bins:
        ls, re_, lhi = stash(b['logMstar'] + shift); lmo = moster(b['logMstar'])
        res.append(dict(b, logM_stash=round(ls, 3), Re_kpc=round(re_, 2), logMHI=round(lhi, 2), logM_moster=round(lmo, 3), d_stash=round(b['logMhalo'] - ls, 3), d_moster=round(b['logMhalo'] - lmo, 3)))
    sc = {}
    for rec in ('stash', 'moster'):
        for lab, sel in (('all', res), ('DESI', [x for x in res if x['sample'] == 'DESI']), ('DES', [x for x in res if x['sample'] == 'DES'])):
            d = np.array([x['d_' + rec] for x in sel]); e = np.array([x['err'] for x in sel])
            sc[f'{rec} {lab}'] = dict(n=len(sel), mean_d=round(float(d.mean()), 3), chi2_per_bin=round(float(np.mean((d / e) ** 2)), 2))
        a = sc[f'{rec} all']; sc[f'{rec} mark'] = 'AGREES' if (abs(a['mean_d']) <= 0.20 and a['chi2_per_bin'] <= 2) else ('DISAGREES' if abs(a['mean_d']) > 0.30 else 'MIXED')
    out[shift_lab] = dict(scores=sc, bins=res); print(shift_lab, json.dumps(sc))
for b in out['primary (+0.14 dex to SPARC scale)']['bins']:
    print('  %-4s %-11s logM* %.2f obs %.2f +- %.2f | STASH %.2f (Re %.1f, logHI %.2f) d %+.2f | Moster %.2f d %+.2f' % (b['sample'], b['bin'][:11], b['logMstar'], b['logMhalo'], b['err'], b['logM_stash'], b['Re_kpc'], b['logMHI'], b['d_stash'], b['logM_moster'], b['d_moster']))
json.dump(out, open('t207_desi_dwarf_lensing/res207.json', 'w'), indent=1)
