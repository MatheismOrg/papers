"""SA73 T233 (PROTOCOL_T233.txt, a look): forecast 9's cusps-against-cores comparison by the spectral resolution of the
dispersion sources. Usage (from dmfit/): PYTHONPATH=. python3 t233_f9_resolution/res233.py"""
import sys, json, re, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s225', 't225_f9_more/score225.py'); S5 = importlib.util.module_from_spec(spec); sys.modules['s225'] = S5; spec.loader.exec_module(S5)
S, Q, P = S5.S, S5.Q, S5.P
T3 = {r[0]: r[3] for r in json.load(open('t233_f9_resolution/smakced_t23.json'))['table3']['rows'][4:]}   # galaxy -> spectroscopy telescope
SIG_SMAKCED = {'INT': 45., 'WHT': 44., 'VLT': 69.}
def norm(n): n = n.replace(' ', ''); return 'VCC' + n[3:].lstrip('0') if n.startswith('VCC') else n
def sig_inst(meta):
    s, n = meta['sample'], meta['name']
    if s == 'V_SMAKCED': return SIG_SMAKCED[T3[n]]
    if s == 'B_Fornax': return 26.7
    if s == 'C_Coma': return 25.
    if s == 'D_Penny': return 15.8 if n.startswith('VCC') else 23.7
    if s in ('E_Geha', 'E_Geha_swap'): return 23.
    if s == 'E_Perseus': return 15.8
    raise ValueError(s)
def boot(f, s):
    n = len(f); idx = np.random.default_rng(20261204).integers(0, n, (20000, n))
    d = np.sqrt((f[idx] ** 2).mean(1)) - np.sqrt((s[idx] ** 2).mean(1)); lo, hi = np.percentile(d, [2.5, 97.5])
    dd = float(np.sqrt((f ** 2).mean()) - np.sqrt((s ** 2).mean()))
    return dict(n=int(n), rms_formula=round(float(np.sqrt((f ** 2).mean())), 4), rms_sidm=round(float(np.sqrt((s ** 2).mean())), 4),
                mean_formula=round(float(f.mean()), 3), mean_sidm=round(float(s.mean()), 3), formula_minus_SIDM=round(dd, 4),
                ci95=[round(float(lo), 4), round(float(hi), 4)], marks='holds' if (dd < 0 and hi < 0) else ('fails' if dd > 0 else 'undecided'))
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); D, _ = S.sample_D(); E, _ = S5.sample_E()
    smakced_names = None
    with Pool(8) as pool:
        V = P.sample_V(); smakced_names = {norm(m['name']): m['name'] for _, m in V}
        parts = [P.errors(rr, pool) for rr in (V, P.sample_B(), C, D, E)]
        swap = []
        for n, r in S5.t1.items():
            if n in S5.NEW_GEHA or norm(n) not in smakced_names: continue
            mv = S5.num(r[5]); sig = S5.num(r[8]); re_kpc = float(re.search(r'\((\d+\.?\d*)\)', S5.t3[n][4]).group(1)); ms = 2.0 * 10 ** (-0.4 * (mv - 4.83))
            if np.log10(ms) > Q.LOGM_MAX: continue
            swap.append(P.row(n, re_kpc, ms, sig, 'E_Geha_swap', dict(M_V0=mv, replaces=smakced_names[norm(n)])))
        Esw, Isw, Fsw = P.errors(swap, pool) if swap else ({}, [], [])
    seen, ef, es, meta = set(), [], [], []
    for Ed, info, fl in parts:
        for i, g in enumerate(info):
            if g['name'] in seen: continue
            seen.add(g['name']); ef.append(Ed['formula'][i]); es.append(Ed['SIDM 1 cm2/g'][i]); meta.append(g)
    ef, es = np.array(ef), np.array(es); smp = np.array([g['sample'] for g in meta]); sig = np.array([g['sigma'] for g in meta]); sin = np.array([sig_inst(g) for g in meta])
    out = dict(n_pool=len(ef), by_sample={k: int((smp == k).sum()) for k in sorted(set(smp))})
    out['all 128 (reproduces T225)'] = boot(ef, es)
    keep = smp != 'V_SMAKCED'; out['PRIMARY: without SMAKCED'] = boot(ef[keep], es[keep])
    k1 = sig >= sin; out['check 1: dispersion at least the instrumental dispersion'] = dict(boot(ef[k1], es[k1]), dropped={k: int(((smp == k) & ~k1).sum()) for k in sorted(set(smp))})
    k2 = smp == 'V_SMAKCED'; out['check 2: SMAKCED alone'] = boot(ef[k2], es[k2])
    if swap:
        f3 = np.concatenate([ef[keep], Esw['formula']]); s3 = np.concatenate([es[keep], Esw['SIDM 1 cm2/g']])
        out['check 3: without SMAKCED plus Geha values for the SMAKCED galaxies Geha measured'] = dict(boot(f3, s3), swapped=[dict(name=g['name'], replaces=g['replaces'], sigma_geha=g['sigma'],
            sigma_smakced=float(next(m['sigma'] for m in meta if m['name'] == g['replaces'])), e_formula=round(float(Esw['formula'][i]), 3), e_sidm=round(float(Esw['SIDM 1 cm2/g'][i]), 3)) for i, g in enumerate(Isw)])
    out['per_sample'] = {k: boot(ef[smp == k], es[smp == k]) for k in sorted(set(smp)) if (smp == k).sum() >= 3}
    out['sigma_over_sigma_inst_median'] = {k: round(float(np.median(sig[smp == k] / sin[smp == k])), 2) for k in sorted(set(smp))}
    for k, v in out.items(): print(k, json.dumps(v)[:900], flush=True)
    json.dump(out, open('t233_f9_resolution/res233.json', 'w'), indent=1)
