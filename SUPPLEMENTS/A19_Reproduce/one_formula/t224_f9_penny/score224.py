"""SA73 T224 (PROTOCOL_T224.txt): forecast 9 extended with Penny et al. (2015) dwarf early types (NGC 1023 and NGC 1407
groups, Virgo), pooled with T183's 103 compact dwarfs. Usage (from dmfit/): PYTHONPATH=. python3 t224_f9_penny/score224.py"""
import sys, json, re, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s183', 't183_f9_coma/score183.py'); Q = importlib.util.module_from_spec(spec); sys.modules['s183'] = Q; spec.loader.exec_module(Q)
P = Q.P                                   # score182 module (row, errors, score, samples V and B)
T = json.load(open('t224_f9_penny/penny_tables.json'))
def first(s):
    s = s.replace('\u2212', '-'); m = re.match(r'\s*(-?\d+\.?\d*)', s); return float(m.group(1)) if m else None
def measured(s): return s.strip() not in ('\u2026', '...', '') and not s.strip().startswith('<')
t1 = {r[0]: r for r in T['table1']['rows'][2:]}; t3 = {r[0]: r for r in T['table3']['rows'][2:]}; t5 = {r[0]: r for r in T['table5']['rows'][2:]}
SMAKCED = {r[0] for r in json.load(open('t181_f9_smakced/smakced_tables.json'))['table4']['rows'][3:]}
def vccnorm(n):
    m = re.fullmatch(r'VCC\s*(\d+)', n); return 'VCC%04d' % int(m.group(1)) if m else n
CE = {'VCC 1199', 'VCC 1627'}
def sample_D(mass_col=5, sig='sigma0', drop_ce=False):
    out, log = [], dict(listed=len(t5), no_Re=[], no_dispersion=[], in_SMAKCED=[], above_mass_cut=[], compact_ellipticals_dropped=[])
    for name, r5 in t5.items():
        if name not in t1: log['no_Re'].append(name); continue
        if vccnorm(name) in SMAKCED: log['in_SMAKCED'].append(name); continue
        s = r5[2] if sig == 'sigma0' else t3.get(name, ['', '\u2026'])[1]
        if not measured(s): log['no_dispersion'].append(name); continue
        ms = first(r5[mass_col]) * 1e8
        if np.log10(ms) > Q.LOGM_MAX: log['above_mass_cut'].append(name); continue
        if drop_ce and name in CE: log['compact_ellipticals_dropped'].append(name); continue
        Re = first(t1[name][6]); out.append(P.row(name, Re, ms, first(s), 'D_Penny', dict(type=t1[name][2])))
    return out, log
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); out = {}
    variants = {'primary (sigma_0, M* 5 Gyr)': dict(), 'check M* 10 Gyr': dict(mass_col=4), 'check M* 3 Gyr': dict(mass_col=6),
                'check sigma_ap': dict(sig='sigma_ap'), 'check without the two compact ellipticals': dict(drop_ce=True)}
    with Pool(8) as pool:
        base = {k: P.errors(rr, pool) for k, rr in (('V', P.sample_V()), ('B', P.sample_B()), ('C', C))}
        for vname, kw in variants.items():
            D, log = sample_D(**kw); ED = P.errors(D, pool) if D else None
            def pooled(parts):
                seen, Ep, ip, fp = set(), None, [], []
                for E, info, fl in parts:
                    if Ep is None: Ep = {m: [] for m in E}
                    for i, g in enumerate(info):
                        if g['name'] in seen: continue
                        seen.add(g['name']); ip.append(g); fp.append(fl[i]); [Ep[m].append(E[m][i]) for m in Ep]
                Ep = {m: np.array(v) for m, v in Ep.items()}; return dict(P.score(Ep, ip, fp), **Q.others(Ep, ip))
            res = dict(selection=log, n_D=len(D))
            if D:
                res['D alone'] = dict(P.score(*ED), **Q.others(*ED[:2]), galaxies=ED[1])
                res['SUMMARY 1+ (103 + D)'] = pooled([base['V'], base['B'], base['C'], ED])
            out[vname] = res
            print(vname, json.dumps({k: (v if k in ('selection', 'n_D') else {x: v[x] for x in v if x != 'galaxies'}) for k, v in res.items()}), flush=True)
    out['SUMMARY 1 reproduced (103)'] = None
    json.dump(out, open('t224_f9_penny/res224.json', 'w'), indent=1)
