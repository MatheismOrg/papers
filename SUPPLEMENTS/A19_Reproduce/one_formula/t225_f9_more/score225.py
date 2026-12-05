"""SA73 T225 (PROTOCOL_T225.txt): forecast 9 confirmation: Geha et al. (2003) Virgo dwarfs not in SMAKCED and Penny et al.
(2014) Perseus dwarfs, pooled with T224's 115. Usage (from dmfit/): PYTHONPATH=. python3 t225_f9_more/score225.py"""
import sys, json, re, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s224', 't224_f9_penny/score224.py'); S = importlib.util.module_from_spec(spec); sys.modules['s224'] = S; spec.loader.exec_module(S)
Q, P = S.Q, S.P
G = json.load(open('t225_f9_more/geha_tables.json')); PP = json.load(open('t225_f9_more/penny14_tables.json'))
NEW_GEHA = ['VCC 452', 'VCC 745', 'VCC 1036', 'VCC 1073', 'VCC 1254', 'VCC 1308', 'VCC 1386', 'VCC 1488', 'VCC 1577', 'VCC 1876']
ROTATING = {'VCC 543', 'VCC 856', 'VCC 1036', 'VCC 1947'}
def key(n): return n.split('/')[0].strip()
def num(s): s = s.replace('\u2212', '-'); m = re.match(r'\s*\(?\s*(-?\d+\.?\d*)', s); return float(m.group(1)) if m else None
t1 = {key(r[0]): r for r in G['table1']['rows'] if r[0].startswith('VCC')}; t3 = {key(r[0]): r for r in G['table3']['rows'] if r[0].startswith('VCC')}
def sample_E(ml=2.0, drop_rot=False):
    out, log = [], dict(geha_new=len(NEW_GEHA), perseus_listed=0, perseus_no_dispersion=[], rotating_dropped=[], above_mass_cut=[])
    for n in NEW_GEHA:
        if drop_rot and n in ROTATING: log['rotating_dropped'].append(n); continue
        mv = num(t1[n][5]); sig = num(t1[n][8]); re_kpc = float(re.search(r'\((\d+\.?\d*)\)', t3[n][4]).group(1))
        ms = ml * 10 ** (-0.4 * (mv - 4.83))
        if np.log10(ms) > Q.LOGM_MAX: log['above_mass_cut'].append(n); continue
        out.append(P.row(n, re_kpc, ms, sig, 'E_Geha', dict(M_V0=mv)))
    for r in PP['table2']['rows'][2:]:
        log['perseus_listed'] += 1
        if not S.measured(r[6]): log['perseus_no_dispersion'].append(r[0]); continue
        m = re.match(r'\s*\(\s*(\d+\.?\d*).*?10\^\{(\d+)\}', r[8]); ms = float(m.group(1)) * 10 ** int(m.group(2))
        if np.log10(ms) > Q.LOGM_MAX: log['above_mass_cut'].append(r[0]); continue
        out.append(P.row(r[0], float(r[5]), ms, num(r[6]), 'E_Perseus', {}))
    return out, log
def pooled(parts):
    seen, Ep, ip, fp = set(), None, [], []
    for E, info, fl in parts:
        if Ep is None: Ep = {m: [] for m in E}
        for i, g in enumerate(info):
            if g['name'] in seen: continue
            seen.add(g['name']); ip.append(g); fp.append(fl[i]); [Ep[m].append(E[m][i]) for m in Ep]
    Ep = {m: np.array(v) for m, v in Ep.items()}; return dict(P.score(Ep, ip, fp), **Q.others(Ep, ip))
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); D, _ = S.sample_D(); out = {}
    with Pool(8) as pool:
        base = [P.errors(rr, pool) for rr in (P.sample_V(), P.sample_B(), C, D)]
        out['SUMMARY 1+ reproduced (115)'] = {k: v for k, v in pooled(base).items() if k != 'galaxies'}
        for vname, kw in (('primary (M/L_V 2)', {}), ('check M/L_V 1.5', dict(ml=1.5)), ('check M/L_V 3', dict(ml=3.0)), ('check without rotating dwarfs', dict(drop_rot=True))):
            E, log = sample_E(**kw); EE = P.errors(E, pool)
            res = dict(selection=log, n_E=len(E), E_alone=dict(P.score(*EE), **Q.others(*EE[:2]), galaxies=EE[1]), SUMMARY_1pp=pooled(base + [EE]))
            out[vname] = res
            print(vname, json.dumps({k: (v if k in ('selection', 'n_E') else {x: v[x] for x in ('n', 'rms', 'formula_minus_SIDM', 'verdict', 'mean') if x in v}) for k, v in res.items()}), flush=True)
    print('reproduced 115:', json.dumps({x: out['SUMMARY 1+ reproduced (115)'][x] for x in ('n', 'formula_minus_SIDM', 'verdict')}))
    json.dump(out, open('t225_f9_more/res225.json', 'w'), indent=1, default=str)
