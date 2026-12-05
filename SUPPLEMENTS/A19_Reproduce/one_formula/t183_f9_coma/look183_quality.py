"""SA73 T183 look (decided after seeing the data, not in PROTOCOL_T183): some SDSS colors of these faint Coma-core dwarfs
are unphysical (g - i from 0.5 to 2.2, from blending), and a few dispersions are barely measured (e.g. 170 +- 84 km/s).
Check: stellar mass from the HST F814W magnitude with one mass-to-light ratio, calibrated as the median of
log M*(Taylor) + 0.4 (F814W - 35) over galaxies with 0.8 <= g - i <= 1.3; dispersions measured to better than 50 percent;
same mass cut (9.7) and everything else as planned. Usage (from dmfit/): PYTHONPATH=. python3 t183_f9_coma/look183_quality.py <sdss183.json>"""
import sys, json, re, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s183', 't183_f9_coma/score183.py'); Q = importlib.util.module_from_spec(spec); sys.modules['s183'] = Q
spec.loader.exec_module(Q); P = Q.P
sdss = json.load(open(sys.argv[1])); rows = [r for r in json.load(open('t183_f9_coma/coma2_tables.json'))['table1']['rows'] if re.fullmatch(r'\d+', r[0])]
cal, keep = [], []
for r in rows:
    if r[0] in Q.BLUE: continue
    F = P.nums(r[3])[0]; s = re.findall(r'-?\d+\.?\d*', r[10]); sig, es = float(s[0]), (float(s[1]) if len(s) > 1 else np.nan)
    c = sdss[r[0]]['csv']
    if len(c) > 1:
        v = dict(zip(c[0].split(','), c[1].split(','))); gi = (float(v['modelMag_g']) - float(v['extinction_g'])) - (float(v['modelMag_i']) - float(v['extinction_i']))
        lm = 1.15 + 0.70 * gi - 0.4 * (float(v['modelMag_i']) - float(v['extinction_i']) - Q.DM)
        if 0.8 <= gi <= 1.3: cal.append(lm + 0.4 * (F - Q.DM))
    keep.append((r[0], F, P.nums(r[8])[0], sig, es))
off = float(np.median(cal)); out_rows, log = [], dict(calibrators=len(cal), offset=round(off, 3), low_sn=0, above_mass_cut=0)
for g, F, Re, sig, es in keep:
    if not es < 0.5 * sig: log['low_sn'] += 1; continue
    lm = off - 0.4 * (F - Q.DM)
    if lm > Q.LOGM_MAX: log['above_mass_cut'] += 1; continue
    out_rows.append(P.row('GMP ' + g, Re, 10 ** lm, sig, 'C_Coma_check'))
res = {'selection': log}
with Pool(8) as pool:
    parts = {k: P.errors(rr, pool) for k, rr in (('V', P.sample_V()), ('B', P.sample_B()), ('C', out_rows))}
res['C check alone'] = dict(P.score(*parts['C']), **Q.others(*parts['C'][:2]))
Ep = {m: np.concatenate([parts[k][0][m] for k in 'VBC']) for m in parts['C'][0]}; ip = sum((parts[k][1] for k in 'VBC'), []); fp = sum((parts[k][2] for k in 'VBC'), [])
res['Summary 1 with the C check'] = dict(P.score(Ep, ip, fp), **Q.others(Ep, ip))
for k, v in res.items(): print(k, json.dumps(v))
json.dump(res, open('t183_f9_coma/look183_quality.json', 'w'), indent=1)
