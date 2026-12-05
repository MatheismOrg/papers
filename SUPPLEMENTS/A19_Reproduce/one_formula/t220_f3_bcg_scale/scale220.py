"""SA73 T220 (PROTOCOL_T220.txt): the NSA mass scale of the X-COP brightest galaxies and T198's forecast-3 score at the
implied M/L_K. Usage (from dmfit/): PYTHONPATH=. python3 t220_f3_bcg_scale/scale220.py"""
import json, types, io, contextlib
import numpy as np
src = open('t198_f3_xcop/score198.py').read(); src = src[:src.index("out = {'primary (M/L_K 0.8, gas counted)'")]   # definitions only
S198 = types.ModuleType('s198'); S198.__dict__['__file__'] = 't198_f3_xcop/score198.py'
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, 't198_f3_xcop/score198.py', 'exec'), S198.__dict__)
N = json.load(open('t220_f3_bcg_scale/nsa220.json'))
base = S198.score(0.8); meta = base['clusters']; rows = []
for name, c in meta.items():
    m = N.get(name, {}).get('match')
    if not m: continue
    ls = np.log10(float(m['sersic_mass']) / 0.49); le = np.log10(float(m['elpetro_mass']) / 0.49)
    rows.append(dict(cluster=name, sep_arcsec=m['sep_arcsec'], z_nsa=float(m['z']), z_cluster=c['z'], logM_2MASS_ML08=c['logMstar'], logM_NSA_sersic=round(float(ls), 3), logM_NSA_elpetro=round(float(le), 3),
                     d_sersic=round(float(ls - c['logMstar']), 3), d_elpetro=round(float(le - c['logMstar']), 3)))
for r in rows: print(r)
out = dict(n_matches=len(rows), rows=rows, T198_primary=base['scores'], T198_mark=base['mark'])
if len(rows) >= 4:
    ds = float(np.median([r['d_sersic'] for r in rows])); de = float(np.median([r['d_elpetro'] for r in rows]))
    ml_s, ml_e = 0.8 * 10 ** ds, 0.8 * 10 ** de; out.update(delta_sersic=round(ds, 3), delta_elpetro=round(de, 3), implied_ML_sersic=round(ml_s, 3), implied_ML_elpetro=round(ml_e, 3))
    for lab, ml in (('rerun at implied M/L_K (NSA Sersic, primary)', ml_s), ('rerun at implied M/L_K (NSA elpetro, check)', ml_e)):
        r = S198.score(ml); out[lab] = dict(ML_K=round(ml, 3), scores=r['scores'], mark=r['mark']); print(lab, json.dumps(out[lab]))
print({k: v for k, v in out.items() if k not in ('rows',)})
json.dump(out, open('t220_f3_bcg_scale/res220.json', 'w'), indent=1)
