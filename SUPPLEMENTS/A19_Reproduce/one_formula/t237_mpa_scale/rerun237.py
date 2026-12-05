"""SA73 T237 use step (PROTOCOL_T237.txt): T235 rerun with the stellar-mass step implied by T237 (0.177 - x_elpetro and
0.100 - x_sersic), as added checks; plus a look added after the run: x for galaxies with both masses inside 8.2 to 9.8.
Usage (from dmfit/): PYTHONPATH=. python3 t237_mpa_scale/rerun237.py ../dl237/nsa_mpa.csv"""
import sys, json, csv, types
import numpy as np
src = open('t235_shao_shmr/shao235.py').read(); src = src[:src.index('out = {}')]
T = types.ModuleType('s235'); exec(compile(src, 't235_shao_shmr/shao235.py', 'exec'), T.__dict__)
R = json.load(open('t237_mpa_scale/res237.json')); out = {}
for lab, step in (('step elpetro route', R['step_for_shao_elpetro_route']), ('step sersic route', R['step_for_shao_sersic_route'])):
    res = []
    for b in T.bins('dwarf'):
        p = T.predict(b, step); res.append(dict(b, **p, d_stash=round(b['logMh_obs'] - p['logM_stash'], 3), d_stash2=round(b['logMh_obs'] - p['logM_stash2'], 3), d_moster=round(b['logMh_obs'] - p['logM_moster'], 3)))
    out[lab] = dict(step=step, scores=T.score(res), per_bin_stash2=[x['d_stash2'] for x in res]); print(lab, step, json.dumps(out[lab]['scores']), out[lab]['per_bin_stash2'])
C = list(csv.DictReader(open(sys.argv[1])))
mpa = np.array([float(r['lgm_tot_p50']) for r in C]); ep = np.log10([float(r['elpetro_mass']) for r in C]) + 0.310; se = np.log10([float(r['sersic_mass']) for r in C]) + 0.310
inner = (mpa > 8.2) & (mpa < 9.8) & (ep > 8.2) & (ep < 9.8)
out['look: both masses in 8.2-9.8'] = dict(n=int(inner.sum()), x_elpetro=round(float(np.median((mpa - ep)[inner])), 3), x_sersic=round(float(np.median((mpa - se)[inner & (se > 8.2) & (se < 9.8)])), 3))
print(json.dumps(out['look: both masses in 8.2-9.8'])); json.dump(out, open('t237_mpa_scale/rerun237.json', 'w'), indent=1)
