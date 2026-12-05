"""SA73 T240 look added after the run: T235 (Shao et al.) at the MPA/JHU step implied by T240 and the same-sample offsets
of T237 and T238 (SPARC - SAGA direct 0.143, plus SAGA - MPA/JHU = -0.081 - (-0.130) = 0.049, so 0.192).
Usage (from dmfit/): PYTHONPATH=. python3 t240_sparc_saga/look240_t235.py"""
import json, types
import numpy as np
src = open('t235_shao_shmr/shao235.py').read(); src = src[:src.index('out = {}')]
T = types.ModuleType('s235'); exec(compile(src, 't235_shao_shmr/shao235.py', 'exec'), T.__dict__)
d = json.load(open('t240_sparc_saga/res240.json'))['summary']['all']['median']; y = json.load(open('t238_saga_scale/res238.json'))['y_elpetro']['median']
x = json.load(open('t237_mpa_scale/res237.json'))['x_elpetro']['median']; step = round(d + y - x, 3); out = dict(step=step, parts=dict(sparc_minus_saga=d, saga_minus_nsa=y, mpa_minus_nsa=x))
res = []
for b in T.bins('dwarf'):
    p = T.predict(b, step); res.append(dict(b, d_stash=b['logMh_obs'] - p['logM_stash'], d_stash2=b['logMh_obs'] - p['logM_stash2'], d_moster=b['logMh_obs'] - p['logM_moster']))
out['scores'] = T.score(res); print(json.dumps(out)); json.dump(out, open('t240_sparc_saga/look240_t235.json', 'w'), indent=1)
