"""SA73 T239 look (PROTOCOL_T239.txt): T217 at larger stellar-mass steps. Loads blue217.py's definitions and data only
(res217.json is not rewritten). Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t239_cfhtlens_ladder/sens239.py"""
import json, numpy as np
src = open('t217_stash2_hudson/blue217.py').read(); src = src[:src.index("out = {'n_bins'")]
N = {'__name__': 's217'}; exec(compile(src, 't217_stash2_hudson/blue217.py', 'exec'), N)
D, pred, hf = N['D'], N['pred'], N['hf']; CHI95 = 22.36; out = {}
for shift in (0.14, 0.175, 0.258, 0.263, 0.307):
    res = {}
    for kind in ('STASH', 'STASH-2'):
        c2 = 0.; devs = []
        for n, ms, mh, ep, em, z in D:
            obs = np.log10(mh * 1e11 * hf); p = np.log10(pred(kind, ms * 1e10 * hf ** 2 * 10 ** shift, z, 'sparc')); d = p - obs
            sp = np.log10((mh + ep) / mh); sm = np.log10(mh / (mh - em)); c2 += (d / (sp if d > 0 else sm)) ** 2; devs.append(d)
        res[kind] = dict(chi2=round(float(c2), 2), mean_dev=round(float(np.mean(devs)), 3))
    s2, s1 = res['STASH-2'], res['STASH']
    res['marks'] = {'1_chi2_below_STASH': bool(s2['chi2'] < s1['chi2']), '2_chi2_le_95pct': bool(s2['chi2'] <= CHI95), '3_mean_closer_to_zero': bool(abs(s2['mean_dev']) < abs(s1['mean_dev']))}
    res['n_marks'] = sum(res['marks'].values()); out['step %+.3f' % shift] = res; print('step %+.3f' % shift, json.dumps(res))
json.dump(out, open('t239_cfhtlens_ladder/sens239.json', 'w'), indent=1)
