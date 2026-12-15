"""SA73 T278: PROTOCOL_T278.txt. Same KiDS stacks and models as T164; three families of two shared nuisance parameters.
Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t278_shared_nuisance/score278.py"""
import copy, json, io, contextlib
import numpy as np
src = open('t164_marginal/marg164.py').read(); src = src[:src.index('res = {}\nfor name in')]
N = {'__name__': 'm164'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, 't164_marginal/marg164.py', 'exec'), N)
L, efun, hostN, hostM, stack_host, Q, H = N['L'], N['efun'], N['hostN'], N['hostM'], N['stack_host'], N['Q'], N['H']
MODELS = ('STASH', 'MOND', 'standard')
def shifted(st, d):
    s = copy.copy(st); gas = st.mp - st.ms; s.ms = st.ms * 10 ** d; s.mp = s.ms + gas; s.bary = st.bary * (s.mp / st.mp)[:, None]; return s
def chi2s(pred):            # pred: list of 4 masked vectors -> per-stack chi2
    return [float(np.sum(np.linalg.solve(L.L[j], L.y[j] - pred[j]) ** 2)) for j in range(4)]
def env_esd(st, e, a):
    R = st.R; t = e * st.mp[:, None, None] * R ** 2 / (np.pi * (R ** 2 + a ** 2) ** 2) / 1e12
    return st.w @ np.sum(st.aw * t, axis=2)
FG = [0.025 * i for i in range(9)]; LM = [12.5 + 0.25 * i for i in range(7)]; DG = [round(-0.20 + 0.05 * i, 2) for i in range(9)]
EG = [0, 1, 2, 4, 8, 16, 32]; AG = [0.05, 0.1, 0.2, 0.4, 0.8]
out = {'protocol_sha256': open('t278_shared_nuisance/PROTOCOL_T278.sha256').read().split()[0], 'families': {}}
grids = {}
for name in MODELS:
    ef = efun(name); M = [j for j in range(4)]
    base = [ef(st)[L.masks[j]] for j, st in enumerate(L.stacks)]
    hosts = hostM if name == 'MOND' else hostN
    # F1
    g1 = []
    for lm in LM:
        hs = [stack_host(st, hosts[(lm, 0.5)])[L.masks[j]] for j, st in enumerate(L.stacks)]
        for f in FG: g1.append(dict(f=f, logM=lm, c=chi2s([base[j] + f * hs[j] for j in M])))
    # F2
    g2 = []; hs = [stack_host(st, hosts[(13.5, 0.5)])[L.masks[j]] for j, st in enumerate(L.stacks)]
    for d in DG:
        bd = [ef(shifted(st, d))[L.masks[j]] for j, st in enumerate(L.stacks)]
        for f in FG: g2.append(dict(d=d, f=f, c=chi2s([bd[j] + f * hs[j] for j in M])))
    # F3
    g3 = []
    for a in AG:
        ev = [env_esd(st, 1., a)[L.masks[j]] for j, st in enumerate(L.stacks)]
        for e in EG: g3.append(dict(e=e, a=a, c=chi2s([base[j] + e * ev[j] for j in M])))
    grids[name] = dict(F1=g1, F2=g2, F3=g3, none=chi2s(base))
def summary(g, keep):
    c2 = np.array([sum(x['c'][j] for j in keep) for x in g]); b = int(np.argmin(c2))
    marg = float(-2 * (np.log(np.mean(np.exp(-(c2 - c2.min()) / 2))) - c2.min() / 2))
    best = {k: v for k, v in g[b].items() if k != 'c'}
    return dict(best_chi2=round(float(c2[b]), 2), best=best, marginal=round(marg, 2))
for label, keep in (('all 4 stacks (29 points)', [0, 1, 2, 3]), ('stack 1 left out (20 points)', [1, 2, 3])):
    fam = {}
    for F in ('F1', 'F2', 'F3'):
        fam[F] = {n: summary(grids[n][F], keep) for n in MODELS}
        for n in MODELS: fam[F][n]['marginal_minus_STASH'] = round(fam[F][n]['marginal'] - fam[F]['STASH']['marginal'], 2)
    fam['no nuisance'] = {n: round(sum(grids[n]['none'][j] for j in keep), 2) for n in MODELS}
    out['families'][label] = fam
out['per_stack_no_nuisance'] = {n: [round(x, 2) for x in grids[n]['none']] for n in MODELS}
print(json.dumps(out, indent=1)); json.dump(out, open('t278_shared_nuisance/res278.json', 'w'), indent=1)
