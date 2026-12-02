"""SA73 T124: PROTOCOL_T124.txt. Usage: python3 -I loc124.py <1901.11276 html> <out.json>"""
import sys, re, html, json, io, contextlib
sys.path.insert(0, '/tmp/claude-0/-home-claude/0a1f618d-0405-5db3-a0ab-84f1f9545369/scratchpad/dmfit')
import numpy as np
from scipy.optimize import brentq
with contextlib.redirect_stdout(io.StringIO()): import final_T62 as F
H = F.P.H; R = F.T; B = F.P.B; K = H.K
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); TH = np.array([11.339]); MASS = R.G43.mass
man = {(r['ms'], r['re']) for r in H.cluster_rows() if r['kind'] == 'MaNGA_BCG'}
P_RE = np.polyfit(np.log10([a for a, _ in man]), np.log10([b for _, b in man]), 1)
t = re.sub(r'<annotation.*?</annotation>', '', open(sys.argv[1], encoding='utf-8', errors='replace').read(), flags=re.S)
tabs = re.findall(r'<figure[^>]*ltx_table.*?</figure>', t, re.S)
def rows(tb): return [[re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', '', c))).strip() for c in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', tr, re.S)] for tr in re.findall(r'<tr.*?</tr>', tb, re.S)]
def val(s):
    m = re.match(r'([0-9.]+)\s*[−-]', s.replace('−', '-')); return float(m.group(1)) if m else None
T1 = {r[0]: r for r in rows(tabs[0])[2:] if len(r) >= 7}; T2 = {r[0]: r for r in rows(tabs[1])[2:] if len(r) >= 9}
hf = 0.7 / 0.671; cl = []
for n, r in T1.items():
    if n not in T2: continue
    mwl, mg, lk = val(r[5]), val(T2[n][3]), val(T2[n][7])
    if mwl and mg and lk: cl.append((n, float(r[3]), mwl * 1e14 * hf, mg * 1e14 * hf ** 2.5, lk * 1e12))
N = len(cl); z = np.array([c[1] for c in cl]); mwl = np.array([c[2] for c in cl]); mg = np.array([c[3] for c in cl]); lk = np.array([c[4] for c in cl])
def m500(m200, zz):
    c = float(K.c_dm14(m200, zz)); rho = lambda x: H.ff(x) / x ** 3
    target = rho(c) * 500 / 200; x5 = brentq(lambda x: rho(x) - target, 1e-3, c); return m200 * H.ff(x5) / H.ff(c)
def stash(ml, thr):
    ms = ml * lk; re_ = 10 ** np.polyval(P_RE, np.log10(ms)); m2 = MASS(TH, ms, ms + mg, re_, z, np.full(N, thr))
    return np.array([m500(a, b) for a, b in zip(m2, z)])
rms = lambda x: float(np.sqrt(np.mean(x ** 2)))
e_gas = np.log10(mwl / (mg / H.FB)); e_const = np.array([np.log10(mwl[i]) - np.median(np.log10(np.delete(mwl, i))) for i in range(N)])
out = dict(n=N, gas_rule=round(rms(e_gas), 4), constant_loo=round(rms(e_const), 4), stash={})
rng = np.random.default_rng(20261202); idx = rng.integers(0, N, (4000, N))
for ml in (0.6, 0.8, 1.0):
    for thr in (5e14, 1e14, 0.):
        e = np.log10(mwl / stash(ml, thr)); d = np.sqrt((e[idx] ** 2).mean(1)) - np.sqrt((e_gas[idx] ** 2).mean(1))
        out['stash'][f'ML{ml}_thr{thr:.0e}'] = dict(rms=round(rms(e), 4), mean=round(float(e.mean()), 4), minus_gas=round(rms(e) - rms(e_gas), 4), ci95=np.percentile(d, [2.5, 97.5]).round(4).tolist())
p = out['stash']['ML0.8_thr5e+14']
out['marks'] = {'1_stash_rms_le_0.20': bool(p['rms'] <= .20), '2_within_0.02_of_gas_rule': bool(p['minus_gas'] <= .02)}
json.dump(out, open(sys.argv[2], 'w'), indent=1); print(json.dumps(out, indent=1))
