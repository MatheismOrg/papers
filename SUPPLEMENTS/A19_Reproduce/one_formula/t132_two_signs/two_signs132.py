"""SA73 T132: PROTOCOL_T132.txt. Usage: python3 two_signs132.py <mmw130.py> <part131.py> <out.json> [skip_inner]"""
import sys, json, numpy as np
src = open(sys.argv[1]).read().split('res = {}')[0]
M = {}; exec(compile(src.replace('import sys, json, numpy as np', 'import numpy as np'), 'mmw', 'exec'), M)
r200, cdm, ff, moster, fc, fR, RHOC = (M[k] for k in ('r200', 'cdm', 'ff', 'moster', 'fc', 'fR', 'RHOC'))
from colossus.lss import mass_function
from colossus.cosmology import cosmology
cosmology.addCosmology('A19planck', {'flat': True, 'H0': 67.1, 'Om0': 0.3175, 'Ob0': 0.049, 'sigma8': 0.8344, 'ns': 0.9624})
cosmology.setCosmology('A19planck')
HG = np.arange(9.9, 14.6001, 0.01); HM = mass_function.massFunction(10 ** HG * 0.671, 0.0, mdef='200c', model='tinker08', q_out='dndlnM')
BLUE = [(9.308, 0.13, 0.30), (9.730, 0.32, 0.35), (10.230, 0.53, 0.40), (10.634, 0.22, 0.42)]
RED = [(10.316, 0.65, 0.52), (10.780, -0.02, 0.25), (11.089, 0.59, 0.29), (11.310, 1.29, 0.30)]

def dsig(R, m, c):
    """NFW excess surface density (Msun/kpc^2), halos (m, c) by radii R (kpc); Wright and Brainerd (2000)."""
    rv = r200(m); rs = rv / c; dc = (200 / 3) * c ** 3 / ff(c); x = R[None, :] / rs[:, None]
    x = np.where(np.abs(x - 1) < 1e-6, 1 + 1e-6, x); lo = x < 1
    t = np.sqrt(np.abs(1 - x) / (1 + x)); s = np.sqrt(np.abs(x * x - 1))
    h = np.where(lo, 2 / s * np.arctanh(np.where(lo, t, 0.)), 2 / s * np.arctan(np.where(lo, 0., t)))
    sig = 2 * (rs * dc * RHOC)[:, None] / (x * x - 1) * (1 - h)
    mean = 4 * (rs * dc * RHOC)[:, None] / (x * x) * (h + np.log(x / 2))
    return mean - sig

def draws(n, seed, lo, hi, sig_ms=0.15, weighted=True):
    rng = np.random.default_rng(seed); lmh = rng.uniform(lo, hi, n); mh = 10 ** lmh
    ms = moster(mh) * 10 ** (sig_ms * rng.standard_normal(n))
    c = cdm(mh) * 10 ** (0.11 * rng.standard_normal(n)); lam = 0.035 * np.exp(0.5 * rng.standard_normal(n))
    mp = ms * 10 ** (-0.2027 * np.log10(ms) + 2.2607); md = np.minimum(mp / mh, 0.15)
    Rd = lam * r200(mh) * fc(c) ** -0.5 * fR(lam, c, md) / np.sqrt(2)
    w = np.interp(lmh, HG, HM) if weighted else np.ones(n)
    return dict(lmh=lmh, lms=np.log10(ms), c=c, lre=np.log10(1.678 * Rd), w=w, part=rng.integers(0, 10, n))

def wquant(x, w, q):
    o = np.argsort(x); cw = np.cumsum(w[o]); return np.interp(np.asarray(q) * cw[-1], cw, x[o])

def wline(x, y, w):
    X = np.column_stack([np.ones(len(x)), x]); W = w[:, None]
    return np.linalg.solve(X.T @ (W * X), X.T @ (w * y))

LG = np.arange(9.5, 15.5001, 0.002)
_STD = {}
def lensmass(D, sel, R):
    """Fixed-concentration NFW mass (log10) fitted to the weighted stack of the selected halos."""
    k = (R[0], R[-1], len(R))
    if k not in _STD: _STD[k] = dsig(R, 10 ** LG, cdm(10 ** LG))
    idx = np.flatnonzero(sel); acc = np.zeros(len(R)); wt = 0.
    for i in range(0, len(idx), 200000):
        j = idx[i:i + 200000]; d = dsig(R, 10 ** D['lmh'][j], D['c'][j]); acc += D['w'][j] @ d; wt += D['w'][j].sum()
    st = acc / wt; chi = ((_STD[k] - st[None, :]) ** 2 * R[None, :] ** 2).sum(1); i = int(np.argmin(chi))
    if 0 < i < len(LG) - 1:
        a, b, cc = chi[i - 1], chi[i], chi[i + 1]; off = 0.5 * (a - cc) / (a - 2 * b + cc)
    else: off = 0.
    return LG[i] + off * 0.002

def eta_bin(D, cen, R, mode='lens', sub=None):
    base = np.abs(D['lms'] - cen) <= 0.20
    if sub is not None: base &= sub
    w, lms, dr, lmh = D['w'], D['lms'], D['dr'], D['lmh']
    def mass(sel):
        if mode == 'lens': return lensmass(D, sel, R)
        if mode == 'mean': return float(np.log10(np.sum(w[sel] * 10 ** lmh[sel]) / np.sum(w[sel])))
        if mode == 'median': return float(wquant(lmh[sel], w[sel], [0.5])[0])
    mall = mass(base); msall = np.sum(w[base] * lms[base]) / np.sum(w[base])
    med = wquant(lms[base], w[base], [0.5])[0]; lo, hi = base & (lms <= med), base & (lms > med)
    wm = lambda s: np.sum(w[s] * lms[s]) / np.sum(w[s])
    slope = (mass(hi) - mass(lo)) / (wm(hi) - wm(lo))
    q1, q2 = wquant(dr[base], w[base], [1 / 3, 2 / 3]); cls = [base & (dr <= q1), base & (dr > q1) & (dr <= q2), base & (dr > q2)]
    xs = [float(wquant(dr[s], w[s], [0.5])[0]) for s in cls]
    ys = [mass(s) - (mall + slope * (wm(s) - msall)) for s in cls]
    eta = float(np.polyfit(xs, ys, 1)[0])
    return dict(eta=round(eta, 3), dr_med=[round(v, 3) for v in xs], dlogM=[round(v, 3) for v in ys], logM_all=round(float(mall), 3),
                slope_M_on_Mstar=round(float(slope), 3), n=int(base.sum()), size_scatter=round(float(np.sqrt(np.cov(dr[base], aweights=w[base]))), 3))

def eta_reg(D, cen):
    b = np.abs(D['lms'] - cen) <= 0.20; w = D['w'][b]
    X = np.column_stack([np.ones(b.sum()), D['lms'][b] - cen, D['dr'][b]]); W = w[:, None]
    co = np.linalg.solve(X.T @ (W * X), X.T @ (w * D['lmh'][b])); return round(float(co[2]), 3)

def prep(D):
    f = (D['lms'] >= 8.8) & (D['lms'] <= 11.1); a, b = wline(D['lms'][f], D['lre'][f], D['w'][f]); D['dr'] = D['lre'] - (a + b * D['lms'])
    D['size_line'] = (round(float(a), 4), round(float(b), 4)); return D

def chi2(meas, model): return round(float(sum(((m - p) / s) ** 2 for (_, m, s), p in zip(meas, model))), 2)
def wmean(meas, model): return round(float(sum(p / s ** 2 for (_, _, s), p in zip(meas, model)) / sum(1 / s ** 2 for _, _, s in meas)), 3)

res = {'protocol_sha256': open(sys.argv[1].rsplit('/', 2)[0] + '/t132_two_signs/PROTOCOL_T132.sha256').read().split()[0]}
R0 = np.logspace(np.log10(40), np.log10(200), 10)
# code check of the lensing formula against a direct numerical projection (one halo; not a score)
from scipy.integrate import quad
def _num(Rk, m, c):
    rv = r200(np.array([m]))[0]; rs = rv / c; rho0 = (200 / 3) * c ** 3 / ff(c) * RHOC
    rho = lambda r: rho0 / ((r / rs) * (1 + r / rs) ** 2)
    sig = lambda Rp: 2 * quad(lambda z: rho(np.hypot(Rp, z)), 0, np.inf, limit=200)[0]
    mean = 2 / Rk ** 2 * quad(lambda Rp: sig(Rp) * Rp, 0, Rk, limit=200)[0]; return mean - sig(Rk)
chk = [float(dsig(np.array([Rk]), np.array([1e12]), np.array([8.]))[0, 0] / _num(Rk, 1e12, 8.)) for Rk in (20., 40., 100., 300.)]
res['code_check_dsig_ratio_analytic_to_numeric'] = [round(v, 5) for v in chk]; print('dsig check', res['code_check_dsig_ratio_analytic_to_numeric'], flush=True)
assert all(abs(v - 1) < 2e-3 for v in chk)

D = prep(draws(2000000, 20261203, 10.0, 14.5)); res['size_line_log_Re_on_log_Mstar'] = D['size_line']
prim = [eta_bin(D, cen, R0) for cen, _, _ in BLUE]; et = [p['eta'] for p in prim]
tenths = np.array([[eta_bin(D, cen, R0, sub=(D['part'] == k))['eta'] for cen, _, _ in BLUE] for k in range(10)])
se = tenths.std(0, ddof=1) / np.sqrt(10)
res['primary_blue'] = dict(bins=[b[0] for b in BLUE], measured=[b[1] for b in BLUE], measured_err=[b[2] for b in BLUE], model_eta=et,
    model_se_from_tenths=[round(float(v), 3) for v in se], detail=prim, chi2_vs_model=chi2(BLUE, et), model_weighted_mean=wmean(BLUE, et),
    measured_weighted_mean=wmean(BLUE, [b[1] for b in BLUE]))
res['marks'] = {'1_eta_positive_all_four': bool(all(e > 0 for e in et)), '2_chi2_le_7.78': bool(res['primary_blue']['chi2_vs_model'] <= 7.78),
    '3_weighted_mean_within_0.18_of_0.28': bool(abs(res['primary_blue']['model_weighted_mean'] - 0.28) <= 0.18)}
res['published_numbers_alone'] = {f'chi2_vs_eta_{e}': chi2(BLUE, [e] * 4) for e in (-0.6, -0.712, 0.0)}
print('PRIMARY', json.dumps(res['primary_blue']), res['marks'], res['published_numbers_alone'], flush=True)
V = {}
V['true_M200_ensemble_mean'] = [eta_bin(D, cen, R0, mode='mean')['eta'] for cen, _, _ in BLUE]
V['true_M200_median'] = [eta_bin(D, cen, R0, mode='median')['eta'] for cen, _, _ in BLUE]
V['galaxy_by_galaxy_regression'] = [eta_reg(D, cen) for cen, _, _ in BLUE]
for a, b in ((30, 100), (80, 300)): V[f'fit_range_{a}_{b}_kpc'] = [eta_bin(D, cen, np.logspace(np.log10(a), np.log10(b), 10))['eta'] for cen, _, _ in BLUE]
Du = prep(draws(2000000, 20261203, 10.3, 12.8, weighted=False)); V['unweighted_T130_sample'] = [eta_bin(Du, cen, R0)['eta'] for cen, _, _ in BLUE]
D18 = prep(draws(2000000, 20261203, 10.0, 14.5, sig_ms=0.18)); V['scatter_0.18'] = [eta_bin(D18, cen, R0)['eta'] for cen, _, _ in BLUE]
res['variants_blue'] = {k: dict(eta=v, chi2=chi2(BLUE, v), weighted_mean=wmean(BLUE, v)) for k, v in V.items()}
for k, v in res['variants_blue'].items(): print('VARIANT', k, v, flush=True)
red = [eta_bin(D, cen, R0)['eta'] for cen, _, _ in RED]
res['red_reference_only'] = dict(bins=[b[0] for b in RED], measured=[b[1] for b in RED], measured_err=[b[2] for b in RED], model_eta=red, chi2=chi2(RED, red))
print('RED (reference only)', res['red_reference_only'], flush=True)
json.dump(res, open(sys.argv[3], 'w'), indent=1)
if len(sys.argv) > 4: sys.exit()
# rotation-curve side at the frozen nu = 0.20 (T131's draws and functions)
s131 = open(sys.argv[2]).read().split("res = {'fitted'")[0].replace('sys.argv[2]', repr(sys.argv[1]))
P = {}; exec(compile(s131, 'part131', 'exec'), P)
inner = {}
for nf in (1, 2.2, 4, 6, 10, 15):
    p = P['plane'](0.20, nf); inner[f'{nf}Rd'] = p; print('INNER nu=0.20', nf, p, flush=True)
res['rotation_side_nu_0.20'] = inner
json.dump(res, open(sys.argv[3], 'w'), indent=1); print('DONE')
