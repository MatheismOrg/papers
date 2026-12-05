"""SA73 T219 (PROTOCOL_T219.txt): r - z colors and flux ratios from NSA Sersic, SDSS cModel and Petrosian, and the atlas's
ellipse photometry for the 44 galaxies of T210/T211. Usage (from dmfit/): python3 -I t219_zband/diag219.py"""
import csv, json
import numpy as np
S = {r['plateifu']: r for r in csv.DictReader(open('t219_zband/sdss219.csv'))}
N = {r['plateifu']: r for r in csv.DictReader(l for l in open('t211_f6_bands/nsa_grz.csv') if not l.startswith('#'))}
E = {r['plateifu']: r for r in csv.DictReader(open('t211_f6_bands/ellipse211.csv'))}
def m_nsa(f): return 22.5 - 2.5 * np.log10(f)
rows = []
for i, e in E.items():
    s, n = S.get(i), N.get(i)
    if not s or not n: continue
    rec = dict(plateifu=i, sep_arcsec=round(float(s['distance']) * 60, 2), type=s['type'])
    for b in 'grz':
        rec['nsa_' + b] = m_nsa(float(n['sersic_nmgy_' + b]))
        rec['cmod_' + b] = float(s['cModelMag_' + b]) - float(s['extinction_' + b]); rec['petro_' + b] = float(s['petroMag_' + b]) - float(s['extinction_' + b])
        rec['sga_' + b] = float(e[b.upper() + '_MAG_SB26']) + 2.5 * np.log10(float(e['MW_TRANSMISSION_' + b.upper()]))
    rows.append(rec)
ok = [r for r in rows if all(np.isfinite(r[k]) and 5 < r[k] < 30 for k in r if k[:4] in ('nsa_', 'cmod', 'petr', 'sga_'))]
def med(f): v = np.array([f(r) for r in ok]); return round(float(np.median(v)), 3), round(float(np.percentile(v, 16)), 3), round(float(np.percentile(v, 84)), 3)
out = dict(n=len(ok), n_rows=len(rows))
for src in ('nsa', 'cmod', 'petro', 'sga'):
    out['r-z ' + src] = med(lambda r: r[src + '_r'] - r[src + '_z']); out['g-r ' + src] = med(lambda r: r[src + '_g'] - r[src + '_r'])
for b in 'grz':
    out['%s: sga minus nsa (mag)' % b] = med(lambda r: r['sga_' + b] - r['nsa_' + b]); out['%s: sga minus cmodel (mag)' % b] = med(lambda r: r['sga_' + b] - r['cmod_' + b])
    out['%s: nsa minus cmodel (mag)' % b] = med(lambda r: r['nsa_' + b] - r['cmod_' + b])
d_nsa = out['r-z nsa'][0] - out['r-z cmod'][0]; d_sga = out['r-z sga'][0] - out['r-z cmod'][0]
out['NSA r-z minus cModel r-z'] = round(d_nsa, 3); out['atlas r-z minus cModel r-z'] = round(d_sga, 3)
out['reading'] = 'NSA z normalization explains the z failure' if (d_nsa > 0.15 and abs(d_sga) <= 0.10) else ('not explained by NSA z' if abs(d_nsa) <= 0.10 else 'unclear')
for k, v in out.items(): print(k, v)
json.dump(dict(summary=out, rows=rows), open('t219_zband/res219.json', 'w'), indent=1)
