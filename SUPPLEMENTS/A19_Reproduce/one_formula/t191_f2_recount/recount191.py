"""SA73 T191: forecast 2's sample recounted with the current Local Volume Database (main branch, 1 December 2026) against
the paper's copy: Milky Way satellites with dispersions measured to better than 10 percent (mean of the two errors over
the value; upper limits excluded) and Gaia pericenters beyond 50 kpc (Pace, Erkal and Li 2022, Table 3; Milky Way plus
LMC potential, and Milky Way alone). No test is scored. Usage: python3 -I recount191.py <new dwarf_all.csv> <paper's dwarf_all.csv> <pace_tables.json>"""
import sys, csv, json, re
new = {r['key']: r for r in csv.DictReader(open(sys.argv[1]))}; old = {r['key']: r for r in csv.DictReader(open(sys.argv[2]))}
P = {r[0]: r for r in json.load(open(sys.argv[3]))['table3']['rows'][2:]}
ABBR = {'Ant II': 'antlia_2', 'Aqu II': 'aquarius_2', 'Boo I': 'bootes_1', 'Boo II': 'bootes_2', 'Boo III': 'bootes_3', 'CVn I': 'canes_venatici_1', 'CVn II': 'canes_venatici_2', 'Car': 'carina_1',
        'Car II': 'carina_2', 'Car III': 'carina_3', 'Col I': 'columba_1', 'CB': 'coma_berenices_1', 'Cra II': 'crater_2', 'Dra': 'draco_1', 'Dra II': 'draco_2', 'Eri II': 'eridanus_2', 'For': 'fornax_1',
        'Gru I': 'grus_1', 'Gru II': 'grus_2', 'Her': 'hercules_1', 'Hor I': 'horologium_1', 'Hyd II': 'hydra_2', 'Hyi I': 'hydrus_1', 'Leo I': 'leo_1', 'Leo II': 'leo_2', 'Leo IV': 'leo_4', 'Leo V': 'leo_5',
        'Peg III': 'pegasus_3', 'Phx II': 'phoenix_2', 'Pis II': 'pisces_2', 'Ret II': 'reticulum_2', 'Ret III': 'reticulum_3', 'Sgr II': 'sagittarius_2', 'Scl': 'sculptor_1', 'Seg 1': 'segue_1',
        'Seg 2': 'segue_2', 'Sxt': 'sextans_1', 'Tri II': 'triangulum_2', 'Tuc II': 'tucana_2', 'Tuc III': 'tucana_3', 'Tuc IV': 'tucana_4', 'Tuc V': 'tucana_5', 'UMa I': 'ursa_major_1',
        'UMa II': 'ursa_major_2', 'UMi': 'ursa_minor_1', 'Wil 1': 'willman_1'}
def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None
def prec(r):
    s, a, b = num(r.get('vlos_sigma')), num(r.get('vlos_sigma_em')), num(r.get('vlos_sigma_ep'))
    return None if (s is None or a is None or b is None or (r.get('vlos_sigma_ul') or '') != '') else 0.5 * (a + b) / s
peri = lambda ab, i: float(re.match(r'\s*(-?\d+\.?\d*)', P[ab][i]).group(1))
out = {}
for lab, db in (('paper LVDB', old), ('current LVDB', new)):
    for pl, i in (('MW+LMC', 1), ('MW only', 5)):
        q = [k for ab, k in ABBR.items() if k in db and peri(ab, i) > 50 and (prec(db[k]) or 9) < 0.10]; out[f'{lab}, pericenter {pl}'] = q
        print(f'{lab}, pericenter {pl}: {len(q)} {q}')
out['dispersion source changed since the paper'] = [k for k in ABBR.values() if k in new and k in old and new[k].get('ref_vlos') != old[k].get('ref_vlos')]
print('dispersion source changed:', out['dispersion source changed since the paper']); json.dump(out, open('res191.json', 'w'), indent=1)
