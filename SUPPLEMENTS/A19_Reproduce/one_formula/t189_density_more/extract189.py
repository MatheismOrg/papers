"""SA73 T189 step 2: read rho_DM(150 pc) from Hayashi et al. (2020) Table 2 and (2023) Table A1 (with the bold flag of each
name). Usage: python3 -I extract189.py <hayashi20.html> <hayashi23.html> <out.json>"""
import sys, re, html, json
def cell(s):
    s = re.sub(r'<math[^>]*alttext="([^"]*)"[^>]*>.*?</math>', lambda m: ' ' + html.unescape(m.group(1)) + ' ', s, flags=re.S)
    return re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', s))).strip()
def table(path, tag):
    t = open(path, encoding='utf-8', errors='ignore').read()
    f = [f for f in re.findall(r'<figure[^>]*class="[^"]*ltx_table[^"]*"[^>]*>(.*?)</figure>', t, flags=re.S) if tag in f][0]
    out = []
    for tr in re.findall(r'<tr[^>]*>(.*?)</tr>', f, flags=re.S):
        tds = re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', tr, flags=re.S)
        if tds: out.append(dict(cells=[cell(x) for x in tds], bold=bool(re.search(r'ltx_font_bold|<b>|\\mathbf|\\bf', tds[0]))))
    return out
def val(s):
    s = s.replace('\u2212', '-'); m = re.match(r'\s*(-?\d+\.?\d*)\s*\^\{\s*\+?\s*(-?\d+\.?\d*)\s*\}\s*_\{\s*-?\s*(\d+\.?\d*)\s*\}', s) or re.match(r'\s*(-?\d+\.?\d*)\s*_\{\s*-?\s*(\d+\.?\d*)\s*\}\s*\^\{\s*\+?\s*(-?\d+\.?\d*)\s*\}', s)
    if not m: return None
    if '^' in s.split('_')[0]: v, hi, lo = m.groups()
    else: v, lo, hi = m.groups()
    return float(v), float(hi), float(lo)
h20 = {r['cells'][0]: dict(raw=r['cells'][-1], parsed=val(r['cells'][-1])) for r in table(sys.argv[1], 'Table 2:')[2:]}
h23 = {r['cells'][0]: dict(raw=r['cells'][10], parsed=val(r['cells'][10]), bold=r['bold']) for r in table(sys.argv[2], 'Table A1')[2:]}
json.dump(dict(hayashi2020=h20, hayashi2023=h23), open(sys.argv[3], 'w'), indent=1)
for k, v in h20.items(): print('H20', k, v)
for k, v in h23.items(): print('H23', k, v)
