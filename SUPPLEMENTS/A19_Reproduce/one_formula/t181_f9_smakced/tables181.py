"""T181 step 1: read Tables 4 and 8 of Toloba et al. (2014) from the ar5iv HTML into rows of cell text.
Usage: python3 -I tables181.py <smakced.html> <out.json>"""
import sys, re, html, json
t = open(sys.argv[1], encoding='utf-8', errors='ignore').read()
figs = re.findall(r'<figure[^>]*class="[^"]*ltx_table[^"]*"[^>]*>(.*?)</figure>', t, flags=re.S)
out = {}
for f in figs:
    cap = re.search(r'<figcaption[^>]*>(.*?)</figcaption>', f, flags=re.S)
    c = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', cap.group(1)))).strip() if cap else ''
    m = re.match(r'Table (\d+)', c)
    if not m or m.group(1) not in ('1', '4', '8'): continue
    rows = []
    for tr in re.findall(r'<tr[^>]*>(.*?)</tr>', f, flags=re.S):
        cells = [re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', td))).strip() for td in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', tr, flags=re.S)]
        if cells: rows.append(cells)
    out['table' + m.group(1)] = dict(caption=c, rows=rows)
json.dump(out, open(sys.argv[2], 'w'), indent=1)
for k, v in out.items():
    print(k, v['caption'][:80], 'rows', len(v['rows']))
    for r in v['rows'][:4]: print('   ', r)
