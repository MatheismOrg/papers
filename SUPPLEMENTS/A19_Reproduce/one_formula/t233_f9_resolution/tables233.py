"""SA73 T233 step 1 (copy of tables182.py, via T229, T231 and T232): read the tables of an arXiv HTML paper into rows of cell text, each math element replaced by its
TeX (alttext). Usage: python3 -I tables182.py <paper.html> <out.json> <table numbers, comma separated>"""
import sys, re, html, json
t = open(sys.argv[1], encoding='utf-8', errors='ignore').read(); want = sys.argv[3].split(',')
def cell_text(s):
    s = re.sub(r'<math[^>]*alttext="([^"]*)"[^>]*>.*?</math>', lambda m: ' ' + html.unescape(m.group(1)) + ' ', s, flags=re.S)
    return re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', s))).strip()
out = {}
for f in re.findall(r'<figure[^>]*class="[^"]*ltx_table[^"]*"[^>]*>(.*?)</figure>', t, flags=re.S):
    cap = re.search(r'<figcaption[^>]*>(.*?)</figcaption>', f, flags=re.S); c = cell_text(cap.group(1)) if cap else ''
    m = re.match(r'Table (\d+)', c)
    if not m or m.group(1) not in want: continue
    rows = [[cell_text(td) for td in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', tr, flags=re.S)] for tr in re.findall(r'<tr[^>]*>(.*?)</tr>', f, flags=re.S)]
    key = 'table' + m.group(1)
    if key in out: out[key]['rows'] += [r for r in rows if r]
    else: out[key] = dict(caption=c, rows=[r for r in rows if r])
json.dump(out, open(sys.argv[2], 'w'), indent=1)
for k, v in out.items(): print(k, 'rows', len(v['rows']), '| first cells:', v['rows'][0][:4], v['rows'][1][:4] if len(v['rows']) > 1 else '')
