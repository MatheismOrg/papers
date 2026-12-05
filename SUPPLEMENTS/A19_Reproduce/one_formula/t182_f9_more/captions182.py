"""SA73 T182: print table captions and header rows of downloaded paper HTML (data only; nothing is run from it)."""
import sys, re, html
for path in sys.argv[1:]:
    t = open(path, encoding='utf-8', errors='replace').read()
    print('=====', path.split('/')[-1])
    for m in re.finditer(r'<figure[^>]*class="[^"]*ltx_table[^"]*"[^>]*>(.*?)</figure>', t, re.S):
        blk = m.group(1)
        cap = re.search(r'<figcaption[^>]*>(.*?)</figcaption>', blk, re.S)
        c = re.sub(r'<[^>]+>', ' ', cap.group(1)) if cap else ''
        c = html.unescape(re.sub(r'\s+', ' ', c)).strip()
        rows = re.findall(r'<tr[^>]*>(.*?)</tr>', blk, re.S)
        hdr = [html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', x))).strip() for x in rows[:2]]
        print('-', c[:300]); print('   rows', len(rows), '| header:', ' || '.join(h[:200] for h in hdr))
