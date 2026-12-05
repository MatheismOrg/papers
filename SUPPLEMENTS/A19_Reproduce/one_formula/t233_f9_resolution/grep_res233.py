"""SA73 T233 step 1 helper (grep_res233.py): print text around resolution keywords in arXiv HTML papers (reads files given as arguments)."""
import re, html, sys
KW = ['instrumental', 'spectral resolution', 'resolving power', 'R \u223c', 'R =', 'R~', 'FWHM', 'grating', 'km s -1 resolution', 'velocity resolution']
for f in sys.argv[1:]:
    t = open(f, encoding='utf-8', errors='replace').read()
    t = re.sub(r'<annotation[^>]*>.*?</annotation>', '', t, flags=re.S); t = re.sub(r'<[^>]+>', ' ', t); t = html.unescape(t); t = re.sub(r'\s+', ' ', t)
    print('=====', f, len(t)); seen = set(); n = 0
    for kw in KW:
        for m in re.finditer(re.escape(kw), t):
            s = m.start() // 300
            if s in seen or n >= 7: continue
            seg = t[max(0, m.start() - 200):m.start() + 260]
            if not re.search(r'resol|instrument|FWHM|km', seg): continue
            seen.add(s); n += 1; print('[' + kw + ']', seg); print('--')
