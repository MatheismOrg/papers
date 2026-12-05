"""SA73 T182: print sentences of a paper's text (tables removed) that match given words, to read definitions before any numbers."""
import sys, re, html
path, words = sys.argv[1], sys.argv[2].split('|'); n = int(sys.argv[3]) if len(sys.argv) > 3 else 40
t = open(path, encoding='utf-8', errors='replace').read()
t = re.sub(r'<figure[^>]*ltx_table.*?</figure>', ' ', t, flags=re.S)
t = re.sub(r'<annotation[^>]*>.*?</annotation>', ' ', t, flags=re.S)
t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', t)))
sents = re.split(r'(?<=[.!?])\s+(?=[A-Z])', t); k = 0
for s in sents:
    if any(w.lower() in s.lower() for w in words):
        print('*', s[:600]); k += 1
        if k >= n: break
