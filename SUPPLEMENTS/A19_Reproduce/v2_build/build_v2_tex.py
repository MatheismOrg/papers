"""Builds the LaTeX source of A19 version 2 from version 1's, with the same replacements as build_v2.py.
Usage (from the repository root): python3 SUPPLEMENTS/A19_Reproduce/v2_build/build_v2_tex.py"""
import re
D = 'SUPPLEMENTS/A19_Reproduce/v2_build/'; P = 'SUPPLEMENTS/A19_Reproduce/paper_tex/'
SRC = P + 'A19_Dark_Matter_in_One_Formula.tex'; OUT = P + 'A19_STASH_v2.tex'
t = open(SRC, encoding='utf-8').read()
def tex(s):
    s = re.sub(r'^### (.*)$', '\x01\\1\x02', s, flags=re.M); s = re.sub(r'^## (.*)$', '\x03\\1\x02', s, flags=re.M)
    s = s.replace('\\', '\\textbackslash{}').replace('&', '\\&').replace('_', '\\_').replace('%', '\\%').replace('#', '\\#')
    s = re.sub(r'(https?://[^\s)]+[^\s).,])', lambda m: '\\url{' + m.group(1).replace('\\_', '_').replace('\\&', '&').replace('\\%', '%').replace('\\#', '#') + '}', s)
    s = re.sub(r'\^(-?\d+)', r'\\textsuperscript{\1}', s).replace('\u00d7', '\\ensuremath{\\times}')
    s = re.sub(r'\*\*(.+?)\*\*', r'\\textbf{\1}', s); s = re.sub(r'\*(.+?)\*', r'\\textit{\1}', s)
    s = s.replace('\x01', '\\subsection*{').replace('\x03', '\\section*{').replace('\x02', '}')
    return s
rd = lambda f: tex(open(D + f, encoding='utf-8').read().strip())
def rep(old, new):
    global t
    assert t.count(old) == 1, (t.count(old), old[:70]); t = t.replace(old, new)
def para(start):
    m = re.search(re.escape(start) + r'[^\n]*', t); assert m, start; return m.group(0)
OLD = 'Dark Matter in One Formula (STASH) Beats or Matches MOND and Standard Halos at Every Scale from Dwarfs to Clusters, Fitted on Disk Galaxies'
NEW = 'Dark Matter in One Formula (STASH): A Star-Traced, Abundance-Switched Halo Tested from Dwarfs to Clusters'
assert t.count(OLD) == 2; t = t.replace(OLD, NEW)
rep('\\date{}', '\\date{Version 2, December 2026}')
rep(para('One formula for the missing mass of galaxies, with five numbers fitted on disk galaxies and one threshold set on published lensing masses, predicts the accelerations of 310 galaxies and clusters, across nine decades'), rd('abstract.md'))
rep(para('One formula for the missing mass of galaxies, fitted only on disk galaxies and published data, matches or beats'), rd('intro1.md'))
rep('and lists what remains with ten hashed forecasts. Section 7 is a warning', 'and lists what remains with ten hashed forecasts. Section 6.7 reports the tests made since the first version of this paper, most of them on data it did not use, and Section 6.8 an exploratory variant with lighter halos. Section 7 is a warning')
rep('\n\\section*{3. Halos traced by starlight}', '\n' + rd('methods_llm.md') + '\n\n\\section*{3. Halos traced by starlight}')
rep('\\section*{6. One formula for every scale}', '\\section*{6. One formula from dwarfs to clusters}')
rep('\\subsection*{6.3 Against MOND and standard halos at every scale}', '\\subsection*{6.3 Against MOND and standard halos, scale by scale}')
rep('\n\\section*{7. Why cluster benchmarks at overdensity radii are circular}', '\n' + rd('section67.md') + '\n\n\\section*{7. Why cluster benchmarks at overdensity radii are circular}')
c = para('One formula for the missing mass of galaxies, STASH, with five numbers fitted on disk galaxies and one threshold set on published lensing masses, predicts the accelerations of 310 galaxies and clusters to within their measurement errors, and matches or beats')
old = 'and matches or beats both MOND and standard dark-matter halos at every scale tested, from dwarf galaxies to clusters and lensing, and over all rotation-curve points.'
assert c.count(old) == 1
rep(c, c.replace(old, 'and on each of the six dynamical scales of the benchmark its error is the lowest of the three accounts compared, or within 0.004 dex of the lowest.') + ' ' + rd('conclusion_add.md'))
rep('Every score is a prediction for systems left out of the fit.', 'Every benchmark score is a prediction for systems left out of the fit; summaries computed after the results are marked as such where they appear.')
rep('and the formula has the lower error on 185 and 183 of the systems.', 'and the formula has the lower error on 185 and 183 of the systems. Against the lower-error rival chosen row by row after the results (MOND on disks, standard halos on the other five rows of Table 8), the pooled error is 0.251 dex and the formula is 12 percent lower; the dwarfs supply nearly all of that margin, and without them the three accounts lie within 1 percent of one another.')
rep('(commit 8d299ca of 1 December 2026)', '(commit 8d299ca of 1 December 2026 for the first version; the tests of Sections 6.7 and 6.8 are in the folder one\\_formula, each in a folder named by its step, with its plan and the hash taken before scoring)')
rep('The author takes full responsibility for the content.', rd('ack_add.md') + ' The author takes full responsibility for the content.')
rep('\n\\section*{References}\n', '\n' + rd('changes.md') + '\n\n\\section*{References}\n')
head, rest = t.split('\\setlength{\\parskip}{3pt}\n', 1); refs, tail = rest.split('\n\\endgroup', 1)
items = [x.strip() for x in refs.strip().split('\n\n') if x.strip()] + [x.strip() for x in rd('refs_new.md').split('\n\n') if x.strip()]
assert len(set(i[:70] for i in items)) == len(items)
items.sort(key=lambda s: re.sub(r'[^a-z0-9 ]', '', s.lower().replace('\u015b', 's').replace('\\&', '')))
t = head + '\\setlength{\\parskip}{3pt}\n\n' + '\n\n'.join(items) + '\n\n\\endgroup' + tail
open(OUT, 'w', encoding='utf-8').write(t); print('refs', len(items))
