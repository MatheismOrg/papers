"""SA73 T242 (PROTOCOL_T242.txt): T173's KiDS rescore at the direct-ladder steps. Executes score173.py up to its first
kids_eval call (definitions, host profiles; nothing written), then evaluates the steps.
Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t242_t173_kids/kids242.py"""
import json, io, contextlib
src = open('t173_sparc_scale/score173.py').read(); src = src[:src.index("res['kids_T170_primary'] = kids_eval(0.)")]
N = {'__name__': 's173'}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, 't173_sparc_scale/score173.py', 'exec'), N)
out = {}
for lab, s in (('T170 primary (0, T173 reproduced)', 0.), ('T173 SPARC scale (+0.177, reproduced)', 0.177), ('direct, elpetro route (+0.062)', 0.062), ('direct, Sersic route (+0.068)', 0.068)):
    out[lab] = N['kids_eval'](s); print(lab, json.dumps(out[lab]), flush=True)
json.dump(out, open('t242_t173_kids/res242.json', 'w'), indent=1)
