"""978: copy opened values and run heads from the record files into small CSV/JSON. Reads only; computes no new physics.
usage: collect.py RUN_PLACE REPO OUTDIR NAME   (RUN_PLACE = the runner's place of runs; NAME = ledger name, unused)"""
import sys, os, json, glob, hashlib
A, REPO, OUT = sys.argv[1:4]
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()

# 1. g7: D(t) only (kin/surf/dumax/dcurve of the same record are not copied)
for tag in ('1e-3', '1e-6'):
    src = '%s/g7/runs_%s/D.jsonl' % (A, tag)
    rows = [json.loads(l) for l in open(src)]
    with open('%s/g7_D_%s.csv' % (OUT, tag), 'w') as f:
        f.write('k,run,D\n')
        for r in rows: f.write('%d,%s,%r\n' % (r['k'], r['run'], r['D']))
    for run in ('pl', 'ps'):
        d = [r['D'] for r in rows if r['run'] == run]
        print('g7', tag, run, 'rows', len(d), 'D0 %.3e max/D0 %.6f end/D0 %.4g' % (d[0], max(d)/d[0], d[-1]/d[0]))
    print('g7', tag, 'source sha256', sha(src))

# 2. ginrun grid 48, first 6 steps: gate in the run (log) against the gate script on the saved states (gate.jsonl); same arithmetic as cmpg.py
def flat(x):
    for y in (x.values() if isinstance(x, dict) else x if isinstance(x, list) else [x]):
        if isinstance(y, (dict, list)): yield from flat(y)
        else: yield y
log, ref = A + '/ginrun/r48/log', A + '/ginrun/r48/gate.jsonl'
G = [q['rec']['gate'] for q in map(json.loads, open(log)) if 'rec' in q and q['rec']['k']]
R = {q['k']: q for q in map(json.loads, open(ref))}
with open(OUT + '/ginrun_48_6steps.csv', 'w') as f:
    f.write('quantity,max_gate_script,max_in_run,max_abs_diff,max_rel_diff\n')
    for k in R[1]:
        if k == 'k': continue
        v = [(u, w) for g in G for u, w in zip(flat(g[k]), flat(R[g['k']][k]))]
        f.write('%s,%r,%r,%r,%r\n' % (k, max(w for u, w in v), max(u for u, w in v), max(abs(u - w) for u, w in v), max(abs(u - w)/max(abs(w), 1e-300) for u, w in v)))
        print('ginrun', k, 'rel %.1e abs %.1e' % (max(abs(u - w)/max(abs(w), 1e-300) for u, w in v), max(abs(u - w) for u, w in v)))
print('ginrun steps', len(G), 'log sha256', sha(log), 'gate sha256', sha(ref))

# 3. heads of the run logs: settings and SHA-256 of the files each run read (first line only; no measured value)
main = {}
for p in sorted(glob.glob(REPO + '/crest/**/*.py', recursive=True)): main.setdefault(sha(p), os.path.relpath(p, REPO))
# in a head the key 'ta.py' is the label of the entry script of the run, not a file name; files are matched by SHA-256 only
runs = sorted(glob.glob(A + '/cstop/runs/*/log') + glob.glob(A + '/g7/runs_1e-*/*/log') + glob.glob(A + '/kink/runs/*/log') + glob.glob(A + '/kink/runs/[_0-9]*/*/log') + glob.glob(A + '/lad/runs/*/log') + glob.glob(A + '/ginrun/r*/log'))
keys = ('N', 'Nc', 'M', 'steps', 'r', 'mmu', 'rho', 'mu', 'shift', 'NTH', 'CQ', 'tau', 'center', 'build', 'stop', 'pert')
table, heads, skipped = {}, {}, []
for p in runs:
    name = os.path.relpath(os.path.dirname(p), A)
    try: h = json.loads(open(p).readline())['head']
    except (ValueError, KeyError): skipped.append(name); continue
    fs = {}
    for fn, s in h.get('sha256', {}).items():
        table.setdefault(fn, {})[s[:16]] = 'same bytes as ' + main[s] if s in main else 'not in main'
        fs[fn] = s[:16]
    heads[name] = dict({k: h[k] for k in keys if k in h}, files=fs)
sets = []
for name, h in heads.items():
    fs = h.pop('files')
    if fs not in sets: sets.append(fs)
    h['file_set'] = sets.index(fs)
with open(OUT + '/run_heads.json', 'w') as f:
    json.dump(dict(files=table, file_sets=sets, runs=heads, no_head=skipped), f, ensure_ascii=False, separators=(',', ':'), sort_keys=True)
print('heads', len(heads), 'file sets', len(sets), 'no head', skipped)
for fn in sorted(table):
    if any(v == 'not in main' for v in table[fn].values()): print('  ', fn, table[fn])
