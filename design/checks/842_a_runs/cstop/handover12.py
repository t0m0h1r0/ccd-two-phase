"""table of the time-order runs (1) and (2) for E: completeness, gates that are not results, hashes. No error value is printed."""
import json, hashlib, sys
h = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()[:12]; bad = 0
for d, S, N, r, M in [('k48_12','①',48,1000,12),('k48_24','①',48,1000,24),('k48_48','①',48,1000,48),('r1000_48','①',48,1000,96),('h24_6','②',24,100,6),('h24_12','②',24,100,12),('n24','②',24,100,24),('h24_48','②',24,100,48)]:
    L = [json.loads(l) for l in open(f'runs/{d}/log')]; H = L[0]['head']; R = [l['rec'] for l in L if 'rec' in l]; g = [json.loads(l)['k'] for l in open(f'runs/{d}/gate.jsonl')]; ln = next(l['lines'] for l in L if 'lines' in l)
    assert (H['N'], H['r'], H['M'], H['shift']) == (N, r, M, 0.); over = [x['k'] for x in R if 'stop' in x and any(x['stop'][q] > ln[q] for q in ln)]; ok = sorted(g) == list(range(1, M + 1)) and len(R) == M + 1 and any(l.get('done') for l in L); bad += not ok
    q = [x['ratio'] for x in R if 'ratio' in x]; print(f"| {S} | `{d}` | {N} | {r} | {M} | {len(g)} | {'成る' if ok else '**欠け**'} | {max(x.get('bad_w', 0) for x in R):g} | {len(over)} | {min(a[0] for a in q):.3f}〜{max(a[1] for a in q):.3f} | {h(f'runs/{d}/log')} | {h(f'runs/{d}/gate.jsonl')} |")
sys.exit(bad > 0)
