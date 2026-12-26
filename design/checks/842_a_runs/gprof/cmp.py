import json, sys
f = lambda x: [w for y in (x.values() if isinstance(x, dict) else x if isinstance(x, list) else [x]) for w in (f(y) if isinstance(y, (dict, list)) else [y])]
for d in sys.argv[1:]:
    A = [json.loads(l) for l in open(d + "/gate.jsonl")]; B = [json.loads(l) for l in open(d + "/fastgate.jsonl")]; assert [a["k"] for a in A] == [b["k"] for b in B]; r = {}
    for a, b in zip(A, B):
        for k in a: r.setdefault(k, []).extend((u == v, abs(u - v), abs(u - v)/max(abs(u), 1e-300), abs(u)) for u, v in zip(f(a[k]), f(b[k])))
    print(d.split("/")[-1], "steps", len(A)); [print(f"  {k:9s}", "same bits, every step" if all(q[0] for q in v) else f"differs: largest absolute {max(q[1] for q in v):.1e}, relative {max(q[2] for q in v):.1e} (values up to {max(q[3] for q in v):.1e})") for k, v in r.items()]
