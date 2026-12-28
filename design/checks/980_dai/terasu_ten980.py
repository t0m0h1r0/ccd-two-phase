"""点の数の直しの前と後で、全部の本の環境変数と物性が同じかを照らす（何も流さない）。python terasu_ten980.py 前の 980_dai 後の 980_dai [組の名 …：替わってよい組（例 MA MC）]
どちらの木でも、その木の kotei980.py（在れば wb980.py も）を、その木の tameshi_kazu.json を重ねて読む。段 3〜5 と W・B の名も手で並べる（この木に無い名は、両方で無い事を見る）。"""
import sys, os, json, subprocess
C = r'''import sys, os, json; sys.path.insert(0, sys.argv[1]); import kotei980 as KO
X = KO.cross; W = [f"W_{d}_{n}_{p}{q}" for d in "lh" for n in (24, 36, 48) for p in "123" for q in ("", "_60", "_120", "_240")]; N = X(KO.KINDS, "lh", [24, 36, 48, 60], "123") + W; o = {}
def yomu(mark, N):
    for n in N:
        try: k = KO.Kazu(sys.argv[1] + "/tameshi_kazu.json"); o[mark + n] = [KO.env(k, n), k.bussei(n)]
        except (SystemExit, Exception) as e: o[mark + n] = type(e).__name__ + " " + str(e)[:60]
yomu("", N)
if os.path.exists(sys.argv[1] + "/wb980.py"): import wb980; yomu("wb:", W + X(["B"], "lh", [24, 36, 48], "123"))
print(json.dumps(o))'''
assert all(os.path.exists(d + "/kotei980.py") for d in sys.argv[1:3]), "980_dai の道でない"
q = [json.loads(subprocess.run([sys.executable, "-B", "-c", C, os.path.abspath(d)], capture_output=True, text=True, check=True).stdout) for d in sys.argv[1:3]]; a, b = q; yoi = sys.argv[3:]; kumi = lambda n: n.split(":")[-1].split("_")[0]
bad = [n for n in sorted({*a, *b}) if a.get(n) != b.get(n) and kumi(n) not in yoi]; ka = [n for n in sorted({*a, *b}) if a.get(n) != b.get(n) and kumi(n) in yoi]; yomeru = {}
for n, v in b.items(): yomeru.setdefault(kumi(n), [0, 0, set()]); y = yomeru[kumi(n)]; y[isinstance(v, str)] += 1; isinstance(v, str) or y[2].add(v[1]["ten"])
print("組：数えた名・読めない名・点の数（後）  " + "、".join(f"{k} {v[0]}・{v[1]}・{sorted(v[2])}" for k, v in yomeru.items())); hoka = [n for n in ka if isinstance(a[n], str) or isinstance(b[n], str) or {k for i in (0, 1) for k in a[n][i] if a[n][i][k] != b[n][i][k]} != {"NTH", "ten"}]
print(f"名 {len(a)}・{len(b)}、替わってよくない名の違い {len(bad)}、替わった名 {len(ka)}（NTH と点の数のほかも違う物 {len(hoka)}）", *bad[:10], *hoka[:10], sep="\n"); sys.exit(bool(bad or hoka))
