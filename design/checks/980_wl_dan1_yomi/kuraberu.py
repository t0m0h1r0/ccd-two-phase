"""a.json（台本 a の --out）と b.txt（台本 b の画面の JSON）を、元の表の 4.2 節の幅で照らす。"""
import json, sys
a = json.load(open(sys.argv[1])); t = open(sys.argv[2]).read(); b = json.JSONDecoder().raw_decode(t[t.index("{"):])[0]
ng = 0
def chk(name, ok, d):
    global ng
    ng += not ok; print(("合う  " if ok else "合わない  ") + name + "  " + d)
chk("走りの名", sorted(a["hashiri"]) == sorted(b["runs"]), str(sorted(a["hashiri"])))
for m in sorted(a["hashiri"]):
    x, y = a["hashiri"][m], b["runs"][m]
    chk(m + " 札", (x["fuda"] == "読める") == (y["state"] == "OK") and not y["why"], f'{x["fuda"]} / {y["state"]}・{y["label"]}')
    chk(m + " 行 2", x["gyou2"] == [] and y["rows"] == [], f'{x["gyou2"]} / {y["rows"]}')
    d = max(abs(p - q) for p, q in zip(x["a"], y["a"])); chk(m + " a", len(x["a"]) == len(y["a"]) == 16 and d <= 1e-10, f"差 {d:.1e}")
    for k, l, w in (("E", "E", 1e-8), ("omega", "freq_off", 1e-7), ("gensui", "decay_off", 1e-7), ("a0_hazure", "a0_off", 1e-10), ("menseki", "area_drift", 1e-10)):
        d = abs(x[k] - y[l]); chk(f"{m} {k}", d <= w, f"差 {d:.1e}（幅 {w:.0e}）")
d = max(abs(p - q) for p, q in zip(a["a_kotae"], b["a_answer"])); chk("a_答", d <= 1e-10, f"差 {d:.1e}")
chk("台本の SHA・始めの状態の別れ", not a["sha_wakare"] and not a["hajime_wakare"] and not b["group"]["sha_differs"] and not b["group"]["setting_differs"] and not b["group"]["tenhyou_differs"], "無し")
chk("FAIL・INVALID・NOT RUN・読めない", not (a["FAIL"] or a["INVALID"] or a["NOT_RUN"] or a["yomenai"]) and not b["group"]["to_P"], f'a の chui {a["chui"]}')
print("合わない数", ng)
