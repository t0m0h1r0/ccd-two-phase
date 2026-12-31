"""a.json（台本 a の --out）と b.json（台本 b の画面の JSON）を、段 2 で、元の表の 4.2 節の幅で照らす（比の行の幅 1e-4 は 4.2 節に無い足し）。"""
import json, sys
a, b = (json.load(open(p)) for p in sys.argv[1:3])
ng = kata = 0
def chk(name, ok, d):
    global ng
    ng += not ok; print(("合う  " if ok else "合わない  ") + name + "  " + d)
def near(name, x, y, w):
    if x is None and y is None:
        chk(name, True, "両方に無い")
    elif x is None or y is None:
        global kata
        kata += 1; print(f"片方だけ  {name}  a={x} / b={y}")
    else:
        d = abs(x - y); chk(name, d <= w, f"差 {d:.1e}（幅 {w:.0e}）")
chk("走りの名", sorted(a["hashiri"]) == sorted(b["runs"]) and len(b["runs"]) == 14, f'{len(a["hashiri"])} / {len(b["runs"])}')
for m in sorted(a["hashiri"]):
    x, y = a["hashiri"][m], b["runs"][m]
    chk(m + " 札", x["fuda"] == "読める" and y["state"] == "OK" and not y["why"], f'{x["fuda"]} / {y["state"]}・{y["label"]}')
    chk(m + " 行 2", x["gyou2"] == [] and y["rows"] == [], f'{x["gyou2"]} / {y["rows"]}')
    near(m + " a の数", x["a"].__len__() if isinstance(x["a"], list) else None, len(y["a"]) if isinstance(y["a"], list) else None, 0)
    near(m + " a(t)", max(abs(p - q) for p, q in zip(x["a"], y["a"])), 0.0, 1e-10)
    for k, l, w in (("E", "E", 1e-8), ("omega", "freq_off", 1e-7), ("gensui", "decay_off", 1e-7), ("a0_hazure", "a0_off", 1e-10), ("menseki", "area_drift", 1e-10), ("F_a", "F_a", 1e-12)):
        near(f"{m} {k}", x.get(k), y.get(l), w)
    s = x.get("sen11_naigai"); t = y.get("line11")
    if s is not None or t is not None:
        chk(m + " 線 11", t is not None and s == t["freq"] == t["decay"], f"{s} / {t}")
near("a_答", max(abs(p - q) for p, q in zip(a["a_kotae"], b["a_answer"])), 0.0, 1e-10)
keys = sorted(a["tani"]); chk("単位の数", len(keys) == len(b["units"]) == 6, f'{len(keys)} / {len(b["units"])}')
for k in keys:
    x = a["tani"][k]; i, j = k.split(":"); n = f"10t_pos{i}_d{j}d{int(j)+1}"; y = b["units"][n]
    near(n + " Delta_i", x["A"], y["delta"][0], 1e-9); near(n + " Delta_i+1", x["B"], y["delta"][1], 1e-9)
    near(n + " F", x["F"], y["F"], 1e-12)
    near(n + " 比", x["hi_no_kazu"], y["ratio"], 1e-4)
    chk(n + " 語", x["go"] == y["inout"] == "合格", f'{x["go"]} / {y["inout"]}・{y["label"]}')
chk("組の語", a["kumi"] == "線の内" and not b["group"]["unworded_units"] and not b["group"]["row2_units"] and not b["group"]["fails"], a["kumi"])
chk("(イ)・G4", a["i"] == b["group"]["i"] and a["G4"] == b["group"]["G4"], f'{a["i"]}・{a["G4"]} / {b["group"]["i"]}・{b["group"]["G4"]}')
chk("y1 の対", len(a["y1_tsui"]) == len(b["group"]["y1_diff"]) == 18 and all(p["onaji"] for p in a["y1_tsui"]) and all(q[2] <= 1e-10 for q in b["group"]["y1_diff"]) and not a["y1_wakare"], f'{len(a["y1_tsui"])} / {len(b["group"]["y1_diff"])}')
g = b["group"]
chk("台本の SHA・設定・点の表の別れ", not (a["sha_wakare"] or a["hajime_wakare"] or g["sha_differs"] or g["setting_differs"] or g["tenhyou_differs"]), "無し")
chk("FAIL・INVALID・NOT RUN・読めない・P へ", not (a["FAIL"] or a["INVALID"] or a["NOT_RUN"] or a["yomenai"] or g["to_P"]), f'a の chui {a["chui"]}')
print("合わない数", ng); print("片方の台本だけが出す数（照らせない）", kata)
