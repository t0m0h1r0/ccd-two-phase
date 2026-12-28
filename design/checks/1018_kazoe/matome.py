"""matome.py OUT [OUT ...]: the tables of kami.md from OUT/kazoe.jsonl (one per grid). Standard library only."""
import sys, json
JUDGED = ("荷重の点", "Θ の標本", "求積点（flow）", "求積点（行列）", "他")
def load(d):
    L = [json.loads(l) for l in open(d + "/kazoe.jsonl")]; return L[0]["head"], [q["mark"] for q in L if "mark" in q], [q["drop"] for q in L if "drop" in q]
def agg(rows, keys, sums, maxs):
    o = {}
    for r in rows:
        k = tuple(r[q] for q in keys); a = o.setdefault(k, dict(steps=set(), hit=set(), **{q: 0 for q in sums}, **{q: 0.0 for q in maxs})); a["steps"].add(r["step"])
        for q in sums: a[q] = None if a[q] is None or r[q] is None else a[q] + r[q]
        for q in maxs: a[q] = max(a[q], r[q])
        if r.get("marked_evals", r.get("dropped", 0)): a["hit"].add(r["step"])
    return o
fmt = lambda v: "-" if v is None else f"{v:.3e}" if isinstance(v, float) else str(v)
def table(title, cols, body):
    print(f"\n### {title}\n\n| " + " | ".join(cols) + " |\n|" + " --- |"*len(cols))
    for r in body: print("| " + " | ".join(fmt(v) for v in r) + " |")
runs = [load(d) for d in sys.argv[1:]]
for h, marks, drops in runs:
    print(f"\n## 格子 {h['N']}（最後の歩 {h['last_step']}・終わりまで {h['done']}・スレッド {h['threads']}" + ("・試し（歩の数の表を足した）" if h["trial_t12"] else "") + "）")
    for title, tags in (("表 1　U5：荷重の点と Θ の標本（判定に入れる）", ("荷重の点", "Θ の標本")), ("表 1b　U5：求積点ほか（判定に入れる）", ("求積点（flow）", "求積点（行列）", "他")), ("表 3　参考：診断の評価（判定に入れない）", ("診断（flow）", "診断（直の評価）"))):
        o = agg([r for r in marks if r["tag"] in tags], ("tag", "site", "ph"), ("groups", "calls", "points", "marked_evals", "marked_points", "weight_sum", "mask_mismatch"), ("zero_psi_max", "zero_vel_max"))
        table(title, ["点の種類", "呼び出しの所", "相", "歩の数", "印の出た歩", "呼び出し", "点（組ごとの和）", "印（評価の延べ）", "印の点", "重みの和", "0 と読んだ Ψ 基底の最大", "同 速度基底の最大", "印の照らしの不一致"], [[*k, len(a["steps"]), len(a["hit"]), a["calls"], a["points"], a["marked_evals"], a["marked_points"], a["weight_sum"], a["zero_psi_max"], a["zero_vel_max"], a["mask_mismatch"]] for k, a in sorted(o.items())])
    o = agg(drops, ("line", "site"), ("calls", "evaluated", "dropped", "crossed", "invariant_broken"), ("longest_dropped",))
    table("表 2　U4 と cut.py：短い区間・片・浅い交点の捨て（判定に入れる。cut.py の 2 行の読みの字は V 検証が見てから流す）", ["捨ての行", "呼び出しの所", "歩の数", "捨ての出た歩", "呼び出し", "調べた区間", "捨てた数", "捨てた大きさの最大", "うち線を越えていた数（浅い交点）", "数の照らしの破れ"], [[*k, len(a["steps"]), len(a["hit"]), a["calls"], a["evaluated"], a["dropped"], a["longest_dropped"], a["crossed"], a["invariant_broken"]] for k, a in sorted(o.items())])
    j = [r for r in marks if r["tag"] in JUDGED]
    print(f"\n判定の対象の和：印（評価の延べ）{sum(r['marked_evals'] for r in j)}、捨てた数 {sum(r['dropped'] for r in drops)}。参考（診断）の印 {sum(r['marked_evals'] for r in marks if r['tag'] not in JUDGED)}。印の照らしの不一致 {sum(r['mask_mismatch'] for r in marks)}、数の照らしの破れ {sum(r['invariant_broken'] for r in drops)}。")
