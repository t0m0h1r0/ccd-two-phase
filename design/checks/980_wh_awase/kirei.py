"""rows.json の場合を、場合の名の字で「全部の走りがきれい」に分けて数える（形の定めは 8194801811 の 1〜5）"""
import collections, json, os, re
R = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "rows.json")))
NAME = r"(?:[WB]_[lh]_48_\w+?)"
SEMAI = re.compile(r"無傷|無傷の \d+ 本|paused の行|resumed の行|同じ頭 2 本・間に歩が無い|停止の線の超え（(solve|map)）|y1 が 1e-12 だけ違う|y1 が幅のすぐ内.*|線 14 の外")      # 明らかにきれい
HIROI = re.compile(r"使わない歩の状態が(無い|壊れている)")          # 「要る状態」に使わない歩の分を含めなければきれい
def atoms(what):
    """(崩れの名, 終わり方) の並び。分けられない物は None"""
    if what.startswith("位置 "): return [("無傷", "終わった")]
    if what.startswith("組："):
        out = []
        for t in what[2:].split("／"):
            if t.startswith("位置 "): out.append(("無傷", "終わった")); continue
            m = re.fullmatch(NAME + r" (.*?)（(終わった|died|切れた)）", t)
            if m: out += [(a, m[2]) for a in m[1].split(" ＋ ")]; continue
            if re.fullmatch(NAME + r" (線 14 の外)", t): out.append(("線 14 の外", "終わった")); continue
            if re.fullmatch(NAME + r" (a の符号が替わらない|当てはめが収束しない)", t): out.append(("無傷", "終わった")); continue
            out.append((t, None))
        return out
    if re.fullmatch(NAME + r"：(線 14：.*|a の符号が替わらない|当てはめが収束しない)", what) or re.fullmatch(NAME + r"：符号が替わらず、線 15 の外", what): return [("無傷", "終わった")]
    m = re.fullmatch(NAME + r"：(.*?)（(終わった|died|切れた)）", what)
    if m: return [(a, m[2]) for a in m[1].split(" ＋ ")]
    m = re.fullmatch(r"入口：(無傷|同じ頭 2 本・間に歩が無い)|(無傷の \d+ 本)", what)
    if m: return [(m[1] or m[2], "終わった")]
    return [(what, None)]
def kirei(what, ok): return all(end == "終わった" and any(p.fullmatch(a) for p in ok) for a, end in atoms(what))
C = [r for r in R if r["s"] in ("Wh", "B")]
print("場合の行", len(R), "うち Wh・B", len(C), "語の割れ", sum(bool(r["d"]) for r in C))
for t, ok in (("要る状態＝走りが書く全部", (SEMAI,)), ("要る状態＝使う歩だけ", (SEMAI, HIROI))):
    K = [r for r in C if kirei(r["what"], ok)]
    print(f"{t}：{len(K)} 場合（Wh {sum(r['s'] == 'Wh' for r in K)}・B {sum(r['s'] == 'B' for r in K)}）、線の外・FAIL を含む物 {sum(r['x'].get('組') == '未達' for r in K)}、読む台本が落ちた {sum(r['ochi'] for r in K)}、語の割れ {sum(bool(r['d']) for r in K)}、入口の割れ {sum(bool(r['e']) for r in K)}")
    for r in K:
        if r["d"] or r["e"]: print("   割れ", r["s"], r["what"], r["d"], r["e"])
print("きれいに数えなかった場合のうち、割れの無い崩れの名（終わった走りだけ）：")
S = collections.defaultdict(lambda: [0, 0])
for r in C:
    a = atoms(r["what"])
    if len(a) == 1 and a[0][1] in ("終わった", None) and not kirei(r["what"], (SEMAI, HIROI)) and not r["d"]: S[a[0][0]][0] += 1
print("、".join(sorted(S)))
