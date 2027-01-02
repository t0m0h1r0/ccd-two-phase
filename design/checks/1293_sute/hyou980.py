"""hyou980.py OUT ORIG K RC TREE_COMMIT KAZOE_COMMIT HASHIRU_COMMIT HYOU_COMMIT : after one counted run. Compares the SHA-256 of the state files of OUT with those of ORIG
(the files are not loaded), checks the step numbers, classifies the run by the failure table of README.md section 4, and writes OUT/hyou.md (table of 3.2 and words of 3.3).
From the log of the run only the keys head.ten, rec.k, done, paused are read; no value of the run is printed. Standard library only. Exit 0 passed, 1 rows (1)-(3), 2 not started."""
import sys, os, json, hashlib

OUT, ORIG, K, RC, TREE_COMMIT = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]; VERS = sys.argv[6:9]; NAME = os.path.basename(OUT.rstrip("/"))
# 3.1: (id, 事, 行, 単位, watch key)
ROWS = [("p", "①", "r3g.py 55（短い区間）", "箱の座標の幅", "p"), ("cp", "①", "r2space.py 119（短い区間）", "箱の座標の幅", "cp"), ("pieces", "②・③", "cut.py 47（曲線の片。②と③で同じ数、足さない）", "助変数の長さ", "pieces"),
        ("cq", "③", "r2space.py 200（弧長の行の短い片）", "助変数の長さ", "cq"), ("cross", "③", "cut.py 37（分けなかった浅い交点）", "線と端の値の差（箱の座標）", "cross"), ("snap", "③", "cut.py 39〜40（節点へ寄せた交点）", "線と節点の値の差（箱の座標）", "cross")]
ITEMS = [("① 短い区間の捨て", ("p", "cp")), ("② 曲線の片の捨て", ("pieces",)), ("③ 長さの側の捨て", ("cq", "pieces", "cross", "snap"))]

# words of 3.3 (as written in README.md)
W_NONE = "この走り（版・点の数）の歩 0〜320 の、数えた行では、短い区間・曲線の片・長さの側の捨ては起きなかった。印の付け違いは数えていないので、187 の仮定を字のとおりに当てられるとは書かない。"
W_12 = "起きた。この走りには、187 の求積の条件や【仮 12】を字のとおりには当てられない（187 の 8 節、#978 の行 18 の字）。次数への効きは言わない。"
W_3 = "起きた。この走りには 187 の定理の 4 次を言えない（#957 の字 A の外）。次数が落ちるとは言わない。"
W_15 = "線 `1e-15`（助変数）は、助変数が 8 以上の所では働き得ない（倍精度の目盛り。格子 24 は `N_c = 16`）。この 0 は、近い 2 点が無い事の証拠ではない。"
W_16 = "線 `1e-16`（座標）は、座標が 0.5 以上の所では働き得ない（重なりを除いた 2 点の差は 1.1e-16 以上）。この 0 は、近い 2 点が無い事の証拠ではない。"
W_NOT = "数えていない落とし：印の付け違い、`r3g.py` 35・42 行の近い点のまとめ、極値の虚部の篩い、内側の区間の飛ばし。"
W_18 = "行 18 の限りのうち、3 つの捨てを見たと言えるのは、数えた 3 本（版・点の数）だけ。ほかの本は今の字のまま。数えた本にも、印の付け違いと上の数えていない落としは残る。"
W_UNDER = "捨てた数は呼び出しごとの延べ（同じ区間を何度も数える）。`crossings` の調べた数は、単調片と走査した格子の値の組の数で、交点の数ではない。割合は言わない。"

def read_log(path):
    ten, last, tail = None, None, {}
    if not os.path.exists(path): return False, ten, last, tail
    for l in open(path):
        try: q = json.loads(l)
        except ValueError: break
        if "head" in q: ten = q["head"].get("ten")
        if "rec" in q: last = q["rec"]["k"]
        tail = {k: q[k] for k in ("done", "paused") if k in q}
    return True, ten, last, tail

def read_counts(path):
    if not os.path.exists(path): return []
    return [q["drop"] for q in map(json.loads, open(path)) if "drop" in q]

sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
def states():
    """(names that differ, names missing in OUT, names missing in ORIG, n = the last step up to which every state is there and equal; -1 if none)"""
    differ, miss_new, miss_orig, n, run = [], [], [], -1, True
    for i in range(K + 1):
        good = True
        for nm in ["s_%03d.npz" % i] + (["st_%03d.npz" % i] if i else []):
            a, b = os.path.join(OUT, nm), os.path.join(ORIG, nm)
            if not os.path.exists(a): miss_new.append(nm); good = False
            if not os.path.exists(b): miss_orig.append(nm); good = False
            if os.path.exists(a) and os.path.exists(b) and sha(a) != sha(b): differ.append(nm); good = False
        run = run and good
        if run: n = i
    return differ, miss_new, miss_orig, n

def judged(d):
    """3.1: every row is judged except (i) mondai980.py, (ii) kn980.py energy, (iii) crossings called directly by cell_points"""
    f, fun, _ = d["site"].split(":", 2)
    return not (f == "mondai980.py" or (f == "kn980.py" and fun == "energy") or (d["key"] == "cross" and d["via"] == "cell_points"))

def count(d, rid): return d["snapped"] if rid == "snap" else d["dropped"]
def occurred(d, rid): return d["snap_nonzero"] if rid == "snap" else d["dropped"]      # what "起きた" is said of
def size(d, rid): return d["snap_max"] if rid == "snap" else d["longest_dropped"]

have_log, TEN, LAST, TAIL = read_log(OUT + "/log")
DROPS = read_counts(OUT + "/kazoe.jsonl")
differ, miss_new, miss_orig, NMATCH = states()
complete = RC == 0 and LAST == K and (TAIL.get("done") is True if K == 320 else TAIL.get("paused") == K)
end = K if complete else LAST
present = {d["step"] for d in DROPS}
gap = [] if end is None else [i for i in range(end + 1) if i not in present]
broken = sum(d["invariant_broken"] for d in DROPS)

if RC == 3 or not have_log: CLASS = "前"
elif broken or gap or differ: CLASS = "①"
elif not complete: CLASS = "②"
elif miss_new or miss_orig: CLASS = "③"
else: CLASS = "通過"

def verdict_rows(upto=None):
    """per row of 3.1 over the judged records (upto: only steps <= upto): (number said of, number of steps, largest size)"""
    o = {}
    for rid, _, _, _, key in ROWS:
        sel = [d for d in DROPS if d["key"] == key and judged(d) and (upto is None or d["step"] <= upto)]
        hit = [d for d in sel if occurred(d, rid)]
        o[rid] = (sum(occurred(d, rid) for d in sel), len({d["step"] for d in hit}), max((size(d, rid) for d in hit), default=0.0))
    return o

def vacant(key):
    """steps 1..end at which the judged records of the watch looked at nothing"""
    if end is None: return 0
    seen = {d["step"] for d in DROPS if d["key"] == key and judged(d) and d["evaluated"] > 0}
    return sum(1 for i in range(1, end + 1) if i not in seen)

L = []; put = L.append
put(f"# {NAME}：捨ての数（#1293）")
put("")
put(f"歩の指定 K = {K}、走りの終了の値 {RC}、記録の済んだ歩 {LAST}、状態が一致した歩 n = {NMATCH}、照らしの区分 {CLASS}")
put(f"状態のファイル：違う {len(differ)}、新しい側に無い {len(miss_new)}、元に無い {len(miss_orig)}。歩の番号の抜け {len(gap)}、数の照らしの破れ {broken}")
put("")
cols = ["走り", "版", "点の数", "数えた歩の数", "行", "呼び元", "判定か参考か", "調べた数", "調べた数が 0 の歩の数", "捨てた数（寄せは、差が 0 でない数も）", "線を越えた数（浅い交点。参考）", "出た歩の数", "大きさの最大", "単位", "照らしの破れ", "台本 3 つの版（kazoe980.py・hashiru980.sh・hyou980.py）"]
put("| " + " | ".join(cols) + " |"); put("|" + " --- |"*len(cols))
for rid, _, label, unit, key in ROWS:
    groups = {}
    for d in DROPS:
        if d["key"] != key: continue
        f, fun, _ = d["site"].split(":", 2); who = f"{f}:{fun}" + (f" ← {d['via']}" if d["via"] else "")
        groups.setdefault((who, judged(d)), []).append(d)
    if not groups: groups = {("（呼ばれていない）", True): []}
    for (who, jd), g in sorted(groups.items()):
        n = sum(count(d, rid) for d in g)
        shown = f"{n}（差が 0 でない {sum(d['snap_nonzero'] for d in g)}、片の内 {sum(d['snap_inside'] for d in g)}）" if rid == "snap" else str(n)
        row = [NAME, TREE_COMMIT, TEN, len(present), label, who, "判定" if jd else "参考", sum(d["evaluated"] for d in g), vacant(key) if jd else "-", shown, sum(d["crossed"] for d in g) if rid == "cross" else "-",
               len({d["step"] for d in g if count(d, rid)}), "%.3e" % max((size(d, rid) for d in g), default=0.0), unit, sum(d["invariant_broken"] for d in g), "・".join(VERS)]
        put("| " + " | ".join(str(v) for v in row) + " |")
put("| " + " | ".join([NAME, TREE_COMMIT, str(TEN), str(len(present)), "印の付け違い：数えていない（定義と対照が要る）"] + ["-"]*10 + ["・".join(VERS)]) + " |")
put("")
put(W_UNDER)
put("「調べた数が 0 の歩の数」は、行ごと（呼び元を合わせた判定の記録）の歩 1 からの数。")
put("")

def detail(v): return f"起きた（数 {v[0]}、出た歩 {v[1]}、大きさの最大 {v[2]:.3e}）"
def record():
    """counts seen in a run that did not pass: kept in the failure record, not used in the words"""
    for rid, _, label, _, key in ROWS:
        for jd in (True, False):
            g = [d for d in DROPS if d["key"] == key and judged(d) == jd]
            n = sum(count(d, rid) for d in g)
            if n: put(f"- {label}（{'判定' if jd else '参考'}の記録）：{n}（差が 0 でない寄せ {sum(d['snap_nonzero'] for d in g)}）" if rid == "snap" else f"- {label}（{'判定' if jd else '参考'}の記録）：{n}")

put("## 読み")
put("")
if CLASS == "前":
    put("本を流していない（門・`run980.py` の照合・取り込みで止まった）。回り道をせず主へ。")
elif CLASS == "①":
    why = [s for s, c in (("数の照らしの破れ", broken), ("歩の番号の抜け", gap), ("状態のファイルの違い", differ)) if c]
    put(f"数を使わない（{'・'.join(why)}）。数も「在った」も語に使わない。")
    put(""); put("### 失敗の記録（見えた数。語に使わない）"); record()
elif CLASS == "②":
    put(f"数えていない（歩 {NMATCH} まで状態は一致）" if NMATCH >= 0 else "数えていない（どの歩の状態も一致を確かめていない）")
    if NMATCH >= 0:
        v = verdict_rows(NMATCH)
        hit = [(label, v[rid]) for rid, _, label, _, _ in ROWS if v[rid][0]]
        if hit:
            put(""); put(f"在った（歩 {NMATCH} までの照らしが通った分）")
            for label, x in hit: put(f"- {label}：{detail(x)}（歩 {NMATCH} まで）")
            if any(v[r][0] for r in ("p", "cp", "pieces")): put(f"{W_12}（歩 {NMATCH} まで）")
            if any(v[r][0] for r in ("cq", "pieces", "cross", "snap")): put(f"{W_3}（歩 {NMATCH} まで）")
    put(""); put("### 失敗の記録（走りの全部の記録。一致した歩より後の分を含む）"); record()
elif CLASS == "③":
    put("数を使わない。「元の走りと同じと確かめられなかった」")
    put(""); put("### 失敗の記録（見えた数。語に使わない）"); record()
elif K != 320:
    put(f"{K} 歩の照らしは通った。語はここでは出さない（320 歩の本で出す）。")
    put(""); put("### この 4 歩で見えた数"); record()
else:
    v = verdict_rows()
    state = {}
    for rid, _, label, _, key in ROWS:
        # README.md 4, P 8278943188: 捨てが出ていれば、空振りの行でも、行と事は「起きた」。「数えていない」は、捨てが 0 の空振りの行だけ。
        state[rid] = "起きた" if v[rid][0] else ("数えていない" if vacant(key) else "起きない")
        put(f"- {label}：{detail(v[rid]) if v[rid][0] else state[rid]}")
    put("")
    item = {}
    for label, ids in ITEMS:
        s = [state[r] for r in ids]
        item[label] = "起きた" if "起きた" in s else ("数えていない" if "数えていない" in s else "起きない")
        put(f"- {label}：{item[label]}")
    put("")
    if all(state[r] == "起きない" for r, *_ in ROWS): put(W_NONE)
    if any(state[r] == "起きた" for r in ("p", "cp", "pieces")): put(W_12)
    if any(state[r] == "起きた" for r in ("cq", "pieces", "cross", "snap")): put(W_3)
    if v["cq"][0] == 0 or v["pieces"][0] == 0: put(W_15)
    if v["cp"][0] == 0: put(W_16)
    empty = [label for _, _, label, _, key in ROWS if vacant(key)]
    if empty: put(f"空振りの行が在る（{'、'.join(empty)}）：失敗の記録に 1 行書く（起こし直さない）。")
put("")
put(W_NOT)
put(W_18)
put("前の失敗した回が在れば、語に「前の失敗した回で捨てが見えた（理由）」を添える（主）。")
text = "\n".join(L) + "\n"
os.makedirs(OUT, exist_ok=True)                                     # a refusal at the gate leaves no OUT
open(OUT + "/hyou.md", "w", encoding="utf-8").write(text); print(text)
sys.exit(0 if CLASS == "通過" else 2 if CLASS == "前" else 1)
