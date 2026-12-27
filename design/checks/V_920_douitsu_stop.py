"""停止の量と線だけを照らす（V #920 の方式の同一性）。誤差の欄は読まない：行から "stop" と "lines" の {…} だけを字で切り出す。
python3 -I V_920_douitsu_stop.py LOG ... : 走りごとに 歩の数、量ごとの 最大 ÷ 線、Θ の測りの回数の最大（写しは、これより 1 少ない）"""
import json, re, sys
for p in sys.argv[1:]:
    lines, cq, top, n, it, over = None, None, {}, 0, 0, 0
    for l in open(p, encoding="utf-8"):
        if l.startswith('{"lines"'):
            d = json.loads(l); lines, cq = d["lines"], d["CQ"]; continue
        m = re.search(r'"stop": (\{[^{}]*\})', l)
        if not m: continue
        s = json.loads(m.group(1)); n += 1
        for k, v in s.items():
            if k == "theta_it": it = max(it, max(len(q) for q in v)); continue
            if k.endswith("_it"): continue
            top[k] = max(top.get(k, 0.), v/lines[k]); over += not v <= lines[k]
    print(p.split("/")[-2], "steps", n, "CQ", cq, "max/line", {k: round(v, 4) for k, v in sorted(top.items())}, "over", over, "theta measurements <=", it)
