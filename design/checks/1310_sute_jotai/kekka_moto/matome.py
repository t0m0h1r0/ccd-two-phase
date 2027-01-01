"""#1310：3 本の sute.json を、鍵 × 判定か参考かの「捨ての数の和・捨てた長さの最大・捨てが在る歩の数」にまとめる（読むだけ）"""
import json, hashlib
D = "<数えの出力の置き場>/"
for n in ("S0_l_24_1", "MA_l_24_1", "P0_l_24_1"):
    b = open(D + n + "/sute.json", "rb").read(); q = json.loads(b); h = q["head"]
    print(n, "done", h["done"], "last", h["last_step"], "rows", len(q["rows"]), "jotai", h["jotai_sha256"][:8], "sute", hashlib.sha256(b).hexdigest())
    for k in ("p", "cp", "cq", "cross", "pieces"):
        for j in (True, False):
            r = [x for x in q["rows"] if x[1] == k and x[2] == j]; s = sum(x[3] for x in r)
            print(f"  {k} judged={j} sum={s} max={max(x[4] for x in r)} steps={sum(x[3] > 0 for x in r)}")
