"""試しが効く事：台本の字を 1 か所ずつ壊し、どれかの場合が外れるかを見る（最初の外れで止める）。python kiku.py 空の置き場"""
import os, sys, types

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yomi, dkyoku, tsukuru

BREAK = [
    ("線 12 の 1.001", "rhs = 1.001 * E[0] + acc", "rhs = 1.003 * E[0] + acc", "sen12_soto"),
    ("線 13 の 1e-9", "all(x <= 1e-9 for x in du)", "all(x <= 2e-9 for x in du)", "sen13_soto"),
    ("行 4 の 10000", "g4 = not s > E[0] / 10000", "g4 = not s > E[0] / 9000", "sumk_soto"),
    ("行 3 の 1000 倍", "if E[0] < 1000 * base:", "if E[0] < 500 * base:", "nashi_fu_ookii"),
    ("行 3 の絶対値", 'base = max(abs(v) for v in P0["E"])', 'base = max(P0["E"])', "nashi_fu_ookii"),
    ("頭の照らし", 'if h is not None and (h.get("ten")', 'if False and (h.get("ten")', "died_ten64"),
    ("died を先に", 'if L["died"] is not None or L["nonfin"]:', 'if L["nonfin"]:', "died"),
    ("横切り", "if mv >= 1 else", "if mv >= 0.5 else", "yokogiranai"),
    ("行 6", "if up:", "if False:", "gyou6_fueru"),
    ("停止の線", "if not v <= lim[q]:", "if not v <= 3 * lim[q]:", "stop_koeta"),
    ("最後の歩の E_next", 'if k < M else (nx[1] if isinstance(nx, list) and len(nx) > 1 else None)',
     'if k < M else get(R.get(M), "kn", "before_U")', "sen12_saigo_soto"),
    ("切れでも有限でない数は FAIL", 'if L["died"] is not None or L["nonfin"]:', 'if L["died"] is not None or (L["nonfin"] and L["done"]):', "kire_yuugen"),
    ("頭の設定の違いは INVALID", 'if res["settei"]:\n        return fin("INVALID"', 'if False:\n        return fin("INVALID"', "settei_muL"),
    ("頭の設定の違いで組の語を付けない", 'if settei:\n        o["G7"]', 'if False:\n        o["G7"]', "settei_died"),
    ("同じ走りの cells の照らし", "elif not (isinstance(rc, list) and cells == rc):", "elif False:", "cells_kiroku_chigai"),
    ("状態の有限は欠け", "if nonfin:\n        miss.append", "if False:\n        miss.append", "nashi_joutai_nan"),
    ("壊れた行の線の欄は FAIL", "nonfin |= sen\n", "pass\n", "kire_kowareta_sen"),
    ("kazu の照らし", 'if h.get("kazu") is not None:', "if False:", "settei_kazu"),
    ("NTH を 2 重に数えない", 'del want["NTH"]', "pass", "ten64_NTH64"),
    ("NaN の欄が在る無しの走りも比べに使う", 'r["gyou"] not in ("頭", "設定", "NOT RUN")', 'r["gyou"] not in ("頭", "設定", 1, "NOT RUN")', "nashi_dual_nan"),
    ("E_next は 2 つめだけ", '\\[[^,\\]]*, *(?:-?Infinity|NaN)', '\\[[^\\]]*(?:Infinity|NaN)', "enext0_nan_kowareta"),
]


def main(out):
    out = os.path.abspath(out)
    assert not os.path.exists(out) or not os.listdir(out), "空の置き場が要る"
    dk = dkyoku.Dkyoku(yomi.REPO)
    m = tsukuru.Maker(out, "nise_", dk)
    for name in yomi.DAN[1] + yomi.DAN[2]:
        m.run(f"{out}/_moto/nise_{name}", name, {})
    src = open(yomi.__file__).read()
    cases = {c[0]: c for c in tsukuru.cases()}
    bad = 0
    for label, a, b, cname in BREAK:
        assert src.count(a) == 1, label
        y = types.ModuleType("yomi_kowashi")
        y.__file__ = yomi.__file__
        exec(compile(src.replace(a, b), "yomi_kowashi", "exec"), y.__dict__)
        _, dan, ch, want, g = cases[cname]
        if not os.path.exists(f"{out}/{cname}"):
            m.case(cname, ch)
        r = y.yomu(f"{out}/{cname}", dan, lambda *_: "nise", "nise_", dk)
        hazure = any(x["fuda"] != want.get(n, tsukuru.OK) for n, x in r["hashiri"].items()) or r["kami_no_go"]["G7"] != g
        bad += not hazure
        print("ok " if hazure else "BAD", label, "→", cname, "が外れる", flush=True)
    print(f"壊し {len(BREAK)}、見落とし {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
