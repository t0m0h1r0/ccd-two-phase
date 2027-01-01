"""V の確かめ（#1037 段 2）：verdict を、自分で書いた作り物の JSON で試す。数は全部、作り物。計算（hakaru）は呼ばない。"""
import contextlib, hashlib, importlib.util, io, json, os, sys
DAI, BASHO = sys.argv[1], sys.argv[2]
SHA = hashlib.sha256(open(DAI, "rb").read()).hexdigest(); assert SHA == "f6d928d6f017b11c12ebf68b87a18d5cce3202c8828c53212fc96a25cfad7b6a"
sp = importlib.util.spec_from_file_location("dai", DAI); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); m.hakaru = None
K = ("ε_丸", "ε_反", "ε_求", "ε_切", "Q_Ⅰ"); A, W, Y = "0 でない", "0 と分けられない", "読めない"
def e(v=1., **k): return {**dict.fromkeys(K, v), **k}
def j(n, hon=None, gy=None, **k):
    d = {"動き": "honban", "N": n, "台本": SHA, "状態": "読めた", "距離_割るh": {"a": 1.}, "門と対照": [{"名": "g", "成": True, "側": "Q"}, {"名": "gn", "成": True, "側": "Qn"}] if gy is None else gy, "本番": {"Q": 100., "ε の項": e(), "Q_n": 90., "ε_n の項": e(), **(hon or {})}}
    d.update(k); return {a: b for a, b in d.items() if b != "KESU"}
inf, nan = float("inf"), float("nan"); g = lambda **k: [{"名": "g", "成": True, "側": "Q", **k}]
C = [("基", j(24), j(36), A, A), ("Q=inf", j(24, dict(Q=inf)), j(36), Y, Y), ("Q=nan", j(24), j(36, dict(Q=nan)), Y, Y), ("Q 負", j(24, dict(Q=-100.)), j(36), Y, Y), ("Q=True", j(24, dict(Q=True)), j(36), Y, Y), ("Q=0", j(24, dict(Q=0.)), j(36), Y, Y),
     ("ε の項が 4 つ", j(24, {"ε の項": {k: 1. for k in K[:4]}}), j(36), Y, Y), ("ε の項が負", j(24, {"ε の項": e(1., ε_切=-50.)}), j(36), Y, Y), ("ε の和があふれる", j(24, {"ε の項": e(1e308)}), j(36), Y, Y),
     ("成 が字", j(24, gy=g(成="true")), j(36), Y, Y), ("成 が無い", j(24, gy=[{"名": "g", "側": "Q"}]), j(36), Y, Y), ("側 が無く外れ", j(24, gy=[{"名": "g", "成": False}]), j(36), Y, Y), ("門の行が空", j(24, gy=[]), j(36), Y, Y),
     ("36 に 24 の写し", j(24), j(24), Y, Y), ("状態だけ「読めない」", j(24), j(36, 状態="読めない"), Y, Y), ("本番が無い", j(24, 本番="KESU"), j(36), Y, Y), ("24 も 36 も無い", None, None, Y, Y), ("24 だけ無い", None, j(36), Y, Y),
     ("片方が線の下で片方の門が外れ", j(24, dict(Q=1.)), j(36, gy=g(成=False)), Y, Y), ("Q は成り Q_n=nan、もう片方は Q_n が線の下", j(24, dict(Q_n=nan)), j(36, dict(Q_n=1.)), A, Y),
     ("ε_n が全部 0", j(24, {"ε_n の項": e(0.)}), j(36), A, Y), ("ε が全部 0（Q の側）", j(24, {"ε の項": e(0.)}), j(36), "?", "?"), ("ε_丸・ε_反・ε_求・ε_切 が 0（Q の側）", j(24, {"ε の項": {**e(0.), "Q_Ⅰ": 1e-12}}), j(36), "?", "?"),
     ("距離の記録が無い", j(24, 距離_割るh="KESU"), j(36), A, A), ("距離が nan", j(24, 距離_割るh={"a": nan}), j(36), A, A), ("10ε の 1 つ上", j(24, dict(Q=50.00000000000001)), j(36), A, A), ("10ε ちょうど", j(24, dict(Q=50.)), j(36), W, A)]
bad = 0
for i, (na, a, b, wq, wn) in enumerate(C):
    d = os.path.join(BASHO, f"{i:02d}"); os.makedirs(d)
    for n, q in ((24, a), (36, b)):
        if q is not None: json.dump(q, open(os.path.join(d, f"{n}.honban.json"), "w", encoding="utf-8"), ensure_ascii=False)
    with contextlib.redirect_stdout(io.StringIO()): m.verdict(d)
    v = json.load(open(os.path.join(d, "verdict.json"), encoding="utf-8")); G = v["語"]; q, n = G["Q"]["語"], G["Q_n"]["語"]; ok = (wq in ("?", q)) and (wn in ("?", n)); bad += not ok
    print("当たり" if ok else "外れ  ", na, "| Q:", q, "| Q_n:", n, "| 距離で落とした" if v["距離が線より小さい所"] else "")
    try:
        with contextlib.redirect_stdout(io.StringIO()): m.verdict(d)
        print("  二度目が通った"); bad += 1
    except SystemExit: pass
print(len(C), "組、外れ", bad)
