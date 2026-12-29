"""D(t) の 1 歩の秒と値。引数 a|b"""
import os, sys, time, json, resource
W = os.path.dirname(os.path.abspath(__file__)); O = W + "/out"; ab = sys.argv[2]; T = time.process_time; H = f"{O}/b/x_jitsu/hon/nise_"; H36 = f"{O}/a/_base/nise_"
def p(*x): print(ab, *x, flush=True)
if ab == "b":
    sys.path.insert(0, W + "/tree_b/design/checks/980_g7_yomi_b"); import numpy as np, dkyoku
    dk = dkyoku.Dkyoku("<b の作業の木>")
    for n in ("PS", "PSe"):
        if n == "PSe": break
        t = T(); r = dk.one(H + "P0_l_24_1/s_320.npz", H + f"{n}_l_24_1/s_320.npz", 24, "l"); p(24, n, f"1 歩 {T() - t:.2f} 秒（空間 2 つを新しく作る）", {k: repr(v) for k, v in r.items()})
    t = T(); r = dk.one(H + "P0_l_24_1/s_320.npz", H + "PSe_l_24_1/s_320.npz", 24, "l"); p(24, "PSe（曲線 1 つだけ新しい）", f"{T() - t:.2f}", repr(r["D"]))
    c = np.load(H36 + "P0_h_36_1/s_720.npz")["c1"]; t = T(); dk.space(c, 36); s = T() - t; t = T(); r = dk.one(H36 + "P0_h_36_1/s_720.npz", H36 + "PS_h_36_1/s_720.npz", 36, "h"); e = T() - t; p(36, f"空間 1 つ {s:.2f}、残り {e:.2f} → 1 歩 {2*s + e:.2f} 秒", repr(r["D"]))
else:
    sys.path.insert(0, W + "/tree_a/design/checks/980_g7_yomi_a"); import d_g7a as DG
    for N, d0, d1, k, rl in ((24, H + "P0_l_24_1", H + "PS_l_24_1", 320, 1e-3), (24, H + "P0_l_24_1", H + "PSe_l_24_1", 320, 1e-3), (36, H36 + "P0_h_36_1", H36 + "PS_h_36_1", 720, 1e3)):
        t = T(); A = DG.Nashi(*DG.jotai(d0, k), N); a = T(); r = DG.D(A, *DG.jotai(d1, k), dict(L=rl, H=1.), .1, .26); p(N, os.path.basename(d1), f"無し {a - t:.2f} 秒、乱れつき {T() - a:.2f} 秒", [repr(x) for x in r])
p("最大メモリ", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024, "MB")
if ab == "a":
    A, B, K = (json.load(open(f"{O}/{f}")) for f in ("yomi_a.json", "yomi_b.json", "kai.json"))
    for c in ("x_dx_1", "x_dx_2", "x_dx_3", "x_dx_4", "x_dx_4_sen12_soto", "eta_tooi", "x_jitsu"):
        x, y = A["b/" + c]["hashiri"]["PS_l_24_1"], B["b/" + c]["hashiri"]["PS_l_24_1"]; d = y["kiroku"].get("D"); print(c, x["fuda"], x["wake"], x["kiroku"]["D の比の最大"], "| b", y["fuda"], y["wake"], None if not d else {k: v for k, v in d.items() if k != "D"})
    print("D を偽物で替えた a の場合（ここでは普通の D で読んだ）", sum(bool(q.get("D_nise")) for q in K.values()), "／a の場合", sum(k.startswith("a/") for k in K), "／b の 42", sum("machi" in q for q in K.values()), "／足し", sum(k.startswith("b/x_") for k in K))
    from collections import Counter
    s = lambda c: json.dumps([open(f"{O}/{c}/hon/{n}/log").read() if os.path.exists(f"{O}/{c}/hon/{n}/log") else None for n in sorted(os.listdir(f"{O}/{c}/hon"))])
    print("記録の字が違う a の場合の数", len({hash(s(c)) for c in K if c.startswith("a/")}))
    print("a a081 ほか、a の試しの見込みと、本物の D での a の語が違う場合は 6 で見る")
