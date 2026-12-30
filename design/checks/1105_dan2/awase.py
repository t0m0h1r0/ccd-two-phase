# #1105 段 2：同じ作った状態を 2 本の台本に渡し、D/V とセルごとの δ_T を突き合わせる（主が書いた。台本は替えない）
# 使い方：python3 -I awase.py <1105a-1230・1105b-1230 の作業の木を置いた所>
# 状態は台本 A の試しの作り（tameshi.state）。比べる線は表の 2 節：相対 1 % と 1e-6 のどちらも超えたら食い違い。
import sys, math, importlib.util
root = sys.argv[1]
ad = root + "/1105a-1230/design/checks/1105_yomi_a"
sys.path.insert(0, ad)
import yomi as A, tameshi as TA
s = importlib.util.spec_from_file_location("yb", root + "/1105b-1230/design/checks/1105_yomi_b/yomi.py")
B = importlib.util.module_from_spec(s); s.loader.exec_module(B)
ng = 0
for key in ("square_u", "circle_u", "katachi_u", "square_noise", "circle_noise", "katachi_noise", "thin_noise",
            "tip_noise", "katachi_big", "thin_big", "circle_big"):
    N, c, y = TA.state(key)
    qa = A.read_state(c, y, N, TA.RHO)
    qb = B.read_state(c, y, N, TA.RHO)
    V = TA.vee(qa)[0]
    da, db = qa["D"] / V, qb["D"] / V
    diff = abs(da - db)
    bad = diff > 1e-6 and diff > 0.01 * max(da, db)
    bc = {tuple(q["cell"]): q for q in qb["cells"]}
    same = set(qa["cells"]) == set(bc)
    worst = max((abs(qa["cells"][k]["delta"] - bc[k]["delta"]) / (1e-10 * bc[k]["J"] * bc[k]["Sa"]) for k in qa["cells"] if k in bc), default=math.inf)
    ng += bad or not same
    # 量の大きさ：δ_T そのものが丸めの余裕より大きいセルが在るか（8205706691 の後の P 統括の頼み）
    oa = max(abs(q["delta"]) / (1e-10 * q["J"] * q["S_a"]) for q in qa["cells"].values() if q["J"])
    ob = max(abs(q["delta"]) / (1e-10 * q["J"] * q["Sa"]) for q in qb["cells"] if q["J"])
    print("%s N=%d D/V A %.6e B %.6e 差 %.2e %s / セルの集まり %s（A %d・B %d） / δ_T の差の最大 ÷ 丸めの余裕 %.2e / max|δ_T| ÷ 丸めの余裕 A %.3e B %.3e" % (
        key, N, da, db, diff, "食い違い" if bad else "内", "同じ" if same else "違う", len(qa["cells"]), len(bc), worst, oa, ob), flush=True)
print("食い違いの数 %d" % ng)
sys.exit(1 if ng else 0)
