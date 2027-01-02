# S2 の格子 60 の流す前の見積もり（固定の表 f3e581bf の 1.3 節）。入力は段 1・2・3 の読みの出力だけ（走りの記録は開かない）。
# F = 500·ē36·G + 10·S0(48)、p = ln(60/36)/ln(36/24)、G = max(1, (ē36/ē24)^p)。
# ē36 ≤ Σ_36 e_n（180 歩の和）、ē24 ≥ Σ_24 e_n / 80、Σ_24 = F24 − 10·S0(24)。
# 引数：段 1 の out_a.json、段 2 の out2_a.json、段 3 の out_a.json
import json, math, sys
a1, a2, a3 = (json.load(open(f, encoding="utf-8"))["runs"] for f in sys.argv[1:4])
p = math.log(60 / 36) / math.log(36 / 24); mado = 3e-12
print(f"p={p:.4f}")
for d in "lh":
    s0 = 10 * a3[f"S0_{d}_48_1"]["u_rho_max"]
    for i in (1, 2, 3):
        m36 = a2[f"S2_{d}_36_{i}"]["mado"]; S36 = m36["sum_e_n"]
        S24 = a1[f"S2_{d}_24_{i}"]["F"] - m36["S0_10bai"]
        lo = S24 / 80
        def est(e36): return 500 * e36 * max(1.0, (e36 / lo) ** p) + s0
        up = est(S36)
        # 窓に入り得る ē36 の上限を二分法で出し、36 の 180 歩の平均の何倍かを見る
        x, y = S36 / 180, S36
        if est(y) <= mado: x = y
        else:
            for _ in range(200):
                z = (x + y) / 2
                x, y = (z, y) if est(z) <= mado else (x, z)
        print(f"S2_{d}_{i}: Σ36={S36:.4g} Σ24={S24:.4g} 10S0={s0:.4g} 上界={up:.3g}（窓の {up/mado:.3g} 倍） 入るための ē36 ≤ 平均の {x/(S36/180):.3g} 倍 参考（ē を平均と置く）={est(S36/180):.3g}")
