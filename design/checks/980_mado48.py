# S2 の格子 48 の流す前の見積もりの上界。入力は段 1・段 2 の読みの出力だけ（走りの記録は開かない）。
# F = Σ e_n + 10·S0（固定の表 1.3 節）。ē36 ≤ Σ_36 e_n。ē24 ≥ (F24 − 10·S0_24)/80、S0_24 は段 1 の線 5 の余りから。
import json, math, sys
a1 = json.load(open(sys.argv[1], encoding="utf-8"))["runs"]; a2 = json.load(open(sys.argv[2], encoding="utf-8"))["runs"]
p = math.log(48 / 36) / math.log(36 / 24)
for d in "lh":
    for i in (1, 2, 3):
        r24, r36 = a1[f"S2_{d}_24_{i}"], a2[f"S2_{d}_36_{i}"]
        F24 = r24["F"]; m = r36["mado"]; S36, S0 = m["sum_e_n"], m["S0_10bai"]
        # S0 の 10 倍は、格子 36 以下の一番細かい S0 の値。格子 24 の下の挟みには F24 − S0 を使い、負なら下界なし
        S024 = 10 * (1e-11 + a1[f"S0_{d}_24_1"]["lines"]["5"]["worst"])  # 線 5（1e-11）の余りから S0 格子 24 の最大
        lo = (F24 - S024) / 80
        G = max(1.0, (S36 / lo) ** p) if lo > 0 else float("inf")
        est = 320 * S36 * G + S0
        print(f"S2_{d}_{i}: F24={F24:.4g} 10S0_24={S024:.4g} Σe36={S36:.4g} 10S0={S0:.4g} ē24の下={lo:.3g} G≤{G:.3g} 見積もりの上界={est:.3g} 線 2e-11 の {est/2e-11:.3g} 倍")
