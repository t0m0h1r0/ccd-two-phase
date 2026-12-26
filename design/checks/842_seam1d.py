"""継ぎ目の折れの汎関数の 1 次元の照らし（186 の 832 行の 2 人目の、別の道）。

問い：格子ごとに多項式で C¹（2 階の微分が節点で跳ぶ）の場 F について、F³ を
（|F|² では、3 次の Hermite の補間の跳びが h³g⁽⁵⁾/12 の型で、主項 Σ2F·J が周期の対称
  ∫g·g⁽⁵⁾ = 0 で消える：道具の行 T4 が拾った。だから被積分は F³。主項は Σ3F²·J）
  Q₊ ＝格子に合った Gauss 12 点の則（新しい点）
  Q₋ ＝同じ則を D だけずらした物（運んだ旧い点。折れがセルの中に入る）
で積んだ差が、Σ_節点 [∂²(F³)]·D³/6 になるか（D が一番端の Gauss 点の手前の時）。

流体・曲線・方式の実装は使わない（1 次元の模型。数は模型の数）。
使い方：  python 842_seam1d.py --tools   道具の行だけ
          python 842_seam1d.py           本体
"""
import sys
import numpy as np

XG, WG = np.polynomial.legendre.leggauss(12)
XG = 0.5 * (XG + 1.0)          # [0,1] の上の点
WG = 0.5 * WG
X1 = XG[0]                      # 一番端の Gauss 点（セルの幅の比）


def _ph(x):
    # 対称の軸を持たない位相（exp(sin 2πx) だけだと x = 1/4 について偶で、主項が消える）
    return np.sin(2 * np.pi * x) + 0.5 * np.sin(4 * np.pi * x)


def g(x):
    return np.exp(_ph(x))


def dg(x):
    return (2 * np.pi * np.cos(2 * np.pi * x) + 2 * np.pi * np.cos(4 * np.pi * x)) * g(x)


def pieces(N):
    """2 次の B スプライン（C¹、係数は g の節点の値）。セル i の係数 a0..a3（局所の s ∈ [0,1]）。

    3 次の Hermite の補間は使わない：2 階の跳びが h³g⁽⁵⁾/12 と小さく、3 階の跳び（h·g⁗）の
    次の項 −K·D⁴/24 が主項の 8 % になって、主項との比が読めなかった（道具の行 T4 が拾った）。
    2 次のスプラインは 3 階が 0 で、右 − 左 がちょうど (J/2)(x − x_i)²。
    """
    h = 1.0 / N
    c = g(np.arange(N) * h)
    cm, cp = np.roll(c, 1), np.roll(c, -1)
    a0 = 0.5 * (cm + c)
    a1 = c - cm
    a2 = 0.5 * (cm - 2 * c + cp)
    a3 = np.zeros(N)
    return h, np.stack([a0, a1, a2, a3])


def ev(co, i, s):
    """セル i の多項式を、局所の座標 s で（s はセルの外でもよい：延長）。"""
    a = co[:, i]
    return a[0] + s * (a[1] + s * (a[2] + s * a[3]))


def jumps(N, co, h):
    """節点 i での 2 階の微分の跳び（右 − 左）と、節点の値。"""
    right = 2 * co[2] / h**2                       # セル i の s = 0
    left = (2 * co[2] + 6 * co[3]) / h**2          # セル i の s = 1
    J = right - np.roll(left, 1)
    return J, co[0]


def q_plus(N, co, h, power=3):
    tot = 0.0
    for i in range(N):
        tot += h * np.sum(WG * ev(co, i, XG) ** power)
    return tot


def q_minus(N, co, h, D, power=3):
    """ずらしたセル [x_i − D, x_{i+1} − D] の上の則。場は本当の（区分の）F。"""
    tot = 0.0
    for i in range(N):
        s = XG - D / h                              # セル i の局所の座標
        left = s < 0
        v = np.where(left, ev(co, (i - 1) % N, s + 1.0), ev(co, i, s))
        tot += h * np.sum(WG * v ** power)
    return tot


def strip_exact(N, co, h, D, power=3):
    """則が見ない帯 [x_i − D, x_i] の上の、(右の延長)^p − (左)^p の厳密な積分。"""
    tot = 0.0
    for i in range(N):
        s = -D / h * (1.0 - XG)                     # s ∈ [−D/h, 0]
        r = ev(co, i, s) ** power
        l = ev(co, (i - 1) % N, s + 1.0) ** power
        tot += D * np.sum(WG * (r - l))
    return tot


def per_node(N, co, h, D, power=3):
    """節点 i ごとの（ずらしたセルの則 − そのセルの厳密な積分）と、主項 [∂²(F³)]·D³/6。

    和 Σ3F²·J は符号が入れ替わって打ち消すので、全体の和の比では主項を読めない
    （道具の行 T4 が拾った）。だから節点ごとに比べる。
    """
    J, F0 = jumps(N, co, h)
    e = np.zeros(N)
    ex = np.zeros(N)
    for i in range(N):
        s = XG - D / h
        v = np.where(s < 0, ev(co, (i - 1) % N, s + 1.0), ev(co, i, s))
        rule = h * np.sum(WG * v ** power)
        sl = -D / h * (1.0 - XG)                       # [x_i − D, x_i]：左のセルの式
        sr = (1.0 - D / h) * XG                        # [x_i, x_{i+1} − D]：自分の式
        exact = D * np.sum(WG * ev(co, (i - 1) % N, sl + 1.0) ** power) \
            + (h - D) * np.sum(WG * ev(co, i, sr) ** power)
        e[i] = rule - exact
        ex[i] = exact
    return e, 3 * F0**2 * J * D**3 / 6, J, ex


def lead(N, co, h, D):
    J, F0 = jumps(N, co, h)
    return np.sum(3 * F0**2 * J) * D**3 / 6


def tools():
    ok = True
    # T1：跳びが無い場（1 本の 3 次式を全部のセルに）では、差は丸めだけ
    N = 16
    h = 1.0 / N
    co = np.zeros((4, N))
    for i in range(N):
        x0 = i * h                                   # p(x) = 1 + x + x² − x³ を局所へ
        co[0, i] = 1 + x0 + x0**2 - x0**3
        co[1, i] = (1 + 2 * x0 - 3 * x0**2) * h
        co[2, i] = (1 - 3 * x0) * h**2
        co[3, i] = -h**3
    # 周期でないので、端の 1 つのセルだけ左の隣が違う：内側の節点の跳びを見る
    J, _ = jumps(N, co, h)
    t1 = np.max(np.abs(J[1:]))
    print(f"T1 跳びの無い 3 次式：内側の節点の跳びの最大 {t1:.2e}（丸めだけのはず）",
          "OK" if t1 < 1e-9 else "NG")
    ok &= t1 < 1e-9
    # T2：既知の答え。[0,h] の (d − x)₊²、d = h²/12（187 の例）：則は 0、厳密は d³/3
    hh = 0.1
    d = hh**2 / 12
    val = hh * np.sum(WG * np.maximum(d - hh * XG, 0.0) ** 2)
    ex = d**3 / 3
    print(f"T2 (d−x)₊²：則 {val:.3e}、厳密 {ex:.6e}、d/h = {d/hh:.5f} 対 端の点 {X1:.5f}",
          "OK" if val == 0.0 and d / hh < X1 else "NG")
    ok &= (val == 0.0 and d / hh < X1)
    # T3：Q₊ は多項式に厳密（F³ は 9 次）：8 点の Gauss（15 次まで厳密）と同じ
    h, co = pieces(16)
    a = q_plus(16, co, h)
    x8, w8 = np.polynomial.legendre.leggauss(8)
    x8 = 0.5 * (x8 + 1.0)
    w8 = 0.5 * w8
    b = sum(h * np.sum(w8 * ev(co, i, x8) ** 3) for i in range(16))
    print(f"T3 Q₊（12 点）と 8 点の則の差 {abs(a-b):.2e}", "OK" if abs(a - b) < 1e-13 else "NG")
    ok &= abs(a - b) < 1e-13
    # T4：道具の感度。節点ごとの比が 1 の近く：わざと 2 倍にした式（D³/3）なら 0.5 になる
    D = 0.005 * h
    e, ld, J, ex = per_node(16, co, h, D)
    big = np.abs(J) >= 0.1 * np.max(np.abs(J))
    r1 = np.max(np.abs(e[big] / ld[big] - 1))
    r2 = np.max(np.abs(e[big] / (2 * ld[big]) - 0.5))
    print(f"T4 節点ごとの比 − 1 の最大 {r1:.4f}（{big.sum()} 個の節点）。2 倍の式なら比は 0.5±{r2:.4f}",
          "OK" if r1 < 0.021 and r2 < 0.011 else "NG")
    ok &= (r1 < 0.021 and r2 < 0.011)
    # T5：ずらしたセルの厳密な積分の和 ＝ Q₊（同じ ∫F³）
    t5 = abs(np.sum(ex) - q_plus(16, co, h))
    print(f"T5 厳密な積分の和と Q₊ の差 {t5:.2e}", "OK" if t5 < 1e-12 else "NG")
    ok &= t5 < 1e-12
    print("tools:", "all OK" if ok else "NG")
    return ok


def main():
    ok = True
    print(f"一番端の Gauss 点 X1 = {X1:.6f}（セルの幅の比）")
    print("N   D/h     Q₋−Q₊        Σ(節点の差)   帯の厳密     節点ごとの比の範囲（跳びの大きい節点）")
    for N in (8, 16, 32):
        h, co = pieces(N)
        qp = q_plus(N, co, h)
        prev = None
        for r in (0.002, 0.004, 0.008, 0.02):
            D = r * h
            diff = q_minus(N, co, h, D) - qp
            se = strip_exact(N, co, h, D)
            e, ld, J, ex = per_node(N, co, h, D)
            big = np.abs(J) >= 0.1 * np.max(np.abs(J))
            rat = e[big] / ld[big]
            print(f"{N:<3d} {r:<7.3f} {diff:+.5e} {e.sum():+.5e} {se:+.5e}  {rat.min():.4f}〜{rat.max():.4f}（{big.sum()} 個）")
            tot = np.sum(np.abs(e))
            if r < X1:
                # S-1：端の点の手前では、差は帯の積分と同じ（丸めまで）。節点ごとに主項と D/h の程度で合う
                c1 = abs(diff - se) <= 1e-3 * np.sum(np.abs(e))
                c2 = np.max(np.abs(rat - 1)) < 4 * r + 1e-3
                ok &= bool(c1 and c2)
                print("      S-1 帯と同じ", "OK" if c1 else "NG", "／節点ごとの比 1±(4D/h+1e-3)", "OK" if c2 else "NG")
                if prev is not None:
                    sl = np.log(tot / prev[1]) / np.log(r / prev[0])
                    c3 = abs(sl - 3) < 0.05
                    ok &= bool(c3)
                    print(f"      S-2 D の傾き {sl:.3f}", "OK" if c3 else "NG")
                prev = (r, tot)
            else:
                # S-3：端の点を越えた時：大きさは主項の 3 倍の内
                c4 = np.max(np.abs(rat)) <= 3
                ok &= bool(c4)
                print(f"      S-3 端の点を越えた行：絶対値の比の最大 {np.max(np.abs(rat)):.4f} ≤ 3", "OK" if c4 else "NG")
    print("all rows:", "OK" if ok else "NG")
    return ok


if __name__ == "__main__":
    good = tools() if "--tools" in sys.argv else main()
    sys.exit(0 if good else 1)
