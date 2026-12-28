"""V-1034 段 B：紙の 8 節で、固定した線を外れた 4 つの「歩数の選び方と本数のせい」という読みの判別（事後。線は新しく引かない）。
書き手の台本（f632546c の 1034_mokei.py・1034_mokei3.py の定めの部分）を git show で読む。模型と乱数の種は同じ。替えるのは歩数だけ。
(i)  1 本目：25 本を選ぶ／全部、外し幅 20/n／.05 の 4 通りで、差の最大の隣の比。
(ii) D = B = 0：歩数を [n, 2n) から無作為に 200 本。n x 差 の中央値・90 % 点・最大。
(iii) Q・B・D 在り：同じ。＋ 余りの係数が「端数 3 つだけの関数」か：n の違う 2 つの組の中で端数が近い対どうしの (n x 差) のずれを、無作為の対と比べる。
(iv) 桁の組：m を 20 おきに [n, 2n) の全部。n x 外れ の最大と本数。"""
import os, subprocess, numpy as np
show = lambda x: subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "show", "f632546c9b4258e33fe46d90eeca7ec323f18e6b:design/checks/" + x], capture_output=True, text=True, check=True).stdout
T1 = show("1034_mokei.py").split("\nprint(\"g'")[0]; exec(compile(T1, "mokei", "exec"))
nr = np.linalg.norm; pick = np.random.default_rng(77)
def dev(m, fo, ru): E, th = fo(1.0/m)[:2]; return (ru(m) - E), th
cache = {}
def base(m):
    if m not in cache: cache[m] = dev(m, formula, run)
    return cache[m]
print("(i) 選び | 外し幅 | n = 400・800・1600・3200 の差の最大 | 隣の比")
for sel in ("25 本", "全部"):
    for wd in ("20/n", ".05"):
        o = []
        for n in (400, 800, 1600, 3200):
            ms = np.unique(np.linspace(n, 1.1*n, 25).astype(int)) if sel == "25 本" else range(n, int(1.1*n) + 1, 1 if n < 3200 else 2)
            o.append(max(nr(base(int(m))[0]) for m in ms if np.abs(base(int(m))[1] - .5).min() >= (20/n if wd == "20/n" else .05)))
        print("   ", sel, "|", wd, "|", " ".join(f"{x:.2e}" for x in o), "|", " ".join(f"{a/b:.2f}" for a, b in zip(o, o[1:])))
src3 = show("1034_mokei3.py"); exec(compile(src3[src3.index("q = 0.6"):src3.index("\nprint(\"|Q_j|\"")], "mokei3", "exec"))
def table(name, fo, ru):
    print(name, "| n | 使った数 | n×差：中央値 90% 点 最大"); out = {}
    for n in (800, 1600, 3200):
        S = []
        for m in np.sort(pick.choice(np.arange(n, 2*n), 200, replace=False)):
            r, th = dev(int(m), fo, ru)
            if np.abs(th - .5).min() >= .05: S.append((m*r, th))
        v = np.array([nr(x[0]) for x in S]); out[n] = S; print("   ", n, "|", len(v), "|", f"{np.median(v):.3f} {np.quantile(v, .9):.3f} {v.max():.3f}")
    return out
o3 = table("(iii) Q・B・D 在り", formula3, lambda m: (run3(m) - end[:5])*m)
X, Y = o3[800], o3[3200]; near, rnd = [], []
for x in X:
    e = [np.abs((x[1] - y[1] + .5) % 1 - .5).max() + 9*np.any((x[1] < .5) != (y[1] < .5)) for y in Y]; j = int(np.argmin(e)); rnd.append(nr(x[0] - Y[pick.integers(len(Y))][0]))
    if e[j] < .06: near.append((e[j], nr(x[0] - Y[j][0])))
print("    端数の近い対（n 〜 800 台と 3200 台）：対の数", len(near), "端数のずれの中央値", f"{np.median([x[0] for x in near]):.3f}", "| (n×差) のずれの中央値", f"{np.median([x[1] for x in near]):.3f}", "| 無作為の対", f"{np.median(rnd):.3f}")
keep = (Dy, Dc, b, Bj, SG); Dy, Dc, b = 0*Dy, 0.0, np.zeros(4); Bj = [0*z for z in Bj]; SG = [seg(j, s) for j, s in enumerate(np.diff(np.r_[0.0, ts, 1.0]))]
table("(ii) D・B 無し", formula, run)
print("(iv) Q・B 在り、D = 0 の桁の組 | n | 組：本数、n×外れ の最大")
b = keep[2]; Bj = keep[3]; X1 = seg(1, 0.45 - ts[0])[0]; g1, b1p, q1p = X1 @ kap[0], X1 @ Bj[0], X1 @ Qj[0]
for n in (800, 1600, 3200):
    acc = {}
    for m in range(n, 2*n, 20):
        t = ts[0]*m % 1
        if min(abs(t - .25), abs(t - .5), abs(t - .75)) < .02: continue
        i, j = int(2*t), int(4*t) % 2; want = q1p + (j - i)*g1 + (2*i - j)*(b1p - q1p); got = (run3(m, round(.45*m)) - run3(2*m, round(.9*m)))*2*m; acc.setdefault((i, j), []).append(m*nr(got - want))
    print("   ", n, "|", " ".join(f"{i}{j}:{len(z)},{max(z):.3f}" for (i, j), z in sorted(acc.items())))
