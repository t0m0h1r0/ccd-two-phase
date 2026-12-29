"""#1099 の V の試し（作った数だけ。走りの木・記録・状態は開かない。何も書かない）。python3 -I V_1099_tameshi.py
対象の台本を git show で読み、行の判定の関数（gyou123・hantei1・shiken2）に作った入力を入れて、紙の行と比べる。要る物：numpy と、この木の git。"""
import os, subprocess, types
import numpy as np
REV = "28990c89db58f7a78cf7246627fc40903b0cb4f4"
src = subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "show", REV + ":design/checks/1099_tomari/tomari1099.py"], capture_output=True, text=True, check=True).stdout
T = types.ModuleType("tomari"); exec(compile(src, "tomari1099.py", "exec"), T.__dict__)
NC, ELL, nan = 4, 1e-9, float("nan"); BAD = []; N = [0]
def rec1(m, eb, c, q, w_nan=False):
    n = m*NC; sg = (-1.)**np.arange(n); pat = np.tile([1., 1., -1., -1.], n//4); w = np.ones(n)
    if w_nan: w[0] = nan
    return (eb + sg*c + q*pat, w)
def make(mu=(1, 1, 1), chat=(0, 0, 0), q256=None, q6=(None, 0, 0), E=1., E512=None):
    """m ごとに 7 回分。回 0 は一様な E、回 1 にだけ一番上の成分 chat、回 6 の平均 = mu - chat、余り q"""
    o = {}
    for i, m in enumerate(T.MS):
        qs = list(q256) if (i == 0 and q256) else [0]*6 + [q6[i] or 0]
        e0 = E512 if (m == 512 and E512 is not None) else E
        ebs = [e0] + [mu[i] - chat[i]]*6; cs = [0, chat[i]] + [0]*5
        o[m] = {p: dict(rec=[rec1(m, ebs[k], cs[k], qs[k]) for k in range(7)], same=0) for p in "LH"}
    return o
def xs(o, p): return [float(repr(float(np.abs(e).max()))) for e, _ in o[256][p]["rec"]]
def say(label, want, got, extra=""):
    N[0] += 1
    if want != got: BAD.append(label)
    print(f"{'通る' if want == got else '外れ'} {label}：紙 行 {want}／台本 行 {got}{extra}")
def h(label, want, o, repro=None, p="L"):
    r = T.hantei1(o, NC, repro or [xs(o, "L"), xs(o, "H")], ELL)
    say(label, want, r[0], f"（相 {r[3]}）"); return r
# 行 1〜3
for label, want, why in (("訳の字が違う", 1, "points outside"), ("線が curve", 2, T.HEAD + "curve 1.00e-09 > 1.00e-10 (N = 36)"), ("v が nan", 3, T.HEAD + "theta nan > 1.00e-10 (N = 36)")):
    say(label, want, T.gyou123(dict(why=why))[0][0])
# 行 5〜13（紙の手の例の数をそのまま）
h("折れ 2 つ", 11, make((-.0160, -.0010, .00025), (0, -.0150, -.00125)))
h("一定の平均だけ", 12, make((.5, .5, .5)))
h("折れ 2 つ + 一定", 13, make((-.0200, -.0050, -.00375), (0, -.0150, -.00125)))
h("余りが主で減る（3/4 ちょうど）", 8, make((.125, .125, .125), q256=[0, 1, 1, 1, 1, .75, .5625]))
h("余りが主で減らない", 9, make((.1, .1, .1), q256=[0, 1, 1, 1, 1, 1, .9]))
h("512 の余りが x6/8 を超える", 10, make((1, 1, 1), q6=(None, .126, 0)))
h("512 の余りが x6/8 ちょうど", 12, make((1, 1, 1), q6=(None, .125, 0)))
h("始めの隙間の差が線を超える", 7, make((.1, .1, .1), E512=1.2))
h("始めの隙間の差が線ちょうど", 12, make((.25, .25, .25), E512=1.25))
o = make(); o[1024]["L"]["rec"][3] = rec1(1024, nan, 0, 0); h("1024 の途中の回が nan", 6, o)
o = make(); o[256]["L"]["rec"][3] = rec1(256, nan, 0, 0); h("256 の途中の回が nan（再現の列も同じ nan）", 6, o)
o = make(); o[512]["H"]["same"] = 1; h("隣どうしが同じ点", 5, o)
o = make(); e, w = o[1024]["H"]["rec"][2]; o[1024]["H"]["rec"][2] = (e[:-4], w[:-4]); h("配列の長さが違う", 5, o)
o = make(); r = xs(o, "L"); r[2] = float(np.nextafter(r[2], 2)); h("再現の列と 1 ulp 違う", 5, o, [r])
o = make(); o[256]["L"]["rec"][3] = rec1(256, 0, 0, 0); h("L が線に届き、相 p が H", 12, o)
# 行 14〜17（状態・Theta の手前・写しを作り物に替える）
base = [rec1(256, 1., 0, 0) for _ in range(7)]; mu0 = 1.; Q = types.SimpleNamespace(NC=NC, T3=None)
T.state = lambda path, mod=None: mod(np.array([1 + 1j, 2 + 3j]), np.array([1., 2.])) + (None,)
def s2(label, want, gyou, shifts, Tt=1., wnan=(), furu=None):
    it = iter(range(3))
    def at(Q_, stop, st, k, fn):
        j = next(it); return [rec1(256, 1. + shifts[j], 0, 0) if gyou == 12 else rec1(256, 1., 0, shifts[j], j in wnan) for _ in range(7)] if not (gyou == 12 and j in wnan) else [rec1(256, 1., 0, 0, True) for _ in range(7)]
    T.at_theta = at; keep = T.furu
    if furu: T.furu = furu
    r = T.shiken2(Q, None, "x", 2, "L", gyou, Tt, base, mu0); T.furu = keep; say(label, want, r[0])
for g in (9, 12):
    s2(f"行 {g} から D = T/2", 15, g, (0, .5, 0))
    s2(f"行 {g} から D = T/10", 16, g, (0, .25, 0), Tt=2.5)
    s2(f"行 {g} から 中ほど", 17, g, (0, .25, 0))
    s2(f"行 {g} から 係数が替わらない", 14, g, (0, 0, 0), furu=lambda c1, y1, seed: (c1, y1, 0))
s2("3 回とも |z'| に nan（x は有限）", 14, 12, (0, 0, 0), wnan=(0, 1, 2))
s2("2 回めだけ |z'| に nan（x は有限）", 14, 12, (0, 0, 0), wnan=(1,))
print(f"全 {N[0]} 件、外れ {len(BAD)} 件：" + "／".join(BAD))
