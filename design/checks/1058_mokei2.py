"""#1058 の模型の 2 回目。1058_mokei.py の道具を読み込んで使う（1 回目の台本と値は替えない）。使い方：python 1058_mokei2.py <出力 JSON>
1 回目の外れ：P2 の「D1 = c1(delta) + c1(delta+1) は隙間の大きさの 2 乗」が外れた（|D1| <= 1.3e-17 で、丸めと区別できない）。
引き直し：番号を 1 つずらした 2 つの列は、写し 1 回の後に、標本が滑らかな関数 2c/|z'| だけずれる。滑らかな関数は番号 M/2 の成分を持たないので、
D1 は c と C の 1 次には出ず、(|c| + |C|) x (M/2 に近い番号の成分) x pi/h_s の大きさの 2 次だけ。

見込みと読みの線（この回を流す前に commit）
P7 隙間 e = a x (番号 M/2, M/2-1, ..., M/2-5 の波、位相は乱数) + 滑らかな 3a cos 3p の円：a = 1e-6 と 2e-6 で、|D1| は丸め（1e-15）の 100 倍より大きく、
   比は 4 の 15% の内、|D1| <= 10 a^2 pi/h_s。乱数 2 組。
P8 c1(delta') = 0 の delta' を [0,1] で探す（1 回目の P4 と同じ折れ、乱数 2 組）：在り、そこでは k >= 3 の max|e| が |mu - chat_0(delta')| の 5% の内で動かない。
P9 (ア)（番号 M/2 を隙間の側で cos・sin のまま運ぶ）で、mu(delta) = 0 の delta'' を [0,1] で探す：在り、k >= 3 の max|e| は 5e-14 以下。"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib
K = importlib.import_module("1058_mokei"); TH, M, NC, W, HS = K.TH, K.M, K.NC, K.W, K.HS; OUT = {}


def after1(z): G, e, _, _ = K.st(z); return K.st(TH.one(G, e, W, G.z))[3]


def p7():
    o = {}; i = np.arange(M); p = 2*np.pi*i/M; T = K.evalz(K.C1, i*NC/M, 1); n = -1j*T/np.abs(T)
    for sd in (1, 2):
        g = np.random.default_rng(sd); A = g.standard_normal(6); ph = g.random(6)*2*np.pi; s = sum(A[j]*np.cos((M/2 - j)*p + ph[j]) for j in range(6)) + 3*np.cos(3*p)
        for a in (1e-6, 2e-6): z = K.evalz(K.C1, i*NC/M) - a*s*n; c, c2 = after1(z), after1(np.roll(z, -1)); o[f"seed{sd}_a{a:g}"] = dict(chat0=K.st(z)[3], chat1=c, chat1_renumbered=c2, D1=c + c2, scale=a*a*np.pi/HS)
    OUT["P7"] = o


def bis(f, a=0., b=1., n=26):
    fa, fb = f(a), f(b); s = [fa, fb]
    if fa*fb > 0:
        for t in (.125, .25, .375, .5, .625, .75, .875):
            ft = f(t)
            if fa*ft <= 0: b = t; break
        else: return None, s
    for _ in range(n):
        c = (a + b)/2; fc = f(c)
        if fa*fc <= 0: b = c
        else: a, fa = c, fc
    return (a + b)/2, s


def p8():
    o = {}
    for sd in (1, 2): I = K.Img(*K.folds(sd, .01)); d, s = bis(lambda t: after1(I.z(t))); o[f"seed{sd}"] = dict(delta=d, ends=s, **(K.run(I.z(d), 6) if d is not None else {}))
    OUT["P8"] = o


def p9():
    o = {}
    for sd in (1, 2): I = K.Img(*K.folds(sd, .01)); d, s = bis(lambda t: K.mu_area(TH.Curve(I.z(t)))); o[f"seed{sd}"] = dict(delta=d, ends=s, **(K.run(I.z(d), 6, "keep") if d is not None else {}))
    OUT["P9"] = o


if __name__ == "__main__":
    for t in (p7, p9, p8): t()
    json.dump(OUT, open(sys.argv[1], "w"), indent=1)
