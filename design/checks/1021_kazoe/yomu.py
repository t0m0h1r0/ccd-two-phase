"""6.4 の表を、値のファイルだけから読む。yomu.py 置き場 [--nidome]。3 つの格子がそろう（または止めた）まで開かない。
和は有理数で厳密に取り、表示の 10 進は上の端・分けの和を上へ、下の端を下へ丸める。"""
import sys, os, json
from fractions import Fraction as Fr
GRIDS = (24, 36, 48); TEND = Fr("0.075")
def dec(f, up, n=6):
    """有効 n 桁の 10 進へ、向きを決めて丸める。"""
    if f == 0: return "0"
    e = 0
    while f >= Fr(10)**(e + 1): e += 1
    while f < Fr(10)**e: e -= 1
    g = f/Fr(10)**(e - n + 1); m = -((-g.numerator)//g.denominator) if up else g.numerator//g.denominator
    if m == 10**n: m, e = 10**(n - 1), e + 1
    s = str(m); return f"{s[0]}.{s[1:]}e{e:+03d}"
def sums(d):
    N, M = d["N"], d["M"]; tau = TEND/M; line = Fr("0.1")/N**4; r = lambda x: [Fr(v) for v in x]; o = dict(dF=Fr(0), E=Fr(0), dH=Fr(0), dL=Fr(0), up=Fr(0), low=Fr(0), up0=Fr(0), low0=Fr(0)); assert len(d["steps"]) == M
    for s in d["steps"]:
        for a, f, e, h in zip(r(s["Ft"]), r(s["F_mid"]), r(s["E"]), r(s["dH"])):
            x, l = abs(a - f), Fr(s["dL"]); o["dF"] += tau*x; o["E"] += tau*e; o["dH"] += tau*h; o["dL"] += tau*l; o["up"] += tau*(x + e + h + l); o["low"] += tau*max(Fr(0), x - e - h - l); o["up0"] += tau*(x + h + l); o["low0"] += tau*max(Fr(0), x - h - l)      # up0・low0 は E を 0 と置いた時（順 2 の流し直しの条件だけに使う）
    return o, line
def row2(lo, hi): return hi - lo > Fr("0.005") or lo <= Fr("0.01") <= hi or lo <= 1 <= hi
def read(d):
    """順 2・3 の語（順 0 は seki.py、順 1 は丸めていない所が無い事を台本で見る）。"""
    o, line = sums(d); qh, ql = o["up"]/line, o["low"]/line; w = "読めない" if row2(ql, qh) else "上界（条件つき）"; again = w == "読めない" and not row2(o["low0"]/line, o["up0"]/line)
    ratio = "書かない（読めない）" if w == "読めない" else "この格子・この置き方では、荷重の行の並進の分は、目安 .1h⁴ の 1 % より小さい" if qh < Fr("0.01") else "荷重の行の並進の分だけで、目安 .1h⁴ を超える" if ql > 1 else "q̲・q̄ の値だけを書く" if ql > Fr("0.01") and qh < 1 else "どの行にも当たらない"
    nq = [s["nq"] for s in d["steps"]]; return dict(N=d["N"], word=w, again=again, q_low=ql, q_up=qh, width=qh - ql, ratio=ratio, sums=o, line=line, steps=d["M"], nq=(min(nq), max(nq)))
def main(out, name="atai"):
    st = {N: os.path.exists(f"{out}/raw/ten_{N}.tometa") for N in GRIDS}; assert all(st[N] or os.path.exists(f"{out}/{name}_{N}.json") for N in GRIDS), "まだそろっていない"
    return {N: None if st[N] else read(json.load(open(f"{out}/{name}_{N}.json"))) for N in GRIDS}
def show(r):
    print("| 格子 | 歩 | n_q（最小〜最大） | Στ\\|F̃ − F\\| | ΣτE | Στδ_H | Στδ_L | q̲（下へ） | q̄（上へ） | 幅（上へ） | 語 | 流し直す |\n|" + " --- |"*12)
    for N, a in r.items():
        if a is None: print(f"| {N} | 止めた |"); continue
        s = a["sums"]; print(f"| {N} | {a['steps']} | {a['nq'][0]}〜{a['nq'][1]} | " + " | ".join(dec(s[k], True) for k in ("dF", "E", "dH", "dL")) + f" | {dec(a['q_low'], False)} | {dec(a['q_up'], True)} | {dec(a['width'], True)} | {a['word']} | {'はい' if a['again'] else 'いいえ'} |")
    for N, a in r.items():
        if a: print(f"- 格子 {N} の比の字：{a['ratio']}")
if __name__ == "__main__": show(main(sys.argv[1], "atai2" if "--nidome" in sys.argv else "atai"))
