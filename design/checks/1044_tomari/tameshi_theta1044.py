"""theta1044 の試し（走りの状態を開かない）。bash tameshi_theta1044.sh から。
  --go：語の決まりを、作った列だけで見る。線に届かずに止まる口も、偽の台本で見る
  --tsukuru OUT/名 ファイル：円に、作った渦（走りの数ではない）を入れた状態を、s_002 の形で書く（秒とメモリを見るため）
  --kuraberu log 出た字：格子 16 で新しく流した 3 歩目の列（log）と、theta1044.py の 64 点の列が、書いた 5 桁の全部で同じか"""
import sys, os, json, types; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); bad = 0
def row(w, ok):
    global bad; bad += not ok; print("通る" if ok else "外れ", w)
def go():
    import theta1044 as T; t = 3.235e-12; v = T.TOMATTA; ok = [5e-7, 1e-12]; fue = [7e-7, 5e-12, 6e-12, 8e-12, 9e-12, 1.1e-11, v]; soko = [7e-7] + [v]*6; half = [v*3**(6 - i) for i in range(7)]; osoi = [7e-7, 4e-10, 1e-10, 9e-11, 6e-11, 5e-11, v]; m = lambda b: [7e-7] + [b]*6; low = [7e-7, 9e-13]
    f = lambda a, b, c, p="L": {q: {"L": x if p == "L" else ok, "H": x if p == "H" else ok} for q, x in ((64, a), (128, b), (256, c))}
    for w, o, want in [("標本の底（両方届く）", f(fue, low, low), "標本の底（相 L、64 点の列は「1 度下がってから増えた"), ("標本の底（H の相）", f(fue, low, low, "H"), "標本の底（相 H"), ("標本の底（128 は届かず 256 で届く）", f(soko, m(4e-12), low), "標本の底（相 L、64 点の列は「底に張り付いた"), ("標本の底ではない", f(soko, m(1.1e-11), m(1.3e-11)), "標本の底ではない"), ("256 だけ届くが 128 が下がらない", f(fue, m(4.9e-12), low), "⑤ 分けられない（どの形にも"),
        ("128 と 256 の一方だけ届かない（逆）", f(fue, low, m(4e-12)), "⑤ 分けられない（どの形にも"), ("減り続ける", f(half, half, half), "② 減り続ける途中"), ("底に着くのが遅い", f(osoi, low, low), "⑤ 分けられない（どの形にも"), ("64 点で線に届いた", f(ok, ok, ok), "①へ戻る"), ("止まった値が違う", f([x*1.02 for x in soko], low, low), "①へ戻る"), ("回数が違う", f(fue[1:], low, low), "①へ戻る"), ("有限でない", f(fue, [7e-7, float("nan")], low), "⑤ 分けられない（有限でない")]: row(w, T.yomu(o, t).startswith(want))
    k = T.KIROKU; row("対照：合う", T.taisho({64: k})); row("対照：2 % 違う", not T.taisho({64: dict(k, H=[4.58e-7, 4.54e-13])})); row("対照：回数が違う", not T.taisho({64: dict(k, L=k["L"] + [1e-13])})); row("対照：nan", not T.taisho({64: dict(k, L=[5.69e-7, float("nan")])}))
    st = types.SimpleNamespace(LOG=dict(theta_it=[[1., 2.], [3., 4.]]))
    def tomaru(s):
        def f(): raise RuntimeError(s)
        return f
    row("線に届かない時も、列を取る", T.retsu(st, tomaru("stop line not reached: theta 1 > 0 (N = 36)")) == [3., 4.])
    try: T.retsu(st, tomaru("stop line not reached: map 1 > 0")); row("ほかの線で止まったら、通さない", False)
    except RuntimeError: row("ほかの線で止まったら、通さない", True)
def tsukuru(out, f):
    sys.path.insert(0, os.environ["KI"] + "/design/checks/980_dai"); import run980 as Q, numpy as np; np.seterr(all="ignore"); Q.prepare(os.path.basename(out)); w = 2*np.pi; Q.FIELD = lambda p, x, y: (.37*np.sin(w*x + 1.)*np.cos(w*y + .2), -.37*np.cos(w*x + 1.)*np.sin(w*y + .2)); P, y = Q.first(); os.makedirs(os.path.dirname(f), exist_ok=True); np.savez(f, c1=P["c"], y1=y, cells=np.zeros(2, int))
def kuraberu(log, deta):
    q = next(json.loads(l)["rec"]["stop"]["theta_it"] for l in open(log) if l.startswith('{"rec": {"k": 3,')); w = [" ".join(f"{x:.4e}" for x in a) for a in q]; s = [l.split("：")[1].strip() for l in open(deta) if l.startswith("  64 点")]; row("格子 16 の 3 歩目：新しい走りの記録の列と同じ（2 相）", len(w) == 2 and w == s); row("128・256 点の行も出る", sum(l.startswith(("  128 点", "  256 点")) for l in open(deta)) == 4)
if __name__ == "__main__": a = sys.argv[1:]; a = a[1:] if a[0] not in ("--go", "--tsukuru", "--kuraberu") else a; {"--go": go, "--tsukuru": tsukuru, "--kuraberu": kuraberu}[a[0]](*a[1:]); sys.exit(bool(bad))
