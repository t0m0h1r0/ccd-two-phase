"""固定の後の比べ。cmp_ref.py 元の走り 自分の状態 自分の台本 N 元の台本の所 歩…  （環境は env.sh の theoremA）
点：自分の曲線の「空間の自分の点」（8×8・16×16）。元の速度は元の読み手（r2space.Space と vel）で、自分の速度は自分の読み手で読む。"""
import sys, importlib.util, numpy as np
RUN, MY, SRC, NG, REF = sys.argv[1:6]; steps = [int(a) for a in sys.argv[6:]]; NG = int(NG); sys.argv = ["x"]
sp_ = importlib.util.spec_from_file_location("mine190", SRC); C = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(C)
sys.path[:0] = [REF, REF+"/setups"]
import fastA, r3t, t4, r2space as R, r3r_d as T3
assert R.Space.PAD == 1
o = []
def one(n, tag, ck, yk, mc, my):
    b = np.load(f"{RUN}/{tag}_{n:03d}.npz"); c = np.asarray(b[ck]); S = R.Space(c, NG, {"L": .01, "H": .01}, ngc=16)
    pts, _, _ = C.quad(C.Cut(mc, NG), 8, 16, 21); r = [np.abs(c-(mc[:, 0]+1j*mc[:, 1])).max()]
    for al, p in enumerate("LH"):
        x, y, w = pts[al]; m = C.vel(NG, my, al, x, y); u, v, bad = T3.vel(S, p, b[yk], x, y); g = ~bad
        d = np.stack([u-m[:, 0], v-m[:, 1]], 1)[g]; r += [np.sqrt(np.sum(w[g][:, None]*d**2)), np.abs(d).max(), int(bad.sum())]
    print("%s %3d | 曲線 %.1e | L: L2 %.1e 最大 %.1e 読めず %d | H: L2 %.1e 最大 %.1e 読めず %d" % (tag, n, *r), flush=True)
if __name__ == "__main__":
    for n in steps:
        a = np.load(f"{MY}/s_{n:03d}.npz"); one(n, "s", "c1", "y1", a["c"], a["y"])
