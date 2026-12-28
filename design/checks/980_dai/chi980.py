"""波の組の、流す前の条件（V_980_sen.md 2 節（イ））の②③を、厳密な界面だけから数える。歩は流さない。go980.sh DIR/W_l_24_1 chi [--kazu FILE]
chi = max_t |体積力と荷重の汎関数|_* / max_t |gamma (kappa - 平均) n の汎関数|_*。双対のノルムは、拘束の空間の、密度の重みの質量（shitsuryou）と、粘性の形＋質量（nensei）の 2 つを出す：どちらかは固定の表で決める。
仮 7：kappa R の最小。仮 8：節点の間隔 |X'|/h の範囲（始めの曲線 × 長さの伸び）。仮 17：帯の幅 W max kappa。"""
import sys, os, json, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
def main(out, nt=16, kazu=None):
    import run980 as Q, scipy.linalg as sl; from theta import Curve as FC; from curve import evalz
    Q.KAZU = kazu; Q.prepare(os.path.basename(out)); w, D, RM, T3 = Q.MON.nami, Q.D, Q.RM, Q.T3; import start145 as ST, mondai980 as MO; r = dict(f=[], k=[], fn=[], kn=[], kap=[], L=[])
    for t in np.linspace(0., Q.TE, nt):
        c = ST.interp(MO.koutouka(lambda q: complex(*w.ctr) + w.rho_(q, t)*np.exp(1j*q), Q.NC)); P = RM.space(c); S, Z = P["S"], P["Z"]; M = Z.T @ (np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*S.M) @ Z; A = M + Z.T @ S.A @ Z; F, K = Z.T @ w.load(D, P, t), Z.T @ w.load(D, P, t, "k"); n = lambda G, v: float(np.sqrt(v @ sl.solve(G, v, assume_a="pos"))); r["f"].append(n(M, F)); r["k"].append(n(M, K)); r["fn"].append(n(A, F)); r["kn"].append(n(A, K))
        z = FC(w.curve(t)); p = 2*np.pi*np.arange(4096)/4096; a, b = z.ev(p, 1), z.ev(p, 2); kp = (np.conj(a)*b).imag/np.abs(a)**3; r["kap"].append((kp.min(), kp.max())); r["L"].append(np.abs(a).mean())
    s = np.abs(evalz(Q.c0, np.arange(0, Q.NC, 1/64), 1))*Q.N; g = np.array(r["L"])/r["L"][0]; return dict(name=os.path.basename(out), jikoku=nt, chi_shitsuryou=max(r["f"])/max(r["k"]), chi_nensei=max(r["fn"])/max(r["kn"]), kari7_kappaR_min=min(k[0] for k in r["kap"])*Q.R, kari8_aida=[float(s.min()*g.min()), float(s.max()*g.max())], kari17_W_kappa=T3.THETA*max(k[1] for k in r["kap"]))
if __name__ == "__main__": a = sys.argv[1:]; print(json.dumps(main(a[0], kazu=os.path.abspath(a[a.index("--kazu") + 1]) if "--kazu" in a else None), default=float))
