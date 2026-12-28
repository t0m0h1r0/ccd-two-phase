"""波の組の、流す前の条件（V_980_sen.md 2 節（イ））の②③を、厳密な界面だけから数える。歩は流さない。go980.sh DIR/W_l_24_1 chi [--nt 時刻の数] [--made 始めの何点だけ] [--kazu FILE]
chi = max_t |体積力と荷重の汎関数|_* / max_t |gamma (kappa - 平均) n の汎関数|_*。双対のノルム：発散 0 の拘束の空間の、密度の重みの質量（T 理論の決め：980_chi_kotae.md e4c11125 と 8137514287）。
wake：同じ分母で、軽い相（L）・重い相（H）の体積力と界面の荷重（j）を 1 つずつ。勾配の分の打ち消しが在るので、和は chi にならない。
mado：線 10t の窓 Delta_3/F の見積もり（格子 48）。Delta_3 = 2.0e-5（V_980_sen.md、中点則だけの見込み）、F は停止の線いっぱい .03 T h^4/(eps sqrt(8 pi gamma R))（980_tashikame.md 12.3 節の (t)）。
仮 7：kappa R の最小。仮 8：節点の間隔 |X'|/h の範囲（始めの曲線 × 長さの伸び）。仮 17：帯の幅 W max kappa。"""
import sys, os, json, time, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
def mado(eps, T, g, R, N=48): return 2.0e-5/(.03*T/N**4/(eps*np.sqrt(8*np.pi*g*R)))
def main(out, nt=16, kazu=None, made=None):
    import run980 as Q, scipy.linalg as sl; from theta import Curve as FC; from curve import evalz; t0 = time.time()
    Q.KAZU = kazu; Q.prepare(os.path.basename(out), aruku=False); w, D, RM, T3 = Q.MON.nami, Q.D, Q.RM, Q.T3; import start145 as ST, mondai980 as MO; r = {k: [] for k in ("all", "k", "L", "H", "j", "kap", "len")}
    t1 = time.time()
    for t in np.linspace(0., Q.TE, nt)[:made]:
        c = ST.interp(MO.koutouka(lambda q: complex(*w.ctr) + w.rho_(q, t)*np.exp(1j*q), Q.NC)); P = RM.space(c); S, Z = P["S"], P["Z"]; M = sl.cho_factor(Z.T @ (np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*S.M) @ Z); V = {q: Z.T @ w.load(D, P, t, q) for q in "LHjk"}; V["all"] = V["L"] + V["H"] + V["j"]
        for q, v in V.items(): r[q].append(float(np.sqrt(v @ sl.cho_solve(M, v))))
        z = FC(w.curve(t)); p = 2*np.pi*np.arange(4096)/4096; a, b = z.ev(p, 1), z.ev(p, 2); kp = (np.conj(a)*b).imag/np.abs(a)**3; r["kap"].append((kp.min(), kp.max())); r["len"].append(np.abs(a).mean())
    s = np.abs(evalz(Q.c0, np.arange(0, Q.NC, 1/64), 1))*Q.N; g = np.array(r["len"])/r["len"][0]; k = max(r["k"]); return dict(name=os.path.basename(out), eps=w.eps, jikoku=nt, kazoeta=made or nt, chi=max(r["all"])/k, wake={q: max(r[q])/k for q in "LHj"}, chi_t=[round(v/k, 4) for v in r["all"]], mado_48=mado(w.eps, Q.TE, w.g, w.R), kari7_kappaR_min=min(q[0] for q in r["kap"])*Q.R, kari8_aida=[float(s.min()*g.min()), float(s.max()*g.max())], kari17_W_kappa=T3.THETA*max(q[1] for q in r["kap"]), secs=time.time() - t0, secs_junbi=t1 - t0)
if __name__ == "__main__": a = sys.argv[1:]; print(json.dumps(main(a[0], int(a[a.index("--nt") + 1]) if "--nt" in a else 16, os.path.abspath(a[a.index("--kazu") + 1]) if "--kazu" in a else None, int(a[a.index("--made") + 1]) if "--made" in a else None), default=float))
