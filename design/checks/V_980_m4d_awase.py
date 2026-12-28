"""M4 の d の「両辺の突き合わせ」（表 5085c57b の 2.3 節）。V 検証の副 V-980-d。N 計算の組み立て kumu980.py は読み込まない。
  python V_980_m4d_awase.py kiroku OUT...  各 OUT/log の歩ごとに、d_n と右辺を組み、|差| ÷ 線（kou × tenkyoku × 2^-53）を出す
  python V_980_m4d_awase.py chikara OUT    （go980.sh と同じ環境の中で）保存した段の状態から、力の仕事 P を表の 1 節の式で組み直し、記録の work と比べる
値（P・E など）は出さない。出すのは比だけ。"""
import sys, json, math, os
def yomu(d):
    h, r = None, []
    for l in open(d + "/log"):
        q = json.loads(l); assert "died" not in q, "died"; h = q.get("head", h)
        if "rec" in q: r.append(q["rec"])
    assert [a["k"] for a in r] == list(range(len(r))) and len(r) > 1; return h, r
def ryouhen(a):
    """(左辺, 右辺, 線, P)。左辺の長さの差は L0・L1 から（表の式）と dsurf から（台本の欄）の 2 通り"""
    k, E, P = a["kn"], a["E_step"], a["work"]; sg = k["sg"]
    hi = [math.fsum([E["after"], -E["before"], w, -P, E["visc"]]) for w in (sg*(k["L1"] - k["L0"]), a["dsurf"])]
    mi = math.fsum([-2*k["work_s"], -k["work_e"], -k["drop"], sg*k["mu"]*k["dA"]])
    sen = (E["before"] + E["after"] + sg*(k["L0"] + k["L1"]) + abs(P) + E["visc"])*(k["n_pts"] + 2*k["n_curve"])*2.**-53
    return hi, mi, sen, P
def kiroku(ds):
    au = True
    for d in ds:
        h, r = yomu(d); assert h["force"] is True and h["load"] is False and h["ten"] == 256 and h["N"] == 16 and h["U"] == [0., 0.] and h["kn"] is True, "頭が違う"
        for a in r[1:]:
            hi, mi, sen, P = ryouhen(a); q = [abs(x - mi)/sen for x in hi]; o = min(abs(x + P - mi)/sen for x in hi); g = min(abs(x + 2*P - mi)/sen for x in hi); ok = max(q) <= 1 and o > 1 and g > 1; au &= ok
            print(f"{h['name']} 歩 {a['k']}：|差|/線 = {q[0]:.1e}（L0・L1 から）{q[1]:.1e}（dsurf から）。P を落とす {o:.1e}、符号を逆 {g:.1e}。{'ok' if ok else 'BAD'}")
    print("両辺：" + ("合う" if au else "合わない")); return not au
def chikara(d):
    """表の 1 節の式と数を、ここに書き下ろす（mondai980.py の force と kotei980.json の M.chikara を使わない）"""
    import numpy as np; here = os.environ["DAI"]; sys.path.insert(0, here); import run980 as Q
    Q.KAZU = here + "/tameshi_kazu.json"; name = os.path.basename(d.rstrip("/")); Q.prepare(name); h, r = yomu(d); bad = False; T3 = Q.T3; omoi = {"l": dict(L=1e-3, H=1.), "h": dict(L=1., H=1e-3)}[name.split("_")[1]]
    for a in r[1:]:
        z = np.load(f"{d}/st_{a['k']:03d}.npz"); S = Q.RM.space(z["cm"])["S"]; y = z["ym"]; tau = 1.8/16**2; t = (a["k"] - .5)*tau; g = 3*math.cos(2*math.pi*t/.4 + .3); c = {}; M = 0.; s = np.zeros(2); assert a["cells"] == [0, 0]
        for p in "LH": x, w_, w = S.pts[p]; X, Y = 2*np.pi*(x - .5) + .2, 2*np.pi*(w_ - .5) + .7; c[p] = np.sin(X)*np.cos(Y), -np.cos(X)*np.sin(Y); s += omoi[p]*np.array([w @ c[p][0], w @ c[p][1]]); M += omoi[p]*w.sum()
        m = s/M; P = 0.; zen = np.zeros(2)
        for p in "LH": x, w_, w = S.pts[p]; u, v, _ = T3.vel(S, p, y, x, w_); P += tau*g*omoi[p]*float(w @ (u*(c[p][0] - m[0]) + v*(c[p][1] - m[1])))
        q = abs(P/a["work"] - 1); ok = q <= 1e-10; bad |= not ok; print(f"{name} 歩 {a['k']}：力の仕事を組み直した比のずれ {q:.1e}（線 1e-10）{'ok' if ok else 'BAD'}")
    return bad
if __name__ == "__main__": sys.exit(kiroku(sys.argv[2:]) if sys.argv[1] == "kiroku" else chikara(sys.argv[2]))
