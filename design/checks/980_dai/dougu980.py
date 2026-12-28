"""道具の走りの照らし：dougu980.py ARI NASHI [--kn]。状態（s_*・st_*）と、時間のほかの全部の欄がビットで同じかと、1 歩の秒・メモリを出す。違えば外れ（符号 1）。
--kn：ΣK_n を全歩へ歩の比で延ばす。固定の表の式（kotei980.json の K.shiki・K.shiki_U）が入っていればその 1 つだけを出し、流れの在る組は U を引いた形を E'(0)/10000（古い点の求積）と、流れも力も無い組は V/10000 と比べ、内か外かを書く。空なら候補の全部を並べる（語は付けない）。"""
import sys, json, glob, os, numpy as np; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import kumu980 as KU, kotei980 as KO
TIME = {"secs", "step_secs", "step_cpu", "rss_GB", "kn"}
def hazure(a, b):
    """違う所の一覧（空なら、ビットで同じ）"""
    o = []; f = lambda d: {os.path.basename(p) for p in glob.glob(d + "/s*_*.npz")}; A, B = f(a), f(b)
    if A != B or not A: o.append(f"状態のファイルの組が違うか、無い（{len(A)}・{len(B)}）")
    for n in sorted(A & B):
        x, y = np.load(f"{a}/{n}"), np.load(f"{b}/{n}")
        if set(x.files) != set(y.files) or any(x[k].dtype != y[k].dtype or x[k].shape != y[k].shape or x[k].tobytes() != y[k].tobytes() for k in x.files): o.append(n)
    (h, r, e), (g, s, d) = KU.load(a), KU.load(b); cut = lambda q: json.dumps({k: v for k, v in q.items() if k not in TIME}, sort_keys=True)
    if not (h["kn"] is True and g["kn"] is False and cut(h) == cut(g)): o.append("head（足しの有りと無しの組でないか、設定が違う）")
    if not (all("kn" in q for q in r[1:]) and not any("kn" in q for q in s)): o.append("kn の欄の有無")
    if len(r) != len(s) or len(r) < 2 or len(A) != 2*len(r) - 1: o.append("歩の数")
    o += [f"記録 {q['k']}: " + ",".join(k for k in {*q, *p} - TIME if json.dumps(q.get(k)) != json.dumps(p.get(k))) for q, p in zip(r, s) if cut(q) != cut(p)]
    if not (e and d and e["E_next"] == d["E_next"]): o.append("終わりの欄")
    return o
def hiyou(a, b):
    (h, r, e), (_, s, d) = KU.load(a), KU.load(b); m = lambda v: float(np.median(v)); q = lambda f, R: [f(x) for x in R[1:]]; x, y, k = m(q(lambda z: z["step_secs"], r)), m(q(lambda z: z["step_secs"], s)), m(q(lambda z: z["kn"]["secs"], r)); return dict(steps=len(r) - 1, step_ari=x, step_nashi=y, kn=k, kn_max=max(q(lambda z: z["kn"]["secs"], r)), ratio=x/y, kn_over_step=k/y, all_ari=e["secs"], all_nashi=d["secs"], cpu_ari=e["cpu"], cpu_nashi=d["cpu"], peak_ari=e["peak_GB"], peak_nashi=d["peak_GB"], rss_up=sum(q(lambda z: z["kn"]["rss_up_GB"], r)))
def main(a, b, kn=False, shiki=None):
    o = hazure(a, b); print("状態と記録：" + ("ビットで同じ" if not o else "外れ：" + "・".join(o[:8]))); c = hiyou(a, b); print(" ".join(f"{k}={v:.4g}" for k, v in c.items()))
    if KU.load(a)[0]["N"] == 24: q = (c["step_ari"] + .6)/6.; print(f"費用の比（足し有りの 1 歩の秒 + 門の分 .6）/6.0 = {q:.2f}。段 1 + 段 2 の見積もり 98 コア時間に掛けると {98.4*q:.0f}（続ける条件は 210 以下）")
    if kn:
        shiki = shiki or {U: KO.Kazu().d["K", "shiki_U" if U else "shiki"] for U in (False, True)}
        h, r, e = KU.load(a)
        for U in (False, *([True] if h["U"] != [0., 0.] else [])):
            S = {}; [S.__setitem__(k, S.get(k, 0.) + v) for q in r[1:] for k, v in KU.K(q, h["SGM"], U).items()]; ref = (r[1]["kn"]["before_U"] + r[0]["surf_U"])/1e4 if U else KU.V(r, h)/1e4 if h["U"] == [0., 0.] and not h["force"] else None; print("u' - U の形" if U else "u のままの形", f"（{len(r) - 1} 歩を {h['M']} 歩へ延ばす）", "" if ref is None else ("E'(0)" if U else "V") + f"/10000 = {ref:.3e}")
            one = shiki[U] and tuple(shiki[U])
            for k, v in S.items() if not one else [(one, S[one])]: v = v*h["M"]/(len(r) - 1); print("  " + "/".join(k), f"{v:.3e}", "" if not one or ref is None else "内" if v <= ref else "外（本の組を流さず P 統括へ）")
    return bool(o)
if __name__ == "__main__": z = [x for x in sys.argv[1:] if x != "--kn"]; sys.exit(main(*z, "--kn" in sys.argv))
