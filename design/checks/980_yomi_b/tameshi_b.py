"""読みの台本 yomi_b.py の試し。作った入力と、偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I tameshi_b.py <moto> <kotei980.json> <980_LINES.md> <空の置き場>
置き場の下に、隔離した木（yomi_b.py の写しと、偽の tools/ops/open_gate.py）を作り、偽物が使われている事を先に確かめてから流す。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, math, shutil, hashlib, subprocess, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsukuri_b as TS

NISE_MON = '''"""偽の門（試しだけ）。隣の yurushi.json に在る組だけを許し、聞かれた順を kiroku.txt に書く。git は呼ばない"""
import json, os
NISE = True
D = os.path.dirname(os.path.abspath(__file__))
def require_open(han, kumi):
    open(D + "/kiroku.txt", "a").write(han + " " + kumi + "\\n")
    if [han, kumi] not in json.load(open(D + "/yurushi.json")):
        raise SystemExit("偽の門：許さない " + kumi)
    return "0" * 40
'''
HAN = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
GS, GM = "980-S-dan1", "980-M4abc-dan1"
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + (f"  {to}" if to else ""), flush=True)


# ---- read145.py（1d9f1128）の area・shape・pressure の写し。読みの台本の式と、別の道具（t4.Op）で照らす
def area(c):
    o = TS.MO["Op"](c)
    return .5 * float(o.W @ (o.X * o.Nv).sum(1))


def shape(c):
    o = TS.MO["Op"](c); A = area(c); x, y = o.X.T; cx, cy = .5 * float(o.W @ (x * x * o.Nv[:, 0])) / A, .5 * float(o.W @ (y * y * o.Nv[:, 1])) / A
    return float(np.abs(np.abs(TS.MO["evalz"](c, np.arange(0, len(c), 1 / 64)) - cx - 1j * cy) - math.sqrt(A / math.pi)).max()) / TS.R


def pressure(c0, cm, c1):
    Op = TS.MO["Op"]
    o, a, m, e = Op(c0), Op(c1), Op(cm), Op((c0 + c1) / 2); den = o.sp + a.sp; g, n, d = (np.zeros(2 * len(c0)) for _ in range(3)); Mg = (m.P * (m.W * m.sp)[:, None]).T @ m.P
    for q in (0, 1): g[q::2] = (o.W * (o.Xp[:, q] + a.Xp[:, q]) / den) @ o.dP; n[q::2] = (e.W * e.Nv[:, q]) @ e.P; d[q::2] = np.linalg.solve(Mg, (m.W * m.Nv[:, q]) @ m.P)
    return float((d @ g) / (n @ d) * math.sqrt(area(c0) / math.pi) - 1)


def B_hikizan_nashi(c, ga):
    """987_kotae.md（427d8249）5.3 節の、引き算の無い式。倍精度"""
    n = len(c); g, w = np.polynomial.legendre.leggauss(30)
    s = (np.arange(4 * n)[:, None] / 4 + (g + 1)[None] / 8).ravel(); W = np.tile(w / 8, 4 * n); c = c - c.mean()
    z, p = TS.MO["evalz"](c, s), TS.MO["evalz"](c, s, 1); r = np.abs(z); rs, ts = (np.conj(z) * p).real / r, (np.conj(z) * p).imag / r**2
    rt = rs / ts; dt = W * ts; A = (r * r) @ dt / 2; I = r @ dt; V = (r - I / (2 * math.pi))**2 @ dt
    return math.sqrt(2 * ga * (float((rt**2 / (r + np.sqrt(r * r + rt**2))) @ dt) - 2 * math.pi * V / (math.sqrt(4 * math.pi * A) + I)))


def F_te(q, u0=None, tau0=None):
    """床 F の手の数（元の数から）"""
    S2 = q.kata == "S2"; t = q.h["tau"]; ks = [k for k in range(1, TS.M + 1) if not S2 or k * t <= .25]
    f = sum(2 * q.ds[k - 1] + q.de[k - 1] + (q.Phi[k - 1] / (t * .01))**.5 * (q.th[k - 1] + q.mp_[k - 1]) for k in ks)
    return f + 10 * max(u for k, u in enumerate(u0) if k * tau0 <= .25) if S2 else f


def sen_te(q):
    """線 1〜4 の worst の手の数（MA）"""
    d, V, R, S, w = [q.d(n) for n in range(4)], [q.mae(k + 1) for k in range(4)], 0., 0., {k: -1e9 for k in ("1", "1a", "2", "3", "4")}
    for n in range(4):
        K = TS.K(q, n); R += d[n] + q.s[n]; S += max(q.s[n], 0)
        for k, x in (("1", d[n] + q.s[n] - q.Phi[n] - K), ("1a", d[n] - K), ("2", R - V[n] / 1000), ("3", -V[n] / 100 - R), ("4", S - V[n] / 1000)): w[k] = max(w[k], x)
    return w


def main(moto, kotei, hyou, oki):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; doc = ki + "/design/checks/980_yomi_b"
    os.makedirs(ops); os.makedirs(doc); shutil.copy(HERE + "/yomi_b.py", doc)
    open(ops + "/open_gate.py", "w").write(NISE_MON)
    yurusu = lambda *g: (json.dump([[HAN, x] for x in g], open(ops + "/yurushi.json", "w")), open(ops + "/kiroku.txt", "w").close())
    s = importlib.util.spec_from_file_location("yomi_b_utsushi", doc + "/yomi_b.py"); Y = importlib.util.module_from_spec(s); s.loader.exec_module(Y)
    # ---- 偽物が使われている事を、先に確かめる
    yurusu(); f = Y.mon()
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == ki
    try: subprocess.run(["git", "--version"]); ok = False
    except OSError: pass
    miru("偽の門が使われ、git は呼べない", ok)
    if not ok: sys.exit("本物の門に届き得る：流さない")
    TS.moto(os.path.abspath(moto)); hs = hashlib.sha256(open(hyou, "rb").read()).hexdigest()
    # ---- 道具：曲線の基底、B_N、線 8 の 3 つの式を、別の台本の道具と照らす
    jet = [[float(Y.KI[a][0]), float(Y.KI[a][1]), 2 * float(Y.KI[a][2])] for a in range(5)]      # 節点での値・1 階・2 階（c_{j-2}..c_{j+2}）
    te = [[1/90, -1/20, 11/60], [2/9, -2/5, 4/15], [8/15, 0, -9/10], [2/9, 2/5, 4/15], [1/90, 1/20, 11/60]]
    miru("基底の節点の値・1 階・2 階が、CCD の記号からの手の数と合う", np.abs(np.array(jet) - te).max() < 1e-14)
    for n, w in ((24, 2.203e-7), (60, 1.985e-9)):
        nc = 2 * n // 3; a = np.zeros((nc, nc))
        for i in range(nc):
            for k, v in ((0, 8/15), (1, 2/9), (-1, 2/9), (2, 1/90), (-2, 1/90)): a[i, (i + k) % nc] += v
        c = np.linalg.solve(a, .5 + .5j + .26 * np.exp(2j * np.pi * np.arange(nc) / nc)); b = float(Y.BN(c, .1)[0]); x = float(TS.MO["bn"](c, .1)[0])
        miru(f"B_N（等間隔の円、格子 {n}）：README の公開の数・bn980.py・引き算の無い式", abs(b / w - 1) < 5e-4 and abs(b / x - 1) < 1e-14 and abs(b / B_hikizan_nashi(c, .1) - 1) < 1e-4, f"{b:.4e} 比 {b/x-1:.1e} {b/B_hikizan_nashi(c, .1)-1:.1e}")
    r = np.random.default_rng(1); z = lambda e: TS.marui(.5 + .5j, fukintou=True) + e * (r.normal(size=16) + 1j * r.normal(size=16)); sa = [0, 0, 0]
    for e in (1e-9, 1e-5, 1e-3):
        c0, cm, c1 = z(e), z(e), z(e)
        for i, (p, q) in enumerate(((Y.menseki(c0) / area(c0) - 1, 0), (Y.katachi(c0, .26), shape(c0)), (Y.atsuryoku(c0, cm, c1) * math.sqrt(Y.menseki(c0) / math.pi) - 1, pressure(c0, cm, c1)))): sa[i] = max(sa[i], abs(p - q))
    miru("面積・形・圧力の式が、read145.py（1d9f1128）の area・shape・pressure と合う", max(sa) < 5e-14, " ".join(f"{v:.1e}" for v in sa))
    BN0, memo, at0, waku = Y.BN, {}, Y.atsuryoku, []
    Y.BN = lambda c, g: memo.setdefault((c.tobytes(), g), None) or memo.__setitem__((c.tobytes(), g), BN0(c, g)) or memo[c.tobytes(), g]
    def at(c0, cm, c1): waku.append(max(abs(c0.mean() - c1.mean()), abs(cm.mean() - c1.mean()))); return at0(c0, cm, c1)
    Y.atsuryoku = at
    # ---- 開いた物の記録
    hiraita, kiku = [], [False]
    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)): hiraita.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)
    def yomu(dan1, out, hy=hyou):
        hiraita.clear(); kiku[0] = True
        try: Y.main(dan1, os.path.dirname(dan1) + "/kotei980.json", hy, out)
        finally: kiku[0] = False
        return json.load(open(out)), json.load(open(out + ".shousai.json"))
    # ---- 場合ごと
    yurusu(GS, GM); kake = lambda d: all(v == {"pass": None, "worst": None} for v in d["lines"].values()) and d["F"] is d["ident_dn_max"] is d["p_RA_max"] is d["p_nominalR_max"] is None
    aru = {"S0": {"5", "8"}, "S1": {"5", "8"}, "S2": {"7", "8"}, "MA": {"1", "1a", "2", "3", "4"}}
    for na, (_, kitai, ka) in TS.BAAI.items():
        G = TS.tsukuru(na, hs, kotei, oki); o, sai = yomu(f"{oki}/{na}/dan1", f"{oki}/{na}/out.json"); w = []
        if set(o["runs"]) != set(TS.NA_S + TS.NA_M): w.append("走りの名")
        for n, q in o["runs"].items():
            soto, gy, go, comp = kitai.get(n, ("", None, None, True)); k = n.split("_")[0]; L = q["lines"]
            if q["complete"] != comp or (sai[n]["row"], sai[n]["word"]) != (gy, go): w.append(f"{n}：complete {q['complete']} 行 {sai[n]['row']} 語 {sai[n]['word']}")
            if not comp:
                if not kake(q) or q["hyou_ok"] != (na != "hyou_head" and na not in ("dir_nai", "log_kire")): w.append(f"{n}：欠けの形")
                continue
            if {x for x, v in L.items() if v["pass"] is False} != set(soto.split()) or {x for x, v in L.items() if v["pass"] is None} != set(L) - aru[k]: w.append(f"{n}：線 {[x for x, v in L.items() if v['pass'] is False]}")
            if any((v["worst"] <= 0) != v["pass"] for v in L.values() if v["pass"] is not None): w.append(f"{n}：worst の符号")
            if k == "MA":
                t = sen_te(G[n]); w += [f"{n}：線 {x} の値 {L[x]['worst']} {t[x]}" for x in t if abs(t[x] - L[x]["worst"]) > 2e-16]
                if abs(q["ident_dn_max"] - max(abs(v) for v in G[n].yohaku)) > 2e-16 or q["F"] is not None or q["p_RA_max"] is not None: w.append(f"{n}：恒等式・F")
            else:
                z0 = n.replace(k, "S0").rsplit("_", 1)[0] + "_1"
                if o["runs"][z0]["complete"] or k != "S2":
                    t = F_te(G[n], G[z0].u, G[z0].h["tau"])
                    if abs(q["F"] / t - 1) > 1e-12: w.append(f"{n}：F {q['F']} {t}")
                elif q["F"] is not None: w.append(f"{n}：F が出た")
                if q["p_RA_max"] is None or q["ident_dn_max"] > 1e-15: w.append(f"{n}：圧力・恒等式")
        for x, v in ka.items():
            q = o["sheets"][x]
            if (q["row"], q["word"]) != tuple(v): w.append(f"紙 {x}：行 {q['row']} 語 {q['word']}")
            if v == (None, None) and all(o["runs"][n]["complete"] for n in (TS.NA_S if x == "S" else TS.NA_M)) and "語はまだ出ない" not in q["note"]: w.append(f"紙 {x}：語はまだ出ない、が無い")
        if na.startswith("sen8_") and na.endswith("dake"):
            b = {x: v["hidari"] <= v["migi"] for x, v in sai["S0_l_24_1"]["sen"]["8"].items()}; t = "名目" if "meimoku" in na else "R_A"
            if b["圧力 R_A"] != (t == "名目") or b["圧力 名目の R"] != (t == "R_A") or not b["形"] or b["面積"] != (t == "名目") or "割れた" not in o["sheets"]["S"]["note"]: w.append(f"分の割れ方 {b}")
        riyuu = {"hosuu_320": "head の M ","hosuu": "head の M ", "tau": "head の tau ", "T": "head の T ", "kotei_sha": "sha256", "kotei_sha_nai": "sha256", "area_kuichigai_S": "歩 2 の記録の area", "area_kuichigai_M": "歩 0 の記録の area", "log_kae": "log の SHA-256", "bussei": "head の rL "}.get(na)
        if riyuu and not all(riyuu in sai[n]["wake"][0] for n in kitai): w.append(f"欠けの訳 {[sai[n]['wake'] for n in kitai]}")
        if na == "cells":
            if max(waku) > .021 or "替わった歩：3" not in o["sheets"]["S"]["note"]: w.append(f"枠 {max(waku)}")
        miru("場合 " + na, not w, "／".join(w)); waku.clear()
        if na not in ("zenbu", "cells"): shutil.rmtree(f"{oki}/{na}")
    # ---- 表の食い違い、門
    yurusu(GS, GM); h2 = oki + "/hyou2.md"; open(h2, "wb").write(open(hyou, "rb").read() + b"\n"); o, _ = yomu(oki + "/zenbu/dan1", oki + "/o_hyou.json", h2)
    miru("表の字が 1 字違う：全部 hyou_ok = false、語なし", all(not q["hyou_ok"] and not q["complete"] and kake(q) for q in o["runs"].values()) and all(q["word"] is None and "語を出さない" in q["note"] for q in o["sheets"].values()))
    d = oki + "/zenbu/dan1/"; mon = ops + "/kiroku.txt"
    for g, mise in ((GS, "S"), (GM, "MA")):
        yurusu(g); o, _ = yomu(d[:-1], oki + "/o_mon.json"); a = [x for x in hiraita if x.startswith(d[:-1])]; i = [j for j, x in enumerate(hiraita) if x == mon]; j = [j for j, x in enumerate(hiraita) if x.startswith(d[:-1])]
        miru(f"許しが {g} だけ：ほかの組の物は開かず、門が先", len(a) > 0 and all(x[len(d):].startswith(("S0_", "S1_", "S2_") if mise == "S" else "MA_") for x in a) and len(i) == 2 and max(i) < min(j) and set(o["runs"]) == set(TS.NA_S if mise == "S" else TS.NA_M) and "許しが無い" in o["sheets"]["MA" if mise == "S" else "S"]["note"] and open(mon).read().split("\n")[:2] == [f"{HAN} {GS}", f"{HAN} {GM}"])
    yurusu(); p = oki + "/o_nashi.json"
    try: yomu(d[:-1], p); t = False
    except SystemExit: t = True
    miru("許しが無い：何も開かず、出力も無い", t and not any(x.startswith(d[:-1]) for x in hiraita) and not os.path.exists(p))
    yurusu(GS, GM); kotei = oki + "/zenbu/kotei980.json"; c = lambda *a: subprocess.run([sys.executable, "-I", doc + "/yomi_b.py", *a], capture_output=True, text=True); q = c(d[:-1], kotei, hyou, oki + "/o_cli.json")
    miru("命令で流しても同じ出力。画面は written だけ", q.returncode == 0 and q.stdout == "written\n" and json.load(open(oki + "/o_cli.json")) == json.load(open(oki + "/zenbu/out.json")))
    yurusu(); q = c(d[:-1], kotei, hyou, oki + "/o_cli2.json"); miru("命令、許し無し：符号 1", q.returncode == 1 and not os.path.exists(oki + "/o_cli2.json"))
    print(f"合う {len(OK)}・外れ {len(NG)}（場合 {len(TS.BAAI)}）"); return 1 if NG else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
