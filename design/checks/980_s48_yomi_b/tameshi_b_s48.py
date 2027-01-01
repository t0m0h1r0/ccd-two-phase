"""yomi_b_s48.py の試し。作った入力と偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I -B tameshi_b_s48.py <moto> <kotei980.json> <980_LINES.md> <空の置き場>
moto：版 8447b7bf から取り出した ba.py・a14.py・curve.py・t4.py（crest/step/）と bn980.py（980_dai/）を置いた所。
作る走りは格子 48・節点 32・歩 20（門の行は 1・10・20。数の紙は T だけを替えた写し）。場合ごとに 2 本を作り直す。
head の sha256（17 ファイル）と commit は走りの版の値。写しの数の紙の SHA だけは、試しの側で定数を差し替える。
最後の 1 場合は、本の数の紙のまま歩 1280（門の行 129）で、定数を差し替えずに流す。"""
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
G = "980-S-dan3"
L, H = "S0_l_48_1", "S0_h_48_1"
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + (f"  {to}" if to else ""), flush=True)


def main(moto, kotei, hyou, oki):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; doc = ki + "/design/checks/980_s48_yomi_b"
    os.makedirs(ops); os.makedirs(doc)
    for f in ("yomi_b.py", "yomi_b_dan2.py", "yomi_b_s48.py"):
        shutil.copy(f"{HERE}/{f}", doc)
    open(ops + "/open_gate.py", "w").write(NISE_MON)

    def yurusu(*g):
        json.dump([[h, x] for h, x in g], open(ops + "/yurushi.json", "w")); open(ops + "/kiroku.txt", "w").close()

    s = importlib.util.spec_from_file_location("yomi_b_s48_utsushi", doc + "/yomi_b_s48.py")
    S = importlib.util.module_from_spec(s); s.loader.exec_module(S)
    Y = S.Y
    yurusu(); f = Y.mon()
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == ki
    try:
        subprocess.run(["git", "--version"]); ok = False
    except OSError:
        pass
    miru("偽の門が使われ、git は呼べない", ok)
    if not ok:
        sys.exit("本物の門に届き得る：流さない")
    TS.moto(os.path.abspath(moto))
    hs = hashlib.sha256(open(hyou, "rb").read()).hexdigest()
    M = 20
    TS.N, TS.NC, TS.M = 48, 32, M
    T = M * 1.8 / 2304
    kz_saki = oki + "/kotei980.json"
    ks, _ = TS.kotei_utsushi(kotei, kz_saki, T=T, tau_h2=1.8)

    def commit(c):
        def f(d):
            q = json.load(open(d + "/deguchi.json")); q.update(commit=c) if c else q.pop("commit")
            json.dump(q, open(d + "/deguchi.json", "w"))
        return f

    SHA_HON = dict(S.SHA17)
    S.SHA17["kotei980.json"] = ks

    def kaki_no_katachi(M):
        """門の行と出口の記録を、実の書き手（gate980.py・dan980.py）の形に"""
        def f(d):
            open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k, q=1e-15, qend=1e-15)) + "\n" for k in [1, *range(10, M + 1, 10)])
            q = json.load(open(d + "/deguchi.json"))
            q.update(gate_sha256=hashlib.sha256(open(d + "/gate.jsonl", "rb").read()).hexdigest(), hajime="2026-12-28T00:00:00Z", owari="2026-12-28T01:00:00Z", mon_h=0.)
            json.dump(q, open(d + "/deguchi.json", "w"))
        return f

    def tsukuru(d, name, kae=None, ks=ks, T=T, sha=None):
        q = TS.Moto(name, hs, ks, T)
        M = TS.M
        u = [1e-13 * min(1., .5 * k) for k in range(M + 1)]
        q.u, q.um = u, [10 * v for v in u]
        q.h.update(tau=T / M, sha256=dict(sha or S.SHA17))
        q.kowasu += [kaki_no_katachi(M), commit(S.NAGASHITA)]
        if kae:
            kae(q)
        q.write(f"{d}/{name}")
        return q

    kiroku, kiku = [], [False]

    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)):
            kiroku.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)

    def nagasu(na, kae=None, nai=()):
        d = f"{oki}/{na}"
        os.makedirs(d + "/dan3")
        for n in (L, H):
            if n not in nai:
                tsukuru(d + "/dan3", n, (kae or {}).get(n))
        yurusu((HAN, G))
        S.main(d + "/dan3", kz_saki, hyou, d + "/out.json")
        o = json.load(open(d + "/out.json")), json.load(open(d + "/out.json.shousai.json"))
        shutil.rmtree(d + "/dan3")
        return o

    def kitai(na, kae, soto="", row=None, word=None, comp=True, nai=(), ji=(), kami=None):
        """走り L の期待。H はいつも全部内"""
        o, sa = nagasu(na, {L: kae} if kae else None, nai)
        r = o["runs"][L]
        got = (" ".join(k for k, v in r["lines"].items() if v["pass"] is False), sa[L]["row"], sa[L]["word"], r["complete"])
        sh = o["sheets"]["S"]
        t = got == (soto, row, word, comp) and (sh["row"], sh["word"]) == (kami or (row, word)) and sa[H]["word"] is None and o["runs"][H]["complete"]
        t = t and all(x in sh["note"] for x in ji)
        miru(na, t, "" if t else f"{got} {sa[L]['wake']} {sa[L]['chui']} / H {sa[H]['word']} {sa[H]['wake']}")
        return sa[L]

    def set_(**k):
        return lambda q: [setattr(q, a, v(q) if callable(v) else v) for a, v in k.items()]

    def ato(f):
        return lambda q: q.ato.append(f)

    def kw(f):
        return lambda q: q.kowasu.append(f)

    def futatsu(*a):
        return lambda q: [f(q) for f in a]
    k1 = lambda x, i, v: [v if j == i else w for j, w in enumerate(x)]
    U = lambda v: set_(u=lambda q: k1(q.u, 2, v))
    UM = lambda v: set_(um=lambda q: k1(q.um, 3, v))
    r3 = dict(row=4, word="未達")

    o, sa = nagasu("zenbu")
    miru("全部内：語はまだ出ない", o["sheets"]["S"]["word"] is None and all(o["runs"][n]["complete"] and o["runs"][n]["lines"]["5"]["pass"] and o["runs"][n]["lines"]["8"]["pass"] for n in (L, H))
         and all(o["runs"][n]["lines"][k]["pass"] is None for n in (L, H) for k in ("1", "1a", "2", "3", "4", "6", "7")), str(o["sheets"]["S"]))

    # 線 5 の境
    kitai("sen5_u_shita", U(1e-11 * (1 - 1e-9)))
    kitai("sen5_u_choudo", U(1e-11))
    kitai("sen5_u_ue", U(1e-11 * (1 + 1e-9)), "5", **r3)
    kitai("sen5_haya_shita", UM(1e-9 * (1 - 1e-9)))
    kitai("sen5_haya_ue", UM(1e-9 * (1 + 1e-9)), "5", **r3)
    # 行 3：線 5 の外で、F = Σ e_n が 1e-11 を超える
    Fk = lambda v: set_(ds=[v / (2 * M)] * M, de=[0.] * M, th=[0.] * M, mp_=[0.] * M)
    kitai("F_shita", futatsu(U(2e-11), Fk(.999e-11)), "5", **r3)
    kitai("F_ue", futatsu(U(2e-11), Fk(1.001e-11)), "5", 3, "判定不能")
    kitai("F_ue_sen5_uchi", Fk(1e-9))

    # 線 8 の境。2 歩目の曲線だけを替える
    def magari(e=0., y=0.):
        def f(q):
            c = TS.marui(q.ctr, TS.R * (1 + e) / math.sqrt(1 + y * y / 2), yama=y)
            q.c = k1(q.c, 2, c)
        return f

    def bun(sa, na):
        return sa["sen"]["8"][na]["hidari"]
    kitai("sen8_menseki_shita", magari(e=4e-13))
    kitai("sen8_menseki_ue", magari(e=6e-13), "8", **r3)
    _, sa = nagasu("mitsumori_katachi", {L: magari(y=2e-5)})
    v0 = bun(sa[L], "形")
    for kata, b in (("shita", .998), ("ue", 1.002)):
        y = 2e-5 * b * 1e-5 / v0
        o, sa = nagasu("sen8_katachi_" + kata, {L: magari(y=y)})
        v, p = bun(sa[L], "形"), o["runs"][L]["lines"]["8"]["pass"]
        miru("sen8_katachi_" + kata, bun(sa[L], "面積") <= 1e-12 and (v <= 1e-5) == (kata == "shita") == p, f"形 / 線 = {v / 1e-5:.4f}、線 8 {p}")
    # 圧力の境。曲線の形を替えても平均の圧力は面積と一緒にしか動かないので、圧力を出す関数の値を差し替えて、線の当て方を見る
    moto_p = Y.atsuryoku
    for na, x, uchi in (("shita", .998e-6, True), ("ue", 1.002e-6, False), ("fu_shita", -.998e-6, True), ("fu_ue", -1.002e-6, False)):
        Y.atsuryoku = lambda c0, cm, c1, x=x: (1 + x) / TS.R
        o, sa = nagasu("sen8_atsuryoku_" + na)
        Y.atsuryoku = moto_p
        r = o["runs"][L]
        miru("sen8_atsuryoku_" + na, r["lines"]["8"]["pass"] is uchi and sa[L]["row"] == (None if uchi else 4) and bun(sa[L], "面積") <= 1e-12 and bun(sa[L], "形") <= 1e-5,
             f"R_A {r['p_RA_max']:.6e}、名目の R {r['p_nominalR_max']:.6e}")
    for na, x in (("nan", math.nan), ("inf", math.inf)):
        Y.atsuryoku = S.D.yuugen(lambda c0, cm, c1, x=x: x)
        o, sa = nagasu("hakari_" + na)
        Y.atsuryoku = moto_p
        miru("測りの圧力が " + na + "：行 10", sa[L]["row"] == 10 and sa[L]["word"] == "判定不能" and o["runs"][L]["lines"]["8"]["pass"] is None and o["runs"][L]["p_RA_max"] is None)

    # 有限でない数（S は行 1）
    nan = math.nan

    def kowase_rec(k, *michi, v=nan):
        def f(J):
            a = [q["rec"] for q in J if "rec" in q][k]
            for m in michi[:-1]:
                a = a[m]
            a[michi[-1]] = v
        return ato(f)
    dame = dict(row=1, word="判定不能", comp=False)
    ari = ("有限でない数",)
    kitai("nan_u", kowase_rec(2, "u_rho"), ji=ari, **dame)
    kitai("inf_umax", kowase_rec(2, "umax_H", v=math.inf), ji=ari, **dame)
    kitai("nan_dual", kowase_rec(2, "kn", "dual_s"), ji=ari, **dame)
    kitai("nan_dsurf", kowase_rec(2, "dsurf"), ji=ari, **dame)
    kitai("nan_E_next", ato(lambda J: J[-1].update(E_next=[math.inf, 0.])), ji=ari, **dame)
    kitai("nan_head", ato(lambda J: J[0]["head"].update(muL=nan)), ji=ari, **dame)

    def npz_kae(file, **k):
        def f(d):
            q = dict(np.load(f"{d}/{file}")); q.update(k); np.savez(f"{d}/{file}", **q)
        return kw(f)
    kitai("nan_state", npz_kae("s_002.npz", c1=np.full(32, nan + 0j)), ji=ari, **dame)
    kitai("nan_st", npz_kae("st_003.npz", cm=np.full(32, nan + 0j)), ji=ari, **dame)

    # 止まった・欠け
    shi = lambda J: J[:5] + [dict(died=3, why="RuntimeError: stop")]
    kitai("died", ato(shi), ji=("途中で止まった",), **dame)

    def kaki(d):
        s_ = open(d + "/log").read().splitlines()[:-1]
        open(d + "/log", "w").write("\n".join(s_) + '\n{"died": 3, "wh')
    kitai("died_kakikake", kw(kaki), ji=("途中で止まった",), **dame)
    kitai("ho_kake", ato(lambda J: [q for q in J if q.get("rec", {}).get("k") != 2]), **dame)
    kitai("done_nashi", ato(lambda J: J[:-1]), **dame)
    kitai("lines_nashi", ato(lambda J: [q for q in J if "lines" not in q]), **dame)
    kitai("ran_kake", ato(lambda J: J[3]["rec"].pop("u_rho") and None), **dame)
    for na, file in (("joutai_nashi", "s_003.npz"), ("st_nashi", "st_004.npz"), ("gate_nashi", "gate.jsonl"), ("deguchi_nashi", "deguchi.json"), ("bn_nashi", "bn.json"), ("log_nashi", "log")):
        kitai(na, kw(lambda d, f=file: os.remove(f"{d}/{f}")), **dame)
    kitai("gate_ho_kake", kw(lambda d: open(d + "/gate.jsonl", "w").close()), **dame)
    kitai("run_nashi", None, nai=(L,), **dame)

    # 頭・版・SHA の違い
    def head(**k):
        return lambda q: q.h.update(k)
    for na, k in (("hyou", dict(hyou="0" * 64)), ("name", dict(name=H)), ("N", dict(N=36)), ("M", dict(M=5)), ("kotei_sha", dict(sha256={"kotei980.json": "0" * 64})), ("center", dict(center=[.5, .51])),
                  ("force", dict(force=True)), ("CQ", dict(CQ=.02)), ("NTH", dict(NTH=1))):
        kitai("head_" + na, head(**k), **dame)
    kitai("head_start_sha", ato(lambda J: J[0]["head"].update(start_sha256="0" * 64)), **dame)

    def sha_kae(k):
        def f(d):
            q = json.load(open(d + "/deguchi.json")); q[k] = "0" * 64; json.dump(q, open(d + "/deguchi.json", "w"))
        return kw(f)
    kitai("sha_log", sha_kae("log_sha256"), **dame)
    kitai("sha_gate", sha_kae("gate_sha256"), **dame)
    kitai("commit_chigau", kw(commit("1" * 40)), ji=("走りの版",), **dame)
    kitai("commit_nashi", kw(commit(None)), ji=("走りの版",), **dame)
    kitai("hajime_fukintou", set_(c=lambda q: [TS.marui(q.ctr, fukintou=True)] * (M + 1)), ji=("表の形",), **dame)
    kitai("work", kowase_rec(2, "work", v=1e-20), **dame)
    kitai("area_sa", kowase_rec(2, "area", v=math.pi * .26**2 * (1 + 3e-9)), **dame)
    kitai("cells_kata", npz_kae("s_002.npz", cells=np.zeros(2)), **dame)

    # 突き合わせの直しの 3 つ
    for na, k in (("kind", dict(kind="S1")), ("drop", dict(drop="h")), ("pos", dict(pos="2"))):
        kitai("head_" + na, head(**k), ji=(f"head の {na}",), **dame)

    def sha17(n, v):
        def f(J):
            q = J[0]["head"]["sha256"]
            q.update({n: v}) if v else q.pop(n)
        return ato(f)
    for n in SHA_HON:
        if n != "kotei980.json":
            kitai("sha17_chigau_" + n, sha17(n, "0" * 64), ji=(n,), **dame)
    kitai("sha17_kake", sha17("theta.py", None), ji=("theta.py",), **dame)
    kitai("nan_t", npz_kae("st_003.npz", t=nan), ji=ari, **dame)
    kitai("inf_t", npz_kae("st_020.npz", t=math.inf), ji=ari, **dame)
    kitai("inf_hoka_no_hairetsu", npz_kae("s_000.npz", yobun=np.array([math.inf])), ji=ari, **dame)
    kitai("gate_saigo_kake", kw(lambda d: open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k)) + "\n" for k in (1, 10))), **dame)

    # bn.json の形と、真偽の配列
    def bn_kae(f):
        def g(d):
            t = open(d + "/bn.json").read().strip()
            open(d + "/bn.json", "w").write(f(t))
        return kw(g)

    def bn_atai(ji):
        return bn_kae(lambda t: json.dumps(dict(json.loads(t), B_N="@")).replace('"@"', ji) + "\n")
    for na, f in (("2_gyou", lambda t: t + "\n" + t + "\n"), ("kara_gyou", lambda t: t + "\n\n"), ("2_kumi_1_gyou", lambda t: t + t + "\n"),
                  ("fukusuu_gyou_no_1_kumi", lambda t: json.dumps(json.loads(t), indent=1) + "\n"), ("narabi", lambda t: "[" + t + "]\n")):
        kitai("bn_" + na, bn_kae(f), **dame)
    for na, ji in (("shingi", "true"), ("1e400_kazu", "1e400"), ("1e400_ji", '"1e400"'), ("nan_ji", '"nan"'), ("inf_kazu", "Infinity"), ("null", "null"), ("ji", '"x"'), ("retsu", "[1e-8]")):
        kitai("bn_B_N_" + na, bn_atai(ji), **dame)
    kitai("bn_kaigyou_nashi", bn_kae(lambda t: t))
    kitai("bool_t", npz_kae("st_003.npz", t=True), ji=("数でない",), **dame)
    kitai("bool_hoka_no_hairetsu", npz_kae("s_000.npz", yobun=np.array([False])), ji=("数でない",), **dame)

    # 紙の語：欠けと未達が同時なら未達
    o, sa = nagasu("kami", {L: ato(shi), H: U(2e-11)})
    miru("欠けと未達が同時", (o["sheets"]["S"]["row"], o["sheets"]["S"]["word"]) == (4, "未達") and sa[L]["row"] == 1 and sa[H]["row"] == 4)

    # 門
    d = oki + "/mon"
    os.makedirs(d + "/dan3")
    for n in (L, H):
        tsukuru(d + "/dan3", n)
    for na, g in (("mon_nashi", ()), ("mon_dan1_2", ((HAN, "980-S-dan1"), (HAN, "980-S-dan2"))), ("mon_han_chigai", (("0" * 40, G),))):
        yurusu(*g); kiroku.clear(); kiku[0] = True
        try:
            S.main(d + "/dan3", kz_saki, hyou, d + "/out.json"); e = None
        except SystemExit as x:
            e = str(x)
        finally:
            kiku[0] = False
        miru(na, e is not None and not any(p.startswith((d + "/", kz_saki, hyou)) for p in kiroku) and not os.path.exists(d + "/out.json"), "" if e else "閉じていない")
    yurusu((HAN, G)); kiroku.clear(); kiku[0] = True
    S.main(d + "/dan3", kz_saki, hyou, d + "/out.json"); kiku[0] = False
    i = next(i for i, p in enumerate(kiroku) if p.startswith((d + "/dan3", kz_saki, hyou)))
    j = next(i for i, p in enumerate(kiroku) if p.endswith("kiroku.txt"))
    miru("門は、走り・数の紙・表を開く前に聞く。聞くのは 1 組", j < i and open(ops + "/kiroku.txt").read() == f"{HAN} {G}\n")
    shutil.rmtree(d + "/dan3")
    # 実の形：本の数の紙のまま、歩 1280、門の行 129、定数は差し替えない
    S.SHA17.update(SHA_HON)
    d = oki + "/hon"
    os.makedirs(d + "/dan3")
    TS.M = 1280
    hon_ks = hashlib.sha256(open(kotei, "rb").read()).hexdigest()
    for n in (L, H):
        tsukuru(d + "/dan3", n, ks=hon_ks, T=1.0)
    yurusu((HAN, G))
    S.main(d + "/dan3", kotei, hyou, d + "/out.json")
    o, sa = json.load(open(d + "/out.json")), json.load(open(d + "/out.json.shousai.json"))
    miru("歩 1280・門の行 129・本の数の紙と定数：2 本とも読めて全部内", all(o["runs"][n]["complete"] and sa[n]["row"] is None for n in (L, H)) and len(open(f"{d}/dan3/{L}/gate.jsonl").readlines()) == 129,
         " / ".join(f"{sa[n]['row']} {sa[n]['wake']}" for n in (L, H)))
    shutil.rmtree(d + "/dan3")
    print(f"合う {len(OK)}・外れ {len(NG)}")
    sys.exit(1 if NG else 0)


if __name__ == "__main__":
    main(*sys.argv[1:])
