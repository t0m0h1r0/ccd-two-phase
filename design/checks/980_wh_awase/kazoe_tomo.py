"""副：V-980-kazoe（副 1 人。書いただけで、1 度も流していない）
枝：v/980-kazoe
先に見た物：#980 の 8194801811・8195009317・8194991575・8194759369（主の写し）、突き合わせの台本 65a6936d の 980_wh_awase/、読みの台本 a 6fc0be5c・b e052a9c3、見張り c8c99165 の 980_mihari/、G7 の突き合わせ f0b28249 の 980_g7d2_awase2/ と結果 657a0ae8 の README、G7 の読みの台本 a b4f7e1e6（段 1 は 791bedce）・b da29840c。走りの記録・状態・値と、crest/step の r3r_d.py・r3t.py・r2move.py・r3o2.py は開いていない

#980：突き合わせの作り物の入力の全部の組に見張り（MIHARI の版）を当て、「きれい」と言う組の a・b の割れを数える。この file は、2 本（kazoe_wh.py＝重い W と B、kazoe_g7.py＝G7）が共に使う部分。
足し方：崩し（場合ごとの替え）は 1 つも替えない。元の作り物が書かない物だけを足す。
  1 歩の記録の欄（見張りの項 3 が名で求める物）、done の欄、門の記録 gate.jsonl、状態 st_001〜st_M。
  2 重い W・B：崩しの前の記録に足し、その上に同じ崩しを当てる。床の S0・P0 も、同じ最大を持つ全部の形の走りに作り直す。
  3 G7：できあがった記録に足す。作り手が書く欄が無い時は崩しなので、足さない。名の頭 nise_ を取る。lines は停止の線の式の値に替え、stop の値は「線との比」を同じに保って替える。
    滴の動きは、終わりの 1 歩で飛ぶ形を、式どおりの数歩の動きに替える（終わりの cells は同じ）。
どの組でも、足す前と後で a・b の語が同じかを照らし、違えば「足せなかった」に分ける。"""
import collections, functools, hashlib, json, math, os, re, subprocess, types
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.abspath(HERE + "/../../..")
MIHARI = "fc186aa0beeaf9c0e73760f4445a9bfe24a7c61b"      # 見張りの版（項 6 を足した版。中：成る 8201375276）
KAKUSU = ("r3r_d.py", "r3t.py", "r2move.py", "r3o2.py")      # 中を見せない 4 つ。SHA-256 だけを取る
sha = lambda b: hashlib.sha256(b).hexdigest()


def git(*a):
    r = subprocess.run(["git", "-C", TOP, *a], capture_output=True)
    if r.returncode:
        raise SystemExit(f"止まる：git {a[0]} が失敗：{r.stderr.decode(errors='replace')[-200:]}")
    return r.stdout


# ---------- 見張り
class Hako:
    """np.load の戻りの代わり（読み終えた配列）"""
    def __init__(s, d):
        s.d, s.files = d, list(d)

    def __enter__(s):
        return s

    def __exit__(s, *a):
        return False

    def __getitem__(s, k):
        return s.d[k]


class NpKuchi:
    """見張りから見える numpy。load だけ、同じ中身（同じ inode・時刻・大きさ）の file を 1 度しか読まない"""
    def __init__(s):
        s.C, s.oboeru = {}, True

    def __getattr__(s, k):
        return getattr(np, k)

    def load(s, f, allow_pickle=False):
        if not s.oboeru:
            return np.load(f, allow_pickle=allow_pickle)
        st = os.stat(f)
        key = (st.st_dev, st.st_ino, st.st_mtime_ns, st.st_size)
        if key not in s.C:
            with np.load(f, allow_pickle=allow_pickle) as z:
                d = {k: z[k] for k in z.files}
            if len(s.C) > 60000:
                s.C.clear()
            s.C[key] = Hako(d)
        return s.C[key]


def mihari():
    """見張りを版から取り出す。字は替えない。差し替えは np（load の覚え）と blob（同じ git の答えの覚え）だけ"""
    m = types.ModuleType("mihari980")
    m.__file__ = TOP + "/design/checks/980_mihari/mihari980.py"
    exec(compile(git("show", f"{MIHARI}:design/checks/980_mihari/mihari980.py").decode("utf-8"), "mihari980.py", "exec"), m.__dict__)
    m.REPO, m.np = TOP, NpKuchi()
    m.blob = functools.lru_cache(None)(m.blob)
    return m


def ban_of(MH, ver):
    """流した版 ver の Ban。隠す 4 つは、中を見せずに SHA-256 だけを渡す"""
    return MH.Ban(ver, {f: sha(git("show", f"{ver}:crest/step/{f}")) for f in KAKUSU})


def hyou_aru(ban, k):
    """版の数の紙の欄が、固定の表と合うか。欄が無ければ偽"""
    try:
        return bool(ban.ok and ban.hyou(k))
    except (KeyError, TypeError, subprocess.CalledProcessError):
        return False


def ban_no_kizu(MH, ban, want):
    """きれいなはずの走りが項 1 で外れた時の手がかり：版の側で取れない・合わない名"""
    return dict(sha=[k for k, v in sorted(want.items()) if ban.sha(k) != v], hyou=[k for k in MH.HYOU if not hyou_aru(ban, k)])


def kizu(MH, d, name):
    """完成させた無傷が項 2・3 で外れた時の手がかり：見張りの部分の関数に、行を 1 つずつ見せる。名だけで、値は無い"""
    p = MH.spec(name)
    L, raw, end = MH.lines_of(d + "/log")
    o = dict(yomenai=sum(q is None for q in L), owari_kaigyou=end, kiroku=sum("rec" in (q or {}) for q in L), M=p["M"])
    for q in L:
        if q and "done" in q:
            o["done_no_ran"] = sorted(set(q) ^ ({"done"} | MH.END))      # 欠けか余り
    R = [q["rec"] for q in L if q and "rec" in q]
    dame = [r for r in R if not MH.rec_ok(r, p)]
    o["dame_na_ayumi"] = len(dame)
    if dame:
        r = dame[0]
        st, kn = r.get("stop") or {}, r.get("kn") or {}
        o["hajime_no_dame"] = dict(k=r.get("k"), nai=[x for x in MH.REC0 + (MH.WAVE if p["wave"] else []) + (MH.STEP if r.get("k") else []) if not MH.num(r.get(x))], yuugen=[x for x, v in r.items() if not MH.finite(v)], stop=sorted(set(st) ^ MH.STOP), kn=sorted(set(kn) ^ (set(MH.KN) | {"ndof"})))
    if len(R) > 1:
        o["ayumi_0_dake_no_ran"] = sorted(set(R[0]) - set(R[1]))
        o["ran_ga_chigau_ayumi"] = [r.get("k") for r in R[2:] if MH.katachi(r) != MH.katachi(R[1])][:5]
    g, _, ge = MH.lines_of(d + "/gate.jsonl")
    o["mon"] = dict(ran=sorted(set(g[0] or {}) ^ MH.GATE) if g else "行が無い", k=[q and q.get("k") for q in g] == [1, *range(10, p["M"] + 1, 10)], kaigyou=ge)
    return o


# ---------- 実物の形に足す物
def tasu_rec(MH, a, wave, u, ndof, nozoku=(), nozoku_kn=(), nozoku_stop=()):
    """歩の記録 a に、無い欄を足す。nozoku：元の作り手が書く欄の名（無ければ崩しなので、足さない）"""
    def oku(q, t, no):
        for n, v in t.items():
            if n not in q and n not in no:
                q[n] = v
    t = dict(E=.5, area=.2, mass_L=.2, mass_H=.8, u_rho=1., umax_L=1., umax_H=1., dumax_L=1e-3, dumax_H=1e-3, kin_U=0., surf_U=1e-12, n_own=100)
    if wave:
        t.update(dG=1e-9, dw_L=.01, dw_H=.02)
    oku(a, t, nozoku)
    if a.get("k") == 0:
        return
    oku(a, dict(work=0., dsurf=-1e-8, q_mid=1e-15, q_end=1e-16, resid=1e-16, step_secs=5., step_cpu=5., smin_all=[.1, .2], W_kappa=.1, rss_GB=1., secs=10.), nozoku)
    if isinstance(a.get("kn"), dict):
        k = dict({x: 1e-15 for x in MH.KN}, ndof=list(ndof), n_pts=1000, n_curve=50)
        if u:
            k.update({x: 1e-7 for x in MH.KN_U}, U=[1.2, .6])
        oku(a["kn"], k, nozoku_kn)
    if isinstance(a.get("stop"), dict):
        oku(a["stop"], dict(curve_it=[1e-16, 1e-17], theta_it=[[1e-12]]), nozoku_stop)


def tasu_owari(q):
    for n, v in dict(secs=1., cpu=2., peak_GB=1.).items():
        q.setdefault(n, v)


def sen(tau, n):
    """停止の線の式"""
    u = .01*tau/n**4
    return dict(curve=min(1e-13*.26, u), solve=u, theta=u/(math.sqrt(2*math.pi*.26)*2), map=min(8.9e-16, u))


def mon(d, owari):
    """門の記録：歩 1, 10, 20, … owari まで"""
    r = dict(grad=1., grad_y0=1., q=1., m=1., eta=1., kappa=[1., 1.], s=1., st=1., area=1., gap=[1., 1.], gapmax=[1., 1.], omega=[1., 1.], qend=1., W_kappa=1., ratio=[1., 1.])
    with open(d + "/gate.jsonl", "w") as f:
        f.writelines(json.dumps(dict(k=k, **r)) + "\n" for k in [1, *range(10, owari + 1, 10)] if k <= owari)


def st_moto(f, nc, nd):
    np.savez(f, cm=np.full(nc, .5 + .5j, complex), ym=np.zeros(nd), t=0.)
    return f


def st_oku(d, owari, moto):
    for k in range(1, owari + 1):
        os.link(moto, f"{d}/st_{k:03d}.npz")


def main_ni_kiku(MH, a):
    """見張りの main を端から端まで。戻り (符号, {名: 字})"""
    import contextlib, io
    b = io.StringIO()
    with contextlib.redirect_stdout(b):
        try:
            r = MH.main(a)
        except SystemExit as e:
            r = e.code
    return r, {q[0]: q[-1] for q in (l.split("\t") for l in b.getvalue().splitlines())}


# ---------- 数える
JIKO = []


def jiko(na, ok, more=""):
    """自己の照らし"""
    JIKO.append((na, bool(ok)))
    print(("  照らし 合う：" if ok else "  照らし 外れ：") + na + ("" if ok else f"  {more}"[:900]), flush=True)
    return bool(ok)


def namae(v, n=40):
    v = list(v)
    return "／".join(v[:n]) + (f" ほか {len(v) - n}（全部は json）" if len(v) > n else "") if v else "無し"


def matome(na, R):
    """R の 1 行：what、men（組・入口）、kirei、soto（外れた走り -> 項）、tasenai（足して替わった所）、ochi、ware（札・組の語）、naigai（線の内外）、hoka（ほかの欄・入口）、rui（内・外・FAIL）、go（語が在るか）、sig"""
    print(f"\n## {na}")
    ta, oc = [r for r in R if r["tasenai"]], [r for r in R if r["ochi"]]
    nokori = [r for r in R if not r["tasenai"] and not r["ochi"]]
    K = [r for r in nokori if r["kirei"]]
    print(f"全部の組 {len(R)}：足せなかった {len(ta)}、読む台本が落ちた {len(oc)}、きれいでない {len(nokori) - len(K)}、きれい {len(K)}")
    print(f"足した後も a・b の語が替わらない組 {len(R) - len(ta) - len(oc)} ／ 替わった組 {len(ta)}：" + namae(f"{r['what']}（{'・'.join(r['tasenai'][:4])}）" for r in ta))
    if oc:
        print("落ちた組：" + namae(r["what"] for r in oc))
    G = [r for r in K if r["go"]]
    print(f"きれいで、a・b とも語が在る組 {len(G)}（同じ入力の重なりを 1 つに数えると {len({r['sig'] for r in G})}）、きれいだが語が無い組 {len(K) - len(G)}：" + namae(r["what"] for r in K if not r["go"]))
    n = lambda f: sum(bool(f(r)) for r in G)
    soto, fail = n(lambda r: "外" in r["rui"]), n(lambda r: "FAIL" in r["rui"])
    print(f"内訳：線の内だけ {n(lambda r: r['rui'] == ['内'])}、線の外を含む {soto}、FAIL を含む {fail}（外と FAIL の両方 {n(lambda r: 'FAIL' in r['rui'] and '外' in r['rui'])}）、どれでもない（判定不能・語を付けない など）{n(lambda r: not r['rui'])}")
    W = [r for r in G if r["ware"] or r["naigai"]]
    print(f"**割れ {len(W)}**（札・組の語 {n(lambda r: r['ware'])}、線の内外 {n(lambda r: r['naigai'])}）")
    for r in W:
        print(f"  割れ：[{r['men']}] {r['what']}：{'、'.join(r['ware'] + r['naigai'])}")
    H = [r for r in K if r["hoka"]]
    print(f"語でない欄・入口の違い（割れに数えない） {len(H)}：" + namae(f"{r['what']}（{'・'.join(r['hoka'])}）" for r in H))
    c = collections.OrderedDict()
    for r in nokori:
        if not r["kirei"]:
            c.setdefault("・".join(map(str, sorted({x for v in r["soto"].values() for x in v}, key=str))), []).append(r["what"])
    print("きれいでない組の、外れた項：")
    for k, v in sorted(c.items(), key=lambda q: -len(q[1])):
        print(f"  項 {k}：{len(v)}：" + namae(v, 8))
    michita = not W and soto > 0 and fail > 0 and not ta and not oc
    print(f"判定（{na}）：" + ("割れ 0 で、線の外も FAIL も在る" if michita else "満たしていない：" + "、".join(x for x, y in ((f"割れ {len(W)}", W), ("線の外が 0", not soto), ("FAIL が 0", not fail), (f"足せなかった {len(ta)}", ta), (f"落ちた {len(oc)}", oc)) if y)))
    return michita


def owari(na, R, michita, more):
    """json を書き、終わりの値を返す：0 = 満ちた、1 = 満たしていない、3 = 自己の照らしが外れた"""
    f = f"{HERE}/{na}.json"
    with open(f, "w", encoding="utf-8") as h:
        json.dump(dict(more, jiko=JIKO, kumi=R), h, ensure_ascii=False, indent=0)
    ng = [n for n, ok in JIKO if not ok]
    print(f"\n自己の照らし {len(JIKO)}、外れ {len(ng)}" + ("：" + "／".join(ng) + "。**外れが在る間は、上の数を使わない**" if ng else ""))
    print("書いた物（名と語の違いだけ。数の値は無い）：" + os.path.relpath(f, TOP))
    return 3 if ng else 0 if michita else 1
