"""#1439 の対照：作り物の log を作って yomi.py に読ませ、期待と違えば符号 1。実の記録は読まない。
  python taisho.py [作り物を置く親の場所]      既定はこの台本の場所。終わったら作り物を消す。"""
import sys, os, json, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yomi as Y

EU = .7      # 一様な流れのエネルギーの作り物
WARUI = []


def tsukuru(oya, name, e0, f, av=None, kowasu=None, hyou=Y.HYOU):
    """f(n, e) -> (Φ, s)。e ＝歩 n の頭の before_U。after_U = e − Φ、次の before_U = after_U + s"""
    d = os.path.join(oya, "hon", name)
    os.makedirs(d)
    M, e, R = Y.HON[name], e0, [dict(k=0)]
    for n in range(1, M + 1):
        P, s = f(n, e)
        a = e - P
        R.append(dict(k=n, cells=[n//50, 0], E_step=dict(before=EU + e, after=EU + a, visc=P),
                      kn=dict(before_U=e, after_U=a, abs_visc=30*P if av is None else av, n_pts=160000, n_curve=1024, L0=1.6, L1=1.6, sg=.1)))
        e = a + s
    if kowasu:
        kowasu(R)
    head = dict(name=name, hyou=hyou, ten=Y.TEN, M=M, force=False, load=False, kn=True)
    with open(os.path.join(d, "log"), "w") as g:
        for q in (dict(head=head), dict(lines={}), *(dict(rec=r) for r in R), dict(done=True, E_next=[EU + e, e])):
            g.write(json.dumps(q) + "\n")
    return d


def miru(na, atari, mita=""):
    print("合う" if atari else "違う", na, mita)
    if not atari:
        WARUI.append(na)


def go(o, f, yuka="kou"):
    return (o[yuka][f]["ho"], o[yuka][f]["wa"]) if not o["riyuu"] else o["riyuu"]


def chikai(x, y, w):
    return x is not None and abs(x - y) <= w*abs(y)


def main(oya):
    with tempfile.TemporaryDirectory(dir=oya, prefix="tsukurimono_") as T:
        oki = lambda n: os.path.join(T, n)
        # 1 払えている：s = Φ/1000。引かない形は、床 甲（約 2.5e-11）が後の歩の Φ を超えるので、歩ごとは読めない
        o = Y.yomu(tsukuru(oki("1"), "PS_l_24_1", 1e-7, lambda n, e: (.05*e, .05e-3*e)))
        miru("1 払えている（U）", go(o, "U") == (Y.OK, Y.OK), go(o, "U"))
        miru("1 引かない形は、歩ごとは読めない・和は払えている", go(o, "sono") == (Y.MI, Y.OK), go(o, "sono"))
        q = o["kou"]["U"] if not o["riyuu"] else {}
        miru("1 比の数", chikai(q.get("hi_max"), 1e-3, 1e-6) and chikai(q.get("wa_hi"), 1e-3, 1e-6), (q.get("hi_max"), q.get("wa_hi")))
        miru("1 番号ずらしの歩", not o["riyuu"] and o["narabe"]["zurashi"] == [49, 99, 149, 199, 249, 299], "" if o["riyuu"] else o["narabe"]["zurashi"])
        # 2 払えていない：s = 2Φ
        o = Y.yomu(tsukuru(oki("2"), "PS_l_24_1", 1e-7, lambda n, e: (.05*e, .1*e)))
        miru("2 払えていない（U）", go(o, "U") == (Y.NG, Y.NG), go(o, "U"))
        miru("2 払えていない（引かない）", go(o, "sono") == (Y.NG, Y.NG), go(o, "sono"))
        miru("2 比の数", not o["riyuu"] and chikai(o["kou"]["U"]["hi_max"], 2., 1e-6), "" if o["riyuu"] else o["kou"]["U"]["hi_max"])
        # 3 床の下：床を見なければ比は 3（払えていない）に見えるが、Φ が散逸の丸めの下
        o = Y.yomu(tsukuru(oki("3"), "P0_l_24_1", 1e-14, lambda n, e: (1e-17, 3e-17), av=30.))
        for y in ("kou", "otsu"):
            for f in ("U", "sono"):
                miru(f"3 床の下は読めない（{f}・{y}）", go(o, f, y) == (Y.MI, Y.MI), go(o, f, y))
        miru("3 床を見ない比は 3", not o["riyuu"] and chikai(o["kou"]["U"]["yuka_nashi"], 3., 1e-3), "" if o["riyuu"] else o["kou"]["U"]["yuka_nashi"])
        # 4 折り返しの 1 歩（歩 100 だけ Φ が 1/1000、s がその 10 倍）：歩ごとは払えていない、和は払えている
        o = Y.yomu(tsukuru(oki("4"), "PS_l_24_1", 1e-7, lambda n, e: (.05e-3*e, .5e-3*e) if n == 100 else (.05*e, .05e-3*e)))
        miru("4 1 歩だけ払えていない", go(o, "U") == (Y.NG, Y.OK) and o["kou"]["U"]["ng_ho"] == [100], go(o, "U"))
        # 5 格子：36 の比が 24 の 1/10 なら縮む、逆なら縮まない。終わりの歩が床の下でも、持つ分が小さければ払えている
        x = Y.yomu(tsukuru(oki("5"), "PS_l_24_1", 1e-7, lambda n, e: (.05*e, .05e-2*e)))
        y = Y.yomu(tsukuru(oki("5"), "PS_l_36_1", 1e-7, lambda n, e: (.05*e, .05e-3*e)))
        miru("5 縮む", Y.kurabe(x, y) == "縮む", Y.kurabe(x, y))
        miru("5 縮まない", Y.kurabe(y, x) == "縮まない", Y.kurabe(y, x))
        miru("5 読めない歩が在っても払えている", go(y, "U") == (Y.OK, Y.OK) and y["kou"]["U"]["n_mi"] > 0, go(y, "U"))
        miru("5 端が重なる（同じ比）は読めない", Y.kurabe(x, x) == Y.MI, Y.kurabe(x, x))
        z = Y.yomu(tsukuru(oki("5z"), "PS_l_36_1", 1e-7, lambda n, e: (.05*e, .05e-2*1.0001*e)))
        miru("5 端が重なる（床の内の差）は読めない", Y.kurabe(x, z) == Y.MI, Y.kurabe(x, z))
        m = Y.yomu(tsukuru(oki("5m"), "PS_l_24_1", 1e-7, lambda n, e: (.05*e, -.05e-2*e)))
        miru("5 24 の上の端が 0 は読めない", m["kou"]["U"]["wa_ue"] == 0. and Y.kurabe(m, y) == Y.MI, Y.kurabe(m, y))
        # 6 欄の欠け・固定の表の違い・14 本の外
        o = Y.yomu(tsukuru(oki("6"), "PS_l_24_1", 1e-7, lambda n, e: (.05*e, .05e-3*e), kowasu=lambda R: R[5]["kn"].pop("before_U")))
        miru("6 欄の欠けは読めない", "before_U" in o["riyuu"] and Y.kurabe(o, y) == Y.MI, o["riyuu"])
        o = Y.yomu(tsukuru(oki("7"), "PS_l_24_1", 1e-7, lambda n, e: (.05*e, .05e-3*e), hyou="0"*64))
        miru("6 固定の表の違いは読めない", "hyou" in o["riyuu"], o["riyuu"])
        try:
            Y.yomu(oki("MA_l_24_1"))      # 場所その物が無い：開く前に断る事も見る
            miru("6 14 本の外は開かない", False)
        except Y.Kobamu:
            miru("6 14 本の外は開かない", True)
    for na, dirs in (("不足", [f"hon/{n}" for n in list(Y.HON)[1:]]), ("重複", [f"hon/{n}" for n in list(Y.HON)] + [f"hon/{list(Y.HON)[0]}"])):
        try:
            Y.soroi(dirs)
            miru(f"6 14 本の{na}は開かない", False)
        except Y.Kobamu:
            miru(f"6 14 本の{na}は開かない", True)
    try:
        Y.hiraku("/nonexistent/dougu/PS_l_24_1")      # 本の走りの置き場でない：開く前に断る
        miru("6 本の置き場でない物は開かない", False)
    except Y.Kobamu:
        miru("6 本の置き場でない物は開かない", True)
    print("全部 合う" if not WARUI else f"違う {len(WARUI)}：" + "・".join(WARUI))
    return 1 if WARUI else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else HERE))
