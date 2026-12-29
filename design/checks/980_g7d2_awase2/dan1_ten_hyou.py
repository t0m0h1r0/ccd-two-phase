"""awase2 で足す場合：段 1 の走りの頭の ten・hyou だけが、この紙と違う形（版・ほかの設定・記録は良い物のまま）。tsukuru_awase.py が tasu を、mikomi.py が mikomi を呼ぶ。
名は t_<違う欄>_<頭の並び>_<走り>_<記録の形>。
  違う欄  ten：ten = 64 と、それに合う NTH ／ hyou：前の 64 点の表の SHA-256 ／ both：両方 ／ kotei：両方と、頭の sha256 の kotei980.json も違う（書き手が ten・hyou を読む file。本物で書けるのはこの形） ／ nai：hyou が null
  頭の並び  ippon：違う頭 1 本 ／ mae：違う頭, lines, 良い頭, lines ／ ushiro：良い頭, lines, 違う頭, lines ／ ryouhou：違う頭が 2 度 ／ dakemae・dakeushiro：mae・ushiro の 1 本目の lines が無い
分け：kotei だけ V（別の版・直の起動で書き得る）。ほかは H（手で壊さないと出ない：ten と hyou は kotei980.json から入るので、版も違うはず）。"""
import json

NARABI = ("ippon", "mae", "ushiro", "ryouhou", "dakemae", "dakeushiro")
YOTTSU = NARABI[:4]
KATA = ("shizuka", "died", "nan", "cut", "cutnan", "sen12", "stop")
MAE_HYOU = "751e6b916381969b827a81363010d22032bec4177f373a34e8df2e188a32e390"      # 流す版の kotei980.json の hyou_64.G7（前の 64 点の表）
ps1, p01, ps2, p02, pl2 = "PS_l_24_1", "P0_l_24_1", "PS_h_36_1", "P0_h_36_1", "PL_h_36_1"

# (違う欄, 頭の並び, 走りの名札, 記録の形)
KUMI = [(r, a, "ps1", s) for r in ("ten", "hyou", "both", "kotei") for a in NARABI for s in KATA] + \
    [("both", a, "p01", s) for a in YOTTSU for s in ("shizuka", "died", "nan", "cut", "sen13")] + \
    [("both", a, "dan1zenbu", s) for a in YOTTSU for s in ("shizuka", "died", "cut")] + \
    [("both", a, "ps1dan2died", "died") for a in NARABI] + \
    [("both", a, t, s) for a in YOTTSU for t in ("ps2", "p02") for s in ("shizuka", "died", "nan", "cut")] + \
    [("nai", a, "ps1", s) for a in ("ippon", "mae", "ushiro") for s in ("shizuka", "died", "cut")]
na = lambda k: "t_" + "_".join(k)


def tasu(add, two, E0, yomi):
    han = dict(yomi.han_sha256(yomi.REPO))
    dan1 = list(yomi.DAN[1])
    hashiri = dict(ps1=[ps1], p01=[p01], dan1zenbu=dan1, ps1dan2died=[ps1], ps2=[ps2], p02=[p02])
    nan = [(9, ["kn", "before_U"], float("nan"))]
    kata = dict(shizuka={}, died=dict(died=50), nan=dict(set=nan), cut=dict(cut=40), cutnan=dict(cut=40, set=nan), sen12=dict(E={100: 1.002 * E0}),
                stop=dict(set=[(9, ["stop", "solve"], 2e-11)]), sen13=dict(set=[(7, ["dumax_H"], 1.01e-9 * yomi.U_ABS)]))

    def chigau(ran, n):
        ten = dict(ten=64, NTH=64 * (2 * int(n.split("_")[2]) // 3))
        return dict(ten=ten, hyou=dict(hyou=MAE_HYOU), both=dict(ten, hyou=MAE_HYOU), kotei=dict(ten, hyou=MAE_HYOU, sha256=dict(han, **{"kotei980.json": "0" * 64})), nai=dict(hyou=None))[ran]

    def post(ran, narabi, n):
        c = chigau(ran, n)
        f = two(*dict(ippon=(None, c), mae=(c, None), ushiro=(None, c), ryouhou=(c, c), dakemae=(c, None), dakeushiro=(None, c))[narabi])
        # two(...) の並びは [頭 1, lines, 頭 2, lines, 歩 0, …]
        return dict(ippon=lambda L: f(L)[2:], dakemae=lambda L: f(L)[:1] + f(L)[2:], dakeushiro=lambda L: f(L)[:1] + f(L)[2:]).get(narabi, f)

    for k in KUMI:
        ran, narabi, h, s = k
        ch = {n: dict(kata[s], post=post(ran, narabi, n)) for n in hashiri[h]}
        if h == "ps1dan2died":
            ch[pl2] = dict(died=50)
        add(na(k), "V" if ran == "kotei" else "H", ch)


GO5 = {"fuda", "G7", "juuyon", "hajimenai", "tomeru"}


def mikomi():
    """流す前に、2 本の字を読んで出した見込み：{場合の名: 割れる項目}。ここに無い t_ の場合は、割れない見込み。
    a の段 1 の札は段 1 の台本 a（791bedce）＝ 1 本目の頭で照らし、違えば died より先に INVALID。b は記録を作った側の頭で照らす。"""
    o = {}
    for k in KUMI:
        ran, narabi, h, s = k
        if h in ("ps2", "p02") or narabi in ("ippon", "ryouhou"):
            continue
        mae = narabi in ("mae", "dakemae")
        if ran == "nai":
            w = {"fuda"} if s == "cut" else set()            # NOT RUN | INVALID
        elif h == "ps1dan2died":
            w = {"fuda"}                                     # 組の語は、段 2 の FAIL で同じになる
        elif s in ("died", "nan", "cutnan"):                 # mae：INVALID | FAIL。ushiro：FAIL | INVALID
            w = {"fuda", "hajimenai", "tomeru"} if ran == "kotei" and not mae else GO5      # kotei の ushiro は、2 本とも「付けない（版）」
        elif s == "cut" and not mae:
            w = {"fuda"}                                     # NOT RUN | INVALID
        else:
            w = set()
        if w:
            o[na(k)] = w
    return o
