"""#1439：G7（P・Pε・Pμ の 14 本）の log から、継ぎ目の足し s と粘性の散逸 Φ の比を読む。診断・事後。合否と方式の採用の根拠に引かない。式・線・床・語は hyou.md。
  python yomi.py DIR [DIR ...] [--json FILE]      DIR ＝ 走り 1 本の場所（最後の名が走りの名）。開くのは DIR/log だけ。既定の場所は無い。
14 本の名でない DIR は、ファイルを開く前に断る（符号 3）。docs/now.md に P 統括の許しの行が入るまで、実の記録に使わない。"""
import sys, os, json, math, argparse
import numpy as np

HON = {**{n: 320 for n in ("P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1")},
       **{n: 720 for n in ("P0_h_36_1", "PS_h_36_1", "PL_h_36_1", "P0_l_36_1", "PS_l_36_1", "PL_l_36_1", "P0m_l_36_1", "PSm_l_36_1", "P0m_h_36_1", "PSm_h_36_1")}}      # 走りの名 -> 歩の数
HYOU = "8c738eb8383bac42355b060465c7cc7af584dbc279668c63300b2e60e5d52bc7"      # 固定の表 980_LINES_G7_256.md（ea294080）の SHA-256
TEN = 256
KUMI = [("P0_l_24_1", "P0_l_36_1"), ("PS_l_24_1", "PS_l_36_1"), ("PL_l_24_1", "PL_l_36_1")]      # 格子だけが違う組
U53 = 2.**-53
WARI = .01      # 読めない歩が持ってよい分（ΣΦ に対して）。手で置いた数
OK, NG, MI = "払えている", "払えていない", "読めない"


class Kobamu(Exception):
    """14 本の外：開かない"""


class Kakeru(Exception):
    """欄・頭・歩がそろわない：その走りは「読めない」"""


def kazu(q, *p):
    """欄 1 つ。無い・数でない・有限でない時は Kakeru"""
    v = q
    for k in p:
        try:
            v = v[k]
        except (KeyError, IndexError, TypeError):
            raise Kakeru("欄が無い：" + ".".join(map(str, p)))
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        raise Kakeru("有限の数でない：" + ".".join(map(str, p)))
    return float(v)


def hiraku(d):
    """(走りの名, 歩 1〜M の rec の並び, E_next)"""
    name = os.path.basename(os.path.normpath(d))
    real = os.path.realpath(d)
    if name not in HON or os.path.basename(real) != name or os.path.basename(os.path.dirname(real)) != "hon":      # 本の走りの置き場 OUT/hon/名 だけ（道具の走りの同じ名は開かない）
        raise Kobamu(f"{name}：#1439 の 14 本の名でないか、本の走りの置き場でない。開かない")
    h, r, e = None, [], None
    with open(os.path.join(d, "log")) as f:
        for i, l in enumerate(f, 1):
            try:
                q = json.loads(l)
            except ValueError:
                raise Kakeru(f"壊れた行 {i}")
            if "head" in q:
                h = q["head"]
            elif "rec" in q:
                if q["rec"].get("k") != len(r):
                    raise Kakeru(f"歩の番号が続かない（行 {i}）")
                r.append(q["rec"])
            elif "died" in q:
                raise Kakeru("途中で止まった")
            elif "done" in q:
                e = q.get("E_next")
    if h is None:
        raise Kakeru("頭が無い")
    for k, v in (("name", name), ("hyou", HYOU), ("ten", TEN), ("M", HON[name]), ("force", False), ("load", False), ("kn", True)):
        if h.get(k) != v:
            raise Kakeru(f"頭の {k} が固定の表と違う")
    if len(r) != HON[name] + 1 or e is None:
        raise Kakeru("歩の数か終わりの欄（E_next）がそろわない")
    return name, r, e


def yomu_hitotsu(s, ds, P, dP):
    """s・Φ とその床から、歩ごとの語、和の語、比。床は ± の幅として使う"""
    hi, lo = np.maximum(s + ds, 0.), np.maximum(s - ds, 0.)
    Phi, Plo = np.maximum(P + dP, 0.), np.maximum(P - dP, 0.)      # Φ は 0 以上の量
    ok, ng = hi <= Plo, lo > Phi
    mi = ~ok & ~ng
    SH, SL, PH, PL = float(hi.sum()), float(lo.sum()), float(Phi.sum()), float(Plo.sum())
    if PL > 0. and SH <= PL:
        wa_go = OK
    elif SL > PH:
        wa_go = NG
    else:
        wa_go = MI
    ato = (float(Phi[mi].sum())/PL, float(hi[mi].sum())/PL) if PL > 0. else (None, None)      # 読めない歩が持つ Φ と s⁺ の上の端、÷ ΣΦ の下の端
    if ng.any():
        ho_go = NG
    elif PL > 0. and ato[0] <= WARI and ato[1] <= WARI:
        ho_go = OK
    else:
        ho_go = MI
    yo = (np.abs(s) > ds) & (P > dP)      # 比その物が読める歩（s も Φ も床の上）
    hi_max = k_max = None
    if yo.any():
        q = np.where(yo, np.maximum(s, 0.)/np.where(yo, P, 1.), -1.)
        k_max = int(q.argmax()) + 1
        hi_max = float(q.max())
    sei = P > 0.
    return dict(ho=ho_go, wa=wa_go, n_ok=int(ok.sum()), n_ng=int(ng.sum()), n_mi=int(mi.sum()), ng_ho=[int(k) + 1 for k in np.flatnonzero(ng)],
                hi_max=hi_max, k_max=k_max, n_hi=int(yo.sum()),      # max_n s⁺/Φ（比が読める歩だけ）、その歩、比が読める歩の数
                wa_hi=float(np.maximum(s, 0.).sum())/float(P.sum()) if P.sum() > 0. else None,      # Σs⁺/ΣΦ（全部の歩、終わりの歩も）
                wa_ue=SH/PL if PL > 0. else None, wa_shita=SL/PH if PH > 0. else None,      # その上の端・下の端
                mi_Phi=ato[0], mi_s=ato[1],
                yuka_nashi=float((np.maximum(s, 0.)[sei]/P[sei]).max()) if sei.any() else None)      # 床を見ない最大（語に使わない）


def yomu(d):
    """走り 1 本。Kobamu は上へ投げる。そろわない走りは語を全部「読めない」にして訳を書く"""
    try:
        name, r, e = hiraku(d)
        R = r[1:]
        c = lambda *p: np.array([kazu(a, *p) for a in R])
        tsugi = lambda x, owari: np.append(x[1:], owari)
        b, a, bU, aU = c("E_step", "before"), c("E_step", "after"), c("kn", "before_U"), c("kn", "after_U")
        b1, bU1 = tsugi(b, kazu({"E_next": e}, "E_next", 0)), tsugi(bU, kazu({"E_next": e}, "E_next", 1))
        P, aV = c("E_step", "visc"), c("kn", "abs_visc")
        n = c("kn", "n_pts") + 2*c("kn", "n_curve")
        n = np.maximum(n, tsugi(n, n[-1]))      # s の 2 つの項の、点の数の大きい方（終わりの歩は自分の物）
        L0, L1, sg = c("kn", "L0"), c("kn", "L1"), c("kn", "sg")
        ce = np.array([[kazu(q, "cells", 0), kazu(q, "cells", 1)] for q in R])
        if min(x.min() for x in (b, a, bU, aU, b1, bU1, aV)) < 0. or n.min() <= 0.:
            raise Kakeru("0 以上のはずの欄が負")
    except Kakeru as x:
        return dict(name=os.path.basename(os.path.normpath(d)), riyuu=str(x), U=None, sono=None)
    except OSError as x:
        return dict(name=os.path.basename(os.path.normpath(d)), riyuu="log が開けない：" + type(x).__name__, U=None, sono=None)
    s, sU = b1 - a, bU1 - aU
    o = dict(name=name, riyuu="", M=len(R))
    for na, m in (("kou", n), ("otsu", np.ones_like(n))):      # 甲：語に使う床（m ＝点の成分の数 ＋ 曲線の点 2 本分）。乙：並べるだけ（m ＝ 1。E × 1e-16 の桁）
        w = m*U53
        dP = w*aV
        d_sono = w*(b1 + a)
        d_U = w*(bU1 + aU + 2*np.sqrt(b1*bU1) + 2*np.sqrt(a*aU)) + w*w*(b1 + a)      # 点の値 u の丸め w|u| が u − U に残る分を含む
        o[na] = dict(U=yomu_hitotsu(sU, d_U, P, dP), sono=yomu_hitotsu(s, d_sono, P, dP))
    o["U"], o["sono"] = ({k: o["kou"][f][k] for k in ("ho", "wa")} for f in ("U", "sono"))
    o["narabe"] = dict(
        ichiji_max=float(np.abs(s - sU).max()),      # 1 次と 0 次の分 s − s^U の大きさの最大
        wa_922=float(np.maximum(sU, 0.)[:-1].sum())/float(P.sum()) if P.sum() > 0. else None,      # #922 の取り方（終わりの 1 歩を入れない和）
        hyoumen_max=float(np.abs(sg[1:]*(L0[1:] - L1[:-1])).max()),      # 継ぎ目の曲線の長さの分 σ(L0 − L1)。s に入れない
        zurashi=[int(k) + 1 for k in np.flatnonzero((ce[1:] != ce[:-1]).any(1))])      # 継ぎ目に番号ずらし（home）が入る歩
    return o


def kurabe(x, y):
    """格子 24 の x と 36 の y：Σs⁺/ΣΦ（U を引いた形、床 甲）の端どうしを比べる"""
    if x["riyuu"] or y["riyuu"]:
        return MI
    p, q = x["kou"]["U"], y["kou"]["U"]
    if p["wa_ue"] is None or p["wa_ue"] <= 0.:      # 24 の上の端が 0 の時、「36 の下の端 ≥ 0」はいつも成るので読まない
        return MI
    if q["wa_ue"] is not None and p["wa_shita"] is not None and q["wa_ue"] < p["wa_shita"]:
        return "縮む"
    if q["wa_shita"] is not None and p["wa_ue"] is not None and q["wa_shita"] >= p["wa_ue"]:
        return "縮まない"
    return MI


def soroi(dirs):
    """14 本が 1 度ずつか。違えば Kobamu（開く前に）"""
    na = sorted(os.path.basename(os.path.normpath(d)) for d in dirs)
    if na != sorted(HON):
        raise Kobamu("14 本が 1 度ずつでない。開かない")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("dirs", nargs="+")
    p.add_argument("--json")
    a = p.parse_args()
    try:
        soroi(a.dirs)
        O = [yomu(d) for d in a.dirs]
    except Kobamu as x:
        print(x, file=sys.stderr)
        return 3
    by = {o["name"]: o for o in O}
    K = {f"{x} -> {y}": kurabe(by[x], by[y]) for x, y in KUMI if x in by and y in by}
    g = lambda v: "-" if v is None else f"{v:.3e}"
    print("診断・事後。合否と方式の採用の根拠に引かない。床 甲")
    for o in O:
        if o["riyuu"]:
            print(f"{o['name']}：{MI}（{o['riyuu']}）")
            continue
        for f, t in (("U", "U を引いた形"), ("sono", "引かない形")):
            q = o["kou"][f]
            print(f"{o['name']}｜{t}｜歩ごと {q['ho']}（ている {q['n_ok']}・ていない {q['n_ng']}・読めない {q['n_mi']}）｜和 {q['wa']}｜max s+/Phi {g(q['hi_max'])}（歩 {q['k_max']}、比が読める歩 {q['n_hi']}）｜和の比 {g(q['wa_hi'])} [{g(q['wa_shita'])}, {g(q['wa_ue'])}]｜乙の語 {o['otsu'][f]['ho']}・{o['otsu'][f]['wa']}")
    for k, v in K.items():
        print(f"{k}：{v}")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(dict(hon=O, koushi=K), f, ensure_ascii=False, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
