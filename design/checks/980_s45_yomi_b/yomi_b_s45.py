"""#980 の G4 の止まった形（S）の、段 4（S2 の格子 48 の 6 本）の走りまでの読みの台本（2 本のうちの b）。
python -I -B yomi_b_s45.py <dan1> <dan2> <dan3> <dan4> <kotei980.json> <980_LINES.md> <out.json>
<dan1>・<dan2> は段 1・2 の置き場（下に走りの名）。<dan3> は s48980.py の OUT/hon、<dan4> は s45980.py（--dan 4）の OUT/hon（上の OUT に hajime.json が在る）。
元の字：固定の表 980_LINES.md（f3e581bf）の 1・4 節、元の紙 V_980_sen.md（90b9e078）の G4 の節、走りの版 518dbfa2 の s45980.py、#980 の決め 8216735454 の 1〜7、8219544969 の 1・2、8232694164 の 0〜7、8241391478（版の照らしを厳しい側にそろえる）。
段 1・2 の走りは、頭の 17 ファイルと版を BAN12 と照らす（8232694164 の 5）。BAN12 に空欄が在る間は、走りを読まない。
段 1〜3 の置き場の記録（<dan1>〜<dan3> の 1 つ上の deguchi.json の commit と hyou）を、走りより先に見る。読めない・hyou が固定の表の値と違う・段 3 の版が違う時は、走りを読まず、何も書かずに止まる。
段 1・2 の置き場の版が固定した版と違うか無い時は、その段の走りの全部を版の違う走りにする。
格子 24 か 36 の S2 が版の違う走りの位置は、24→36 と 36→48 のどちらの組の語も出さない。
段 1〜3 の走りの読みと線の当て方は、隣の場所 980_s48_yomi_b の 3 本の台本（替えない）をそのまま使う。段 4 で足すのは、線 6 の格子 36→48 の組と、床 F の S0 を格子 48 にする事、走りの版と段の番号の照らし。
段 4 を開く前に、読み直した段 1〜3 の語を前の読み（8142822134・8162338497・8216643985）と照らし、違えば止める（何も書かない）。
段 5（格子 60）は読まない。格子 48→60 の組は「流していない」で、合格の語は出さない。紙の語は、未達が在る時だけ出す。
走りを開く前に、門 require_open を 4 つの組の全部で呼ぶ。1 つでも許しが無ければ、何も開かず、何も書かない。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, re, json, math, hashlib, importlib.util

_s = importlib.util.spec_from_file_location("yomi_b_s48_980", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "980_s48_yomi_b", "yomi_b_s48.py"))
S = importlib.util.module_from_spec(_s)
_s.loader.exec_module(S)                         # yomi_b.py・yomi_b_dan2.py も読み、RLIMIT_AS が掛かる
D, Y, np = S.D, S.Y, S.np

KUMI = ("980-S-dan1", "980-S-dan2", "980-S-dan3", "980-S-dan4")
NA4 = [f"S2_{d}_48_{p}" for d in "lh" for p in "123"]
NAGASHITA4 = "518dbfa25892275e9ebfa3f620d37662d68449bc"      # 段 4 の走りの版（出口の記録と hajime.json の commit）。違う commit で流れたら、直す前に P 統括へ（決め 7）
INVALID = "INVALID（同じ滴・位置の格子 24 の S2 の u_rho の最大が、時刻 .25 まででだけ 1e-11 以下）"
# 段 1・2 の時に固定した版（8232694164 の 5）。commit は出口の記録の版、sha17 は {17 ファイルの名: その版の中身の SHA-256}。
# 値は V の主が値の前に入れた（下の 2 つの版の 17 ファイルを git show して SHA-256。中身は出していない）
BAN12 = {1: dict(commit="7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9",
             sha17={"run980.py": "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a",
                    "start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",
                    "kotei980.py": "28ec013501235118cbc9b2ce59ba96e744a27ca6466efe943f0c7322e9df3d6e",
                    "mondai980.py": "a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d",
                    "nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd",
                    "kn980.py": "3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a",
                    "kotei980.json": "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d",
                    "stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709",
                    "fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380",
                    "fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6",
                    "r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",
                    "r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b",
                    "r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb",
                    "r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412",
                    "r2move.py": "29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c",
                    "r3g.py": "d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536",
                    "theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a"}),
         2: dict(commit="d9b645a3293e7c3847b9e080009188883f1d69bc",
             sha17={"run980.py": "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a",
                    "start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",
                    "kotei980.py": "28ec013501235118cbc9b2ce59ba96e744a27ca6466efe943f0c7322e9df3d6e",
                    "mondai980.py": "a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d",
                    "nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd",
                    "kn980.py": "3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a",
                    "kotei980.json": "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d",
                    "stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709",
                    "fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380",
                    "fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6",
                    "r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",
                    "r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b",
                    "r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb",
                    "r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412",
                    "r2move.py": "29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c",
                    "r3g.py": "d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536",
                    "theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a"})}


def han4(d):
    """走りの出口の記録の commit と、OUT の hajime.json の段の番号・commit。違えば字"""
    try:
        q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
    except (OSError, ValueError):
        return "deguchi.json が無いか読めない"
    if not isinstance(q, dict) or q.get("commit") != NAGASHITA4:
        return "deguchi.json の commit が、段 4 の走りの版と違うか、無い（直す前に P 統括へ）"
    mae = "（読み直しの前に P 統括へ）"
    try:
        h = json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(d))), "hajime.json"), encoding="utf-8"))
    except (OSError, ValueError):
        return "段の始めの記録 hajime.json が無いか読めない" + mae
    if not isinstance(h, dict) or type(h.get("dan")) is not int or h["dan"] != 4:
        return "hajime.json の段の番号が 4 でない" + mae
    if h.get("commit") != NAGASHITA4:
        return "hajime.json の commit が、段 4 の走りの版と違う" + mae
    return None


def han12(d, dan, yometa):
    """段 1・2 の走りの頭の 17 ファイルと版が、BAN12 と違えば字。
    yometa が偽の（読めなかった）走りは、読めた方の違いだけを言う（読めないことは、版の違いにしない）"""
    b, o = BAN12[dan], []
    try:
        h = D.gyou_atama(d + "/log")
    except Y.Kakeru:
        h = None
        if yometa:
            o.append("頭が読めない")
    if h is not None:
        got = h.get("sha256")
        if not isinstance(got, dict):
            o.append("head の sha256 が無い")
        else:
            w = sorted(k for k in set(b["sha17"]) | set(got) if k not in got or got.get(k) != b["sha17"].get(k))
            if w:
                o.append("head の sha256 が違うか欠ける：" + "・".join(w))
    try:
        q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
    except (OSError, ValueError):
        if yometa:
            o.append("deguchi.json が読めない")
    else:
        if not isinstance(q, dict) or q.get("commit") != b["commit"]:
            o.append("deguchi.json の commit が違うか、無い")
    return "、".join(o) or None


def dan_kiroku(oki, hs, kz):
    """段 1〜3 の置き場の記録（走りの並ぶ場所の 1 つ上の deguchi.json の commit と hyou）。oki は段の順の 3 つ。
    読めない・hyou が固定の表の値と違う・段 3 の版が段 3 を流した版と違う時は、止まる（走りを読む前に呼ぶ）。
    返すのは {段: 訳}：段 1・2 のうち、版が固定した版と違うか無い段"""
    o = {}
    for dan, d in enumerate(oki, 1):
        tomaru = "：走りを読まず、何も書かない。P 統括へ"
        try:
            q = json.load(open(os.path.join(os.path.dirname(os.path.abspath(d)), "deguchi.json"), encoding="utf-8"))
        except (OSError, ValueError):
            q = None
        if not isinstance(q, dict):
            raise SystemExit(f"段 {dan} の置き場の記録が読めない" + tomaru)
        if not q.get("hyou") == hs == kz["hyou"]["SM"]["v"]:
            raise SystemExit(f"段 {dan} の置き場の記録の hyou が、固定の表の値と違うか、無い" + tomaru)
        if dan == 3:
            if q.get("commit") != S.NAGASHITA:
                raise SystemExit("段 3 の置き場の記録の commit が、段 3 を流した版と違うか、無い" + tomaru)
        elif q.get("commit") != BAN12[dan]["commit"]:
            o[dan] = f"段 {dan} の置き場の記録の commit が、固定した版と違うか、無い"
    return o


def narabi_no_soto(d, name, kz):
    """歩の並び（s_000〜s_M、st_001〜st_M）の外の状態のファイルが在れば字（8232694164 の 4）"""
    M = D.kazu_no_hyou(kz, name)["M"]
    ok = {f"s_{k:03d}.npz" for k in range(M + 1)} | {f"st_{k:03d}.npz" for k in range(1, M + 1)}
    w = sorted(f for f in os.listdir(d) if f.startswith(("s_", "st_")) and f.endswith(".npz") and f not in ok)
    return "歩の並びの外の状態のファイルが在る：" + "・".join(w) if w else None


def t_no_warui(d):
    """使わない配列 t に有限でない数の在る状態のファイルの名（8232694164 の 3。止めない）"""
    o = []
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if not re.fullmatch(r"(s|st)_\d+\.npz", f):
            continue
        try:
            with np.load(f"{d}/{f}", allow_pickle=False) as q:
                if "t" in q.files and not np.isfinite(q["t"]).all():
                    o.append(f)
        except Exception:                        # 読めないファイル・配列は、ここでは名指さない
            pass
    return o


class H1(Y.Hashiri):
    """段 1 の走り。読み方は段 1 の台本のまま。どんな中身でも落とさず欠けにする"""
    def yomu(s, hyou, kz, ks):
        try:
            super().yomu(hyou, kz, ks)
        except Y.Kakeru:
            raise
        except Exception as e:
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")


class H4(S.Hashiri3):
    """段 4 の走り。段 3 の照らしのうち、版の照らしを段 4 の版と段の番号にする。状態の有限でない数は、読みに使う配列だけを見る（段 2 の決め 18）"""
    def yomu(s, hyou, kz, ks):
        try:
            D.Hashiri2.yomu(s, hyou, kz, ks)
            w = S.atama_no_chigai(s.h, s.name) or S.bn_no_chigai(s.d) or narabi_no_soto(s.d, s.name, kz) or han4(s.d)
            if w:
                raise Y.Kakeru(w)
        except Y.Kakeru:
            raise
        except Exception as e:
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")

    def ateru(s, s0):
        """線 7 は、量 − 線 <= 0 の形（8232694164 の 7 の②）。B_N は始めの曲線から出し直した値"""
        super().ateru(s0)
        if s.kata == "S2":
            B, um = 1.02 * float(s.B), s.sai["hayasa_max"]
            w = max(s.umax - B, um - s.sai["U_sigma"] / 1000)
            s.lines["7"] = {"pass": w <= 0, "worst": w}
            s.sai["sen"]["7"] = {"u_rho": dict(hidari=s.umax, migi=B), "速さ": dict(hidari=um, migi=s.sai["U_sigma"] / 1000)}


def hiyuugen(d):
    """log の頭と線・語に使う欄、状態の読みに使う配列のうち、有限でない数の在る所の字の全部（欄と歩）"""
    o = []
    try:
        L = [q for q in D.yurui(d + "/log") if q is not None]
    except OSError:
        L = []
    for q in L:
        if isinstance(q.get("head"), dict):
            o += [f"head の {k}" for k in D.ATAMA_KAZU if D.warui(q["head"].get(k))]
        if isinstance(q.get("E_next"), list) and q["E_next"] and D.warui(q["E_next"][0]):
            o.append("E_next")
        r = q.get("rec")
        if isinstance(r, dict):
            for m in D.RAN0 + (D.RAN + (("cells",),) if r.get("k") else ()):
                v = r
                for k in m:
                    v = v.get(k) if isinstance(v, dict) else None
                if D.warui(v):
                    o.append(f"歩 {r.get('k')} の {'.'.join(m)}")
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if not re.fullmatch(r"(s|st)_\d+\.npz", f):
            continue
        try:
            with np.load(f"{d}/{f}", allow_pickle=False) as q:
                for k in q.files:
                    if k in D.JOUTAI:
                        try:
                            if not np.isfinite(q[k]).all():
                                o.append(f"{f} の {k}")
                        except Exception:        # 読めない配列は、欠けの側で名指す
                            pass
        except Exception:
            pass
    return o


def hoka4(d, name, hyou, kz, ks):
    """有限でない数のほかに、欠け・記録の形の異常・頭の違いが在れば、その字。無ければ None"""
    w = D.kake_hoka(d, name, hyou, kz, ks)
    if w:
        return w
    try:
        h = D.gyou_atama(d + "/log")
        w = S.atama_no_chigai(h, name) or S.bn_no_chigai(d) or narabi_no_soto(d, name, kz) or han4(d)
        if w:
            return w
        if Y.gyou(d + "/bn.json")[0].get("name") != name:
            return "bn.json の name が違う"
        c0 = D.yomu_joutai(d + "/s_000.npz", "c1")[0]
        if np.isfinite(c0).all():
            B = Y.BN(c0.astype(complex), h["SGM"])[0]
            bn = Y.mp.mpf(Y.gyou(d + "/bn.json")[0]["B_N"])
            if not float(abs(bn / B - 1)) <= 1e-12:
                return "B_N が、bn.json と、この台本の 45 桁の数えで合わない"
    except Y.Kakeru as e:
        return str(e)
    except Exception as e:
        return f"照らせない（{type(e).__name__}）"
    return None


def soto78(d, name, kz):
    """有限の数だけで線 7・8 を見る。(外の歩が在る線 {線: (左辺 − 右辺 の最大, 分の名, 歩)}, 欄の値 {線: 最大 か None})。
    有限でない数の歩と分は飛ばす。外が無く、飛ばした歩か分が在る線の欄の値は None（8232694164 の 7 の①）"""
    h = D.kazu_no_hyou(kz, name)
    o, top, ana = {}, {}, set()

    def miru(sen, na, k, v, m):
        if not (isinstance(v, (int, float)) and math.isfinite(v)):
            ana.add(sen)
            return
        top[sen] = max(top.get(sen, v - m), v - m)
        if v > m and (sen not in o or v - m > o[sen][0]):
            o[sen] = (v - m, na, k)

    def hairetsu(f, key):
        try:
            with np.load(f"{d}/{f}", allow_pickle=False) as q:
                a = np.asarray(q[key])
            return a if np.isfinite(a).all() else None
        except Exception:
            return None
    M, R, ga = h["M"], h["R"], h["SGM"]
    c = {k: hairetsu(f"s_{k:03d}.npz", "c1") for k in range(M + 1)}
    c = {k: v.astype(complex) for k, v in c.items() if v is not None}
    B7 = None
    if 0 in c:
        try:
            B7 = 1.02 * float(Y.BN(c[0], ga)[0])
        except Exception:
            pass
    U = math.sqrt(ga / (max(h["rL"], h["rH"]) * R))
    try:
        L = D.yurui(d + "/log")
    except OSError:
        L = []
    aru = []
    for q in L:
        r = q.get("rec") if q is not None else None
        if not isinstance(r, dict):
            continue
        aru.append(r.get("k"))
        if B7 is not None:
            miru("7", "u_rho", r.get("k"), r.get("u_rho"), B7)
        for a in ("umax_L", "umax_H"):
            miru("7", a, r.get("k"), r.get(a), U / 1000)
    if B7 is None or any(k not in aru for k in range(M + 1)):
        ana.add("7")
    A = {}
    for k, v in c.items():
        try:
            A[k] = Y.menseki(v)
        except Exception:
            pass
    for n in range(M + 1):
        if n not in c:
            ana.add("8")
            continue
        try:
            miru("8", "形", n, Y.katachi(c[n], R), 1e-5)
        except Exception:
            ana.add("8")
        if not n:
            continue
        try:
            miru("8", "面積", n, abs(A[n] / A[0] - 1), 1e-12)
        except Exception:
            ana.add("8")
        cm, ce, mae = hairetsu(f"st_{n:03d}.npz", "cm"), hairetsu(f"s_{n:03d}.npz", "cells"), hairetsu(f"s_{n - 1:03d}.npz", "cells")
        if n - 1 not in c or cm is None or ce is None or mae is None:
            ana.add("8")
            continue
        try:
            p = Y.atsuryoku(c[n - 1] - complex(*(ce.astype(float) - mae.astype(float))) / h["N"], cm.astype(complex), c[n])
        except Exception:
            ana.add("8")
            continue
        miru("8", "圧力 名目の R", n, abs(p * R - 1), 1e-6)
        try:
            miru("8", "圧力 R_A", n, abs(p * math.sqrt(A[n - 1] / math.pi) - 1), 1e-6)
        except Exception:
            ana.add("8")
    atai = {s: top[s] if s in top and (s in o or s not in ana) and math.isfinite(top[s]) else None for s in ("7", "8")}
    return o, atai


def ateru_soto(q, kz):
    """当て切れない走りに、有限の数で見える線 7・8 の外を入れる。外が 1 つでも在れば True"""
    try:
        o = soto78(q.d, q.name, kz)[0]
    except Exception as e:
        q.chui.append(f"有限の数の歩の線 7・8 を見られない（{type(e).__name__}）")
        return False
    for sen, (w, na, k) in sorted(o.items()):
        q.lines[sen] = {"pass": False, "worst": w}
        q.chui.append(f"有限の数で線 {sen} の外（{na}、歩 {k}）")
    return bool(o)


def ran78(q, kz):
    """線 7・8 の欄は、どの行でも、有限なら値、有限でなければ null（8232694164 の 7 の①）。内外の判定は替えない"""
    if all(q.lines[k]["worst"] is not None for k in ("7", "8")):
        return
    try:
        atai = soto78(q.d, q.name, kz)[1]
    except Exception:
        return
    for k in ("7", "8"):
        if q.lines[k]["worst"] is None:
            q.lines[k] = {"pass": q.lines[k]["pass"], "worst": atai[k]}


def yomu1(dan1, hs, kz, ks):
    """段 1 の S の 10 本（段 1 の台本の main の S の分と同じ順と当て方）"""
    H = {}
    for n in Y.KAMI["S"][1]:
        q = H[n] = H1(dan1, n, hs, kz, ks)
        q.ate = False
        if q.complete:
            try:
                q.ateru(H.get(f"S0_{n.split('_')[1]}_24_1"))
                aru = ("7", "8") if q.kata == "S2" else ("5", "8")
                v = [q.lines[k]["worst"] for k in aru] + [q.pA, q.pR, q.ident]
                if any(q.lines[k]["pass"] is None for k in aru) or not all(x is not None and math.isfinite(x) for x in v):
                    raise ValueError("当てるはずの線が出ないか、測りの数が有限でない")
                q.ate = True
            except Y.Kakeru as e:
                q.complete = False
                q.wake.append(str(e))
            except Exception as e:
                q.wake.append(f"測りが数を出せなかった：{type(e).__name__}")
        if not q.complete:
            S.nashi(q)
            q.row, q.word = 1, "判定不能"        # 固定の表 1.4・元の紙：S の欠け・止まった走りは行 1
        elif not q.ate:
            S.nashi(q)
            q.row, q.word = 10, "判定不能"
        else:
            q.go()
    return list(H.values())


def yomu2(dan1, dan2, hs, kz, ks):
    """段 2 の S の 8 本（段 2 の台本の main の S の分と同じ）。(走り, dan1 の相手)"""
    aite = {n: D.Aite(dan1, n, hs, kz, ks) for n in D.AITE}
    H = []
    for n in D.S_NA:
        q = D.Hashiri2(dan2, n, hs, kz, ks)
        H.append(q)
        if q.complete:
            D.ateru(q, aite)
        D.go(q, aite)
        q.yometa = q.complete                    # この走り自身が読めたか（dan1 の欠けで落とす前）
        q.aite_dame = q.kata == "S2" and not (aite[f"S0_{n.split('_')[1]}_24_1"].complete and aite[n.replace("_36_", "_24_")].complete)
        if q.complete and q.aite_dame:
            q.chui.append("dan1 の相手が欠けて、線 6 と床が出ない")
            if q.word != "未達":
                q.complete, q.row, q.word = False, 1, "判定不能"
                q.wake.append("線 6 の入力（dan1）が欠けた")
    return H, aite


def yomu3(dan3, hs, kz, ks):
    H = []
    for n in S.NA:
        q = S.Hashiri3(dan3, n, hs, kz, ks)
        H.append(q)
        if q.complete:
            S.ateru(q)
        else:
            S.nashi(q)
        S.go(q)
    return H


def terashi(A, B, C):
    """読み直した段 1〜3 の走りが、前の読みの投稿の字で決まる分と違う所の字の並び。空なら同じ。
    投稿で決まる分：どの走りも欠けが無く、当てた線は内で、語は出ていない（行は無し）。段 2 の線 6 の傾きは 1.8 以上。
    段 2 の S2 の 6 本の行 5（読めない）の有無は、投稿の字で決まらないので照らさない（行 5 も通す）"""
    o = []
    for q in A + B + C:
        aru = ("5", "8") if q.kata in ("S0", "S1") else ("7", "8")
        yoi = (None, 5) if q.name.startswith("S2_") and "_36_" in q.name else (None,)
        if (not q.complete or getattr(q, "aite_dame", False) or q.row not in yoi
                or any(q.lines[k]["pass"] is not True for k in aru) or q.lines["6"]["pass"] is False):
            o.append(f"{q.name}（行 {q.row}、語 {q.word}" + ("" if q.complete else "、読めない") + "）")
    return o


def ateru4(q, s0):
    """線 7・8 と床 F。s0 は同じ滴の S0 の格子 48 の走り"""
    try:
        q.ateru(s0)
        v = [q.lines[k]["worst"] for k in ("7", "8")] + [q.pA, q.pR]
        if any(q.lines[k]["pass"] is None for k in ("7", "8")) or not all(x is not None and math.isfinite(x) for x in v):
            raise ValueError("当てるはずの線が出ないか、測りの数が有限でない")
        if not all(x is not None and math.isfinite(x) for x in [q.ident] + q.sa + ([] if q.F is None else [q.F])):      # 恒等式の差は歩ごと（max は NaN を落とし得る）
            q.chui.append("Σe_n か恒等式の差が有限でない")
            raise ValueError("測りの数が有限でない")
        q.ate = True
        u = lambda a: max(max(x["umax_L"], x["umax_H"]) for x in a) if a else None
        ato, mae = u([a for a in q.r if a["k"] * q.tau >= .5 * (1 - 1e-12)]), u([a for a in q.r if a["k"] * q.tau <= .5 * (1 + 1e-12)])
        if ato is not None and mae:
            q.sai["hayasa_ato_mae"] = ato / mae
            if ato / mae > 1.1:
                q.chui.append(f"後の半分で大きい（速さの比 {ato / mae:.3f}。記録だけ）")
    except Y.Kakeru as e:
        q.complete = False
        q.wake.append(str(e))
    except Exception as e:
        q.wake.append(f"測りが数を出せなかった：{type(e).__name__}")
    if not q.ate:
        S.nashi(q)


def sen6_48(q, c36):
    """線 6 の格子 36→48 の 1 組。どちらも時刻 .25 までの u_rho の最大"""
    c, f = D.saidai25(c36), D.saidai25(q)
    q.slope = math.log(c / f) / math.log(q.N / c36.N) if c > 0 and f > 0 else None
    z = q.sai["sen6"] = dict(arai_36=c, komakai_48=f, katamuki=q.slope, F=q.F, F_zan=q.sai.get("F_zan"), F_S0=q.sai.get("F_S0"))
    if f <= 1e-11:
        z["kumi"] = "丸めに届いた（通す）"
    elif q.F is None:
        z["kumi"] = "当てていない（床 F が出ない）"
    elif f < 100 * q.F:
        q.yomenai, z["kumi"] = True, "読めない（細かい方が 100F より小さい）"
    elif q.slope is not None and q.slope >= 1.8:
        z["kumi"] = "1.8 以上（通す）"
    else:
        z["kumi"] = "1.8 より小さい（外）"
        q.lines["6"] = {"pass": False, "worst": None if q.slope is None else 1.8 - q.slope}
    zen = "傾き " + ("出ない" if q.slope is None else f"{q.slope:.4f}") + f"、{z['kumi']}"
    if q.yomenai:
        zen += f"、F の 2 つの分 {q.sai['F_zan']:.3e}・{q.sai['F_S0']:.3e}"
    q.chui.append("線 6 の 36→48 の組（48→60 の組は流していない）：" + zen)


def go4(q, a24, c36, s0, warui=()):
    """語の表。線 7・8 の外（行 4）は、行 2 と、当て切れない行 10 より先（8216735454 の 1・2）。合格の語は出さない。
    warui：版の違う段 1・2 の走りの名。その走りは、行 2 と線 6 に使わない（8232694164 の 5）"""
    a24_ok, c36_ok = a24.complete and a24.name not in warui, c36.yometa and c36.name not in warui
    if not q.complete:
        q.row, q.word = 1, "判定不能"
    elif any(q.lines[k]["pass"] is False for k in ("7", "8")):
        q.row, q.word = 4, "未達"
    elif not q.ate:
        q.row, q.word = 10, "判定不能"
    elif a24_ok and max(x["u_rho"] for x in a24.r) <= 1e-11:
        q.row, q.word = 2, "判定不能"
    elif q.yomenai:
        q.row, q.word = 5, "判定不能"
    elif q.lines["6"]["pass"] is False:
        q.row, q.word = 6, "未達"
    q.aite_dame = not (a24_ok and c36_ok and s0.complete)
    if q.complete and q.aite_dame:
        q.chui.append("相手（格子 24・36 の S2 か、格子 48 の S0）が欠けるか版が違い、行 2・線 6・床のどれかが出ない")
        if q.word != "未達":
            q.complete, q.row, q.word = False, 1, "判定不能"
            q.wake.append("線 6 か床の入力が欠けたか、版が違う")


def han_no_tani(A, B, warui):
    """段 1・2 の版の違う走りと、その走りを使う段 2 の走りを行 1 にする（8232694164 の 5。全部は止めない）。段 1〜3 の照らしの後に呼ぶ"""
    for q in A + B:
        tsukau = [q.name]
        if q in B and q.kata == "S2":
            tsukau += [f"S0_{q.name.split('_')[1]}_24_1", q.name.replace("_36_", "_24_")]
        w = [f"{n}（{warui[n]}）" for n in tsukau if n in warui]
        if not w:
            continue
        q.wake.append("版の違う走りを使う（P 統括へ）：" + "、".join(w))
        q.aite_dame, q.yomenai = True, False
        q.lines["6"] = {"pass": None, "worst": None}
        if "sen6" in q.sai:
            q.sai["sen6"] = dict(q.sai["sen6"], kumi="当てていない（版の違う走りを使う）")
        if any(c.startswith("線 6 の 24→36 の組") for c in q.chui):      # note の字にも「通す・読めない・外」を残さない
            q.chui = [c for c in q.chui if not c.startswith("線 6 の 24→36 の組")] + ["線 6 の 24→36 の組は当てていない（版の違う走りを使う）"]
        if q.word != "未達" or q.row == 6:       # 行 6 は線 6 だけから出る未達。組を出さないので残さない
            q.complete, q.row, q.word = False, 1, "判定不能"


def yomu4(dan4, aite, H2, H3, hs, kz, ks, warui=()):
    c36 = {q.name: q for q in H2}
    s0 = {q.name: q for q in H3}
    H = []
    for n in NA4:
        q = H4(dan4, n, hs, kz, ks)
        H.append(q)
        a0 = s0[f"S0_{n.split('_')[1]}_48_1"]
        b = c36[n.replace("_48_", "_36_")]
        a24 = aite[n.replace("_48_", "_24_")]
        # 決め 3：行 2 は全部の歩の最大で見る。時刻 .25 まででだけ 1e-11 以下なら、使う単位（この走りと次数の 2 組）が INVALID
        q.invalid = a24.complete and max(x["u_rho"] for x in a24.r) > 1e-11 and D.saidai25(a24) <= 1e-11
        nf = hiyuugen(q.d)
        if nf:                                    # 語がどれでも、欠けで止まっても、必ず書く
            q.chui.append("有限でない数（NaN・inf）の欄と歩：" + "、".join(nf))
        tn = t_no_warui(q.d)
        if tn:
            q.chui.append("状態の t に有限でない数（使わない配列。止めない）：" + "・".join(tn))
        if [a for a in (a24.name, b.name) if a in warui]:
            q.chui.append("版の違う走りを使う（P 統括へ）：" + "、".join(f"{a}（{warui[a]}）" for a in (a24.name, b.name) if a in warui))
        if q.complete:
            ateru4(q, a0)
            if q.complete and not q.ate:
                ateru_soto(q, kz)
        else:
            S.nashi(q)
        if q.complete and q.ate and not q.invalid:
            # 36 の走り自身が読めていれば、dan1 の欠けに依らず傾きは出る。格子 24 か 36 の S2 が版の違う走りなら出さない（8241391478）
            if b.yometa and b.name not in warui and a24.name not in warui:
                sen6_48(q, b)
            else:
                q.chui.append("線 6 の 36→48 の組は当てていない：格子 36 の相手が読めないか、格子 24・36 の S2 が版の違う走り")
        go4(q, a24, b, a0, warui)
        # 8232694164 の 2：頭の数の欄か log の cells が有限でない走りは、どの走りかが確かめられないので行 1 のまま。線の外が見えた事は書く
        if not q.complete and any(x.startswith("head の ") or (x.startswith("歩 ") and x.endswith(" の cells")) for x in nf):
            if ateru_soto(q, kz):
                q.chui.append("頭の数の欄か log の cells が有限でない走りで、有限の数で線 7・8 の外が見えた。行 1 のまま。P 統括へ")
        # 8219544969 の 1：有限でない数で読めない走りは、欠け・形の異常・頭の違いが無く、有限の数で線 7・8 の外が在れば行 4。無ければ行 1 のまま
        elif not q.complete and nf and not (q.died or q.tomatta):
            w = hoka4(q.d, n, hs, kz, ks)
            if w:
                q.wake.append(f"ほかの欠けか違いも在る：{w}")
            elif ateru_soto(q, kz):
                q.row, q.word = 4, "未達"
        if q.invalid:
            q.chui.append(INVALID + "。次数の 2 組（24→36・36→48）も INVALID。値の後に決めず P 統括へ")
            q.aite_dame = True
            if q.word != "未達":                  # 線 7・8 は格子 24 を使わないので、外なら行 4 のまま
                q.complete, q.row, q.word = False, 1, "判定不能"
                q.wake.append(INVALID)
        ran78(q, kz)
    return H


def kami_no_go(H, H4_, ban=()):
    """S の紙の、段 4 の走りまでの語。未達が 1 本でも在れば未達。無ければ語は出さない（8216735454 の 5。48→60 の組が無い）"""
    soto = lambda q: [k for k, v in q.lines.items() if v["pass"] is False]
    narabi = [f"{q.name} 行 {q.row} {q.word}" + (f"（{'・'.join(q.wake)}）" if q.wake else "") + (f"（線 {'・'.join(soto(q))} の外）" if soto(q) else "") for q in H if q.word]
    o = [f"段 1〜4 の S の {len(H)} 本の読み。格子 48→60 の組と格子 60 の走りは、流していない。S3 は 256 点の設定で"]
    g5 = [q.name for q in H if q.name.startswith("S2_") and "_36_" in q.name and q.row == 5]
    if g5:                                       # 8232694164 の 1：結果の投稿に写せる行
        o.insert(1, "格子 36 の行 5「次数は読めない」（24→36 の組）：" + "、".join(g5) + "。前の読みの投稿 8162338497 には、行 5 の有無が書かれていない")
    o[1:1] = [f"{w}。その段の走りの全部を版の違う走りにした（P 統括へ）" for w in ban]
    u = [(q.sai["u_rho_max"], q.name) for q in H if q.kata == "S2" and q.complete and "u_rho_max" in q.sai]
    if u:
        o.append("不等間隔の円には偽の流れが在る。読めた S2 の ‖u‖_ρ の最大は %.3e（%s）" % max(u))
    dame = [q.name + ("（途中で止まった）" if getattr(q, "tomatta", None) or q.died else "") for q in H if not q.complete and q.word != "未達"]
    if dame:
        o.append("読めない走り（NOT RUN か INVALID。S の止まった走りは行 1）：" + "、".join(dame))
    if narabi:
        o.append("、".join(narabi))
    o += [f"{q.name}：{'・'.join(q.chui)}" for q in H if q.chui]
    a = [q for q in H if q.word == "未達"]
    if a:
        return dict(row=min(q.row for q in a), word="未達", note="。".join(o))
    return dict(row=None, word=None, note="。".join(["語はまだ出ない。48→60 の組が無い（紙の合格の語は出さない。G4 と項目 16 は「判定不能」のまま）"] + o))


def main(dan1, dan2, dan3, dan4, kotei, hyou, out):
    require_open = Y.mon()
    dame = []
    for g in KUMI:                               # 値の前に、門を全部聞く
        try:
            require_open(D.HAN, g)
        except SystemExit as e:
            dame.append(str(e))
    if dame:
        raise SystemExit("許しが無い：何も開かない（" + "／".join(dame) + "）")
    if any(v is None for b in BAN12.values() for v in b.values()):
        raise SystemExit("段 1・2 の版の定数 BAN12 が空欄：走りを読まない（主が、値の前に入れる）")
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    hs, ks, kz = sha(hyou), sha(kotei), json.load(open(kotei, encoding="utf-8"))
    ban = dan_kiroku((dan1, dan2, dan3), hs, kz)  # 走りより先に、置き場の記録を見る
    A = yomu1(dan1, hs, kz, ks)
    B, aite = yomu2(dan1, dan2, hs, kz, ks)
    C = yomu3(dan3, hs, kz, ks)
    chigai = terashi(A, B, C)                    # 段 4 を開く前に照らす（8216735454 の 6）
    if chigai:
        raise SystemExit("段 1〜3 の語が、前の読みと違う：段 4 は開かず、何も書かない。P 統括へ：" + "、".join(chigai))
    warui = {}                                   # 段 1・2 の頭の 17 ファイルと版（8232694164 の 5）。違う走りを使う単位だけ行 1
    for dan, H in ((1, A), (2, B)):
        for q in H:
            # 段の置き場の版が違えば全部。読めない走り（もう行 1）も、版の違いが読めれば入れる（組の語を出さないため）
            w = ban[dan] if dan in ban else han12(q.d, dan, q.complete)
            if w:
                warui[q.name] = w
    han_no_tani(A, B, warui)
    for q in B:
        if q.name.startswith("S2_") and q.row == 5:      # 8232694164 の 1
            q.sai["sen6"] = dict(q.sai["sen6"], kumi="行 5「次数は読めない」（細かい方が 100F より小さい）")
    E = yomu4(dan4, aite, B, C, hs, kz, ks, warui)
    runs, sai, pairs = {}, {}, {}
    for dan, H in ((1, A), (2, B), (3, C), (4, E)):
        for q in H:
            runs[q.name] = dict(dan=dan, hyou_ok=q.hyou_ok, complete=q.complete and not getattr(q, "aite_dame", False), lines=q.lines, F=q.F, ident_dn_max=q.ident, p_RA_max=q.pA, p_nominalR_max=q.pR)
            sai[q.name] = dict(row=q.row, word=q.word, wake=q.wake, chui=q.chui, **q.sai)
            if "sen6" in q.sai:
                pairs[f"{q.name.split('_')[1]}_{q.name.split('_')[3]}_{'24_36' if dan == 2 else '36_48'}"] = q.sai["sen6"]
    for q in E:
        if q.invalid:
            _, d, _, p = q.name.split("_")
            for g in ("24_36", "36_48"):
                pairs[f"{d}_{p}_{g}"] = dict(pairs.get(f"{d}_{p}_{g}", {}), kumi=INVALID)
    for d in "lh":
        for p in "123":
            pairs[f"{d}_{p}_48_60"] = dict(kumi="流していない")
    o = dict(inputs=dict(hyou_sha256=hs, kotei_sha256=ks), runs=runs, pairs=pairs, sheets=dict(S=kami_no_go(A + B + C + E, E, list(ban.values()))))
    for f, v in ((out, o), (out + ".shousai.json", sai)):
        with open(f + ".tmp", "w", encoding="utf-8") as w:
            json.dump(v, w, ensure_ascii=False, indent=1, allow_nan=f == out + ".shousai.json")
        os.replace(f + ".tmp", f)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 8:
        raise SystemExit("使い方：yomi_b_s45.py <dan1> <dan2> <dan3> <dan4> <kotei980.json> <980_LINES.md> <out.json>")
    main(*sys.argv[1:])
