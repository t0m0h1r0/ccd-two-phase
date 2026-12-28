"""V 検証の副。#1037 段 2 の出力の JSON の数だけを読み、線を当て直し、読みの紙の数と照らす。
標準の部品だけ。crest・1037_p0.py は import しない。CREST の量は何も計算しない（足し引き・割り算・SHA-256 だけ）。
  python3 -I design/checks/V_1037_yomi_su.py リポジトリの根"""
import hashlib, json, math, os, re, sys
NE = sys.argv[1]; C = os.path.join(NE, "design", "checks"); O = os.path.join(C, "1037_p0_out"); STEP = os.path.join(NE, "crest", "step")
J = {k: json.load(open(os.path.join(O, k + ".json"), encoding="utf-8")) for k in ("24.honban", "36.honban", "24.shiken", "verdict", "24.env", "36.env")}
YOMI = open(os.path.join(C, "1037_p0_yomi.md"), encoding="utf-8").read()
hazure = []
def iu(na, ok, naka=""):
    print(("合" if ok else "外れ") + "  " + na + ("：" + str(naka) if naka != "" else ""))
    if not ok: hazure.append(na)
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

print("== 1 SHA-256・版 ==")
for f in ("1037_p0.py", "1037_p0.sh", "1037_p0_go.py"): iu(f"{f} の SHA が紙に在る", sha(os.path.join(C, f)) in YOMI)
for f in sorted(os.listdir(O)): iu(f"{f} の SHA が紙に在る", sha(os.path.join(O, f)) in YOMI)
man = json.load(open(os.path.join(STEP, "MANIFEST.json"), encoding="utf-8")); me = sha(os.path.join(C, "1037_p0.py"))
for k in ("24.honban", "36.honban", "24.shiken"):
    d = J[k]; iu(f"{k} 台本の SHA", d["台本"] == me); iu(f"{k} 版の行", d["版"] == dict(python="3.13.5", numpy="2.5.5", scipy="1.18.1"), d["版"])
    bad = [f for f, s in d["照らした版"].items() if sha(os.path.join(STEP, f)) != s]; iu(f"{k} 照らした版 {len(d['照らした版'])} 個が木の物と同じ", not bad, bad)
    mb = [f for f, s in d["照らした版"].items() if f in man and man[f].get("sha256_copy") != s]; iu(f"{k} 表と同じ", not mb, mb)
iu("verdict 台本の SHA", J["verdict"]["台本"] == me)
REQ = dict(NGQ="12", NGCT="24", CASE="tgs", WT="mass", PAD="1", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", RV="1", RHO="1e2", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
for n, m, nc in ((24, 24, 16), (36, 54, 24)):
    v = J[f"{n}.env"]["values"]; w = dict(REQ, N=str(n), M=str(m), NC=str(nc), NTH=str(64*nc)); iu(f"{n} 環境：要る値 {len(w)} 個、ほか全部 unset", all(v[k] == x for k, x in w.items()) and all(x == "unset" for k, x in v.items() if k not in w) and J[f"{n}.env"]["case"] == {})
    iu(f"{n} 刻み T/M = 1.8 h^2", abs(.075/m*n*n - 1.8) < 1e-12)
    t = [g for g in J[f"{n}.honban"]["門と対照"] if g["名"] == "道 B の τ"][0]; iu(f"{n} 道 B の τ = 1.8h^2/32, /64", abs(t["値"]*32*n*n - 1.8) < 1e-12 and abs(t["替えた値"]*64*n*n - 1.8) < 1e-12)

print("== 2 門と対照の全部の行（数から当て直す） ==")
def ateru(g):
    v, s, na = g["値"], g["線"], g["名"]
    if "自分" in g: return v <= .02*g["自分"]
    if na == "Ⅱa s": return .8 <= v <= 1.2
    if "替えた値" in g: return v != g["替えた値"] and min(v, g["替えた値"]) > 0
    if na.startswith("印の"): return v == 0
    if na.startswith("帯"): return v > 0
    if na.startswith("相 L の重み"): return v <= 1e-9 and s == 1e-9
    if na.startswith(("拘束の残り", "流量", "K*y_U")): return v <= 1e-10 and s == 1e-10
    if na.startswith("始めの"): return v <= 1e-3 and s == 1e-3
    if na.startswith(("Ⅰa", "Ⅰb")): return v <= 1e-9 and s == 1e-9
    if v is True or v in ("違い無し", "0 でない有限の数", "無い"): return True
    return None
for k in ("24.honban", "36.honban", "24.shiken"):
    gy = J[k]["門と対照"]; r = [ateru(g) for g in gy]; iu(f"{k} 行 {len(gy)}、成の欄が全部はい・外れた行 0・当て直しも全部成る", all(g["成"] is True for g in gy) and J[k]["外れた行"] == [] and all(x is True for x in r), [g["名"] for g, x in zip(gy, r) if x is not True])
na24, na36 = [[(g["段"], g["名"]) for g in J[f"{n}.honban"]["門と対照"]] for n in (24, 36)]; iu("2 つの格子の行の名が同じ", na24 == na36, len(na24))
s = {(g["段"], g["名"]): g["値"] for g in J["24.shiken"]["門と対照"] if g["段"] in ("門", "対照")}; h = {(g["段"], g["名"]): g["値"] for g in J["24.honban"]["門と対照"] if g["段"] in ("門", "対照")}; iu(f"格子 24 の門と対照 {len(h)} 行は、試験と本番で同じ数", s == h, [k for k in h if s.get(k) != h[k]])

print("== 3 語 ==")
for n in (24, 36):
    b = J[f"{n}.honban"]["本番"]; gy = {g["名"]: g["値"] for g in J[f"{n}.honban"]["門と対照"]}
    for q, e, t, uchi, a in (("Q", "ε", "ε の項", "ε_求 の内訳", "Q"), ("Q_n", "ε_n", "ε_n の項", "ε_n の内訳（求）", "Q_n")):
        wa = math.fsum(b[t].values()); iu(f"{n} {q} > 10{e}", b[q] > 10*wa, f"{b[q]:.6e} > {10*wa:.6e}、余裕 {b[q]/(10*wa):.4g}"); iu(f"{n} {e} = 5 項の和", len(b[t]) == 5 and abs(wa - b[e]) <= 1e-15*wa*4)
        iu(f"{n} {e} の項にちょうど 0・負・数でない物が無い", all(isinstance(x, float) and math.isfinite(x) and x > 0 for x in b[t].values())); iu(f"{n} {e} ε_求 = 点 + 標本", abs(b[uchi]["点"] + b[uchi]["標本"] - b[t]["ε_求"]) <= 1e-15*b[t]["ε_求"]*4)
        iu(f"{n} {e} の Q_Ⅰ = max(Ⅰa, Ⅰb)", b[t]["Q_Ⅰ"] == max(gy[f"Ⅰa {a}"], gy[f"Ⅰb {a}"])); print("     各項/値：" + "、".join(f"{k} {x/b[q]:.3g}" for k, x in b[t].items()) + f"、ε_切/ε {b[t]['ε_切']/wa:.5f}")
        v = J["verdict"]["語"][q]; iu(f"{n} verdict の {q} の数と語", v["語"] == "0 でない" and v["格子"][str(n)][q] == b[q] and abs(v["格子"][str(n)]["ε"] - wa) <= 1e-15*wa*4 and v["格子"][str(n)]["線の上"] is True)
    iu(f"{n} Q_n <= Q、Q_n/Q の欄", b["Q_n"] <= b["Q"] and abs(b["Q_n/Q"] - b["Q_n"]/b["Q"]) < 1e-15); d = J[f"{n}.honban"]["距離_割るh"]; iu(f"{n} 距離 {len(d)} 個が 1e-6 以上", all(x >= 1e-6 for x in d.values()), min(d.values()))
    iu(f"{n} θ を 0 に置いた相は無い・状態", J[f"{n}.honban"]["θ を 0 に置いた相（4 節の注 2）"] == [] and J[f"{n}.honban"]["状態"] == "読めた"); iu(f"{n} q の列は 2N_c 個", len(b["q"]) == 4*n//3)
    qx, qy = b["q"][0::2], b["q"][1::2]; kawari = lambda c: sum(1 for i in range(len(c)) if c[i]*c[i - 1] < 0); print(f"     q の列で隣と符号が違う所：x {kawari(qx)}/{len(qx)}、y {kawari(qy)}/{len(qy)}")

print("== 4 読みの紙の 4 節の表（紙の数を、桁の数だけ丸めた値と照らす） ==")
kazuRE = re.compile(r"(?<![\w.])-?(?:\d+\.\d+|\.\d+|\d+)(?:e-?\d+)?")
def kuraberu(na, ji, atai):
    ji = ji.replace("−", "-").replace("**", ""); xs = kazuRE.findall(ji)
    if len(xs) != len(atai): iu(na, False, f"個数 {len(xs)} と {len(atai)}：{ji}"); return
    bad = []
    for x, a in zip(xs, atai):
        m = x.split("e")[0].lstrip("-").replace(".", "").lstrip("0"); p = max(1, len(m)); y = float(f"{a:.{p - 1}e}")
        if not math.isclose(float(x), y, rel_tol=1e-12, abs_tol=0 if y else 1e-300) and abs(float(x) - a) > .5000001*10**(math.floor(math.log10(abs(a))) - p + 1 if a else 0): bad.append((x, a))
    iu(f"{na}（{len(xs)} 個）", not bad, bad if bad else "")
gyou = {}
for l in YOMI.splitlines():
    if l.startswith("| "): c = [x.strip() for x in l.strip("|").split(" | ")]; gyou.setdefault(c[0].strip("| "), []).append([x.strip("| ") for x in c[1:]])
def cel(atama, i=0): k = [k for k in gyou if k.startswith(atama)]; assert len(k) == 1, (atama, k); return gyou[k[0]][i]
B = {n: J[f"{n}.honban"]["本番"] for n in (24, 36)}; G = {n: {(g["段"], g["名"]): g for g in J[f"{n}.honban"]["門と対照"]} for n in (24, 36)}; D = {n: J[f"{n}.honban"]["距離_割るh"] for n in (24, 36)}; K = {n: J[f"{n}.honban"]["記録だけ"] for n in (24, 36)}
kuraberu("値", " ".join(cel("**値**")), [B[24]["Q"], B[24]["Q_n"], B[36]["Q"], B[36]["Q_n"]]); kuraberu("ε", " ".join(cel("**ε（5 項")), [B[24]["ε"], B[24]["ε_n"], B[36]["ε"], B[36]["ε_n"]])
for a, k in (("ε_丸 |", "ε_丸"), ("ε_反 |", "ε_反"), ("ε_切（", "ε_切"), ("Q_Ⅰ（", "Q_Ⅰ")):
    c = [r for kk, rs in gyou.items() if kk.startswith(a.rstrip(" |")) and "/Q" not in kk and "・" not in kk for r in rs]; kuraberu(k, " ".join(c[0]), [B[n][t][k] for n in (24, 36) for t in ("ε の項", "ε_n の項")])
kuraberu("ε_求（点＋標本）", " ".join(cel("ε_求（点")).replace("＋", " "), [x for n in (24, 36) for t, u in (("ε の項", "ε_求 の内訳"), ("ε_n の項", "ε_n の内訳（求）")) for x in (B[n][t]["ε_求"], B[n][u]["点"], B[n][u]["標本"])])
def gv(n, na, dan=None): return [g["値"] for (d, m), g in G[n].items() if m.startswith(na) and (dan is None or d == dan)]
for i, n in enumerate((24, 36)):
    kuraberu(f"{n} 重みの和", cel("相 L の重みの和")[i], gv(n, "相 L の重みの和")); kuraberu(f"{n} 流量", cel("流量")[i], gv(n, "流量")); kuraberu(f"{n} 面積・中心", cel("始めの面積・中心")[i], gv(n, "始めの面積") + gv(n, "始めの中心")); kuraberu(f"{n} 拘束・K*y_U", cel("拘束の残り")[i], gv(n, "拘束の残り") + gv(n, "K*y_U"))
    kuraberu(f"{n} 帯の点", cel("帯の中の点の数")[i], gv(n, "帯")); kuraberu(f"{n} Ⅰ", cel("Ⅰa `Q`")[i], [*gv(n, "Ⅰa Q"), *gv(n, "Ⅰb Q")]); kuraberu(f"{n} Ⅱa", cel("Ⅱa s")[i], gv(n, "Ⅱa"))
    for a in ("Ⅱb", "Ⅱc", "Ⅱd 相 L だけ", "Ⅱd 相 H だけ"): g = [v for (d, m), v in G[n].items() if m.startswith(a)]; kuraberu(f"{n} {a}", cel(a)[i], [x for v in g for x in (v["値"], v["自分"])])
    g = {m: v for (d, m), v in G[n].items() if "替えた値" in v}; kuraberu(f"{n} 替えた値", cel("替えた値と違う")[i], [x for m in ("解きの直しの回数", "n_s", "点の総数", "道 B の τ") for x in (g[m]["値"], g[m]["替えた値"])])
    kuraberu(f"{n} 距離", cel("格子の角・曲線の節点")[i], [D[n][k] for k in ("格子の角", "曲線の節点と格子の線", "極 x 小 と格子の線", "極 x 大 と格子の線", "極 y 小 と格子の線", "極 y 大 と格子の線")]); kuraberu(f"{n} 線の向き", cel("線の向き")[i], [v for k, v in D[n].items() if k.startswith("線の向き")])
    k = K[n]; kuraberu(f"{n} γ", cel("γ、L・H")[i], [k["相 L"]["max|γ|"], k["相 H"]["max|γ|"], k["相 L"]["γ の弧の 2 乗平均"], k["相 H"]["γ の弧の 2 乗平均"]]); kuraberu(f"{n} 帯の 2 乗平均", cel("帯の 2 乗平均、L・H")[i], [k["相 L"]["θ の帯の 2 乗平均"], k["相 H"]["θ の帯の 2 乗平均"], k["相 L"]["(θ·∇)y の帯の 2 乗平均"], k["相 H"]["(θ·∇)y の帯の 2 乗平均"]])
    kuraberu(f"{n} Q_n/Q", cel("`Q_n/Q`／θ")[i].split("／")[0], [B[n]["Q_n/Q"]]); kuraberu(f"{n} sin 3φ", cel("Ⅱd の sin 3φ")[i], [v for a, v in J[f"{n}.honban"].items() if a.startswith("Ⅱd")]); kuraberu(f"{n} 時間・メモリ", cel("時間・最大メモリ")[i], [J[f"{n}.honban"]["秒"], J[f"{n}.honban"]["最大メモリ_GB"]])

print("== 5 読みの紙の 5・6・7 節の割り算（手で照らす数） ==")
for q, e, t in (("Q", "ε", "ε の項"), ("Q_n", "ε_n", "ε_n の項")): print(f"  {q}：24/36 の比 {B[24][q]/B[36][q]:.6g}；" + "；".join(f"{n}：ε/{q} {B[n][e]/B[n][q]:.4g}、ε_求/{q} {B[n][t]['ε_求']/B[n][q]:.4g}、ε_切/{q} {B[n][t]['ε_切']/B[n][q]:.4g}、{q}/10ε {B[n][q]/10/B[n][e]:.5g}" for n in (24, 36)))
print(f"  幅の上の端の何倍：Q {B[24]['Q']/1e-4:.4g}、Q_n {B[24]['Q_n']/1e-4:.4g}、中心の何倍(36) {B[36]['Q']/5e-7:.4g}、比/20 {B[24]['Q']/B[36]['Q']/20:.4g}")
wL, wH = .01/1.01, 1/1.01
for n in (24, 36):
    L, H = K[n]["相 L"], K[n]["相 H"]; r = "γ の弧の 2 乗平均"; f = "(θ·∇)y の帯の 2 乗平均"; print(f"  {n}：r_K の幅 {wH*H[r] - wL*L[r]:.6g}〜{wH*H[r] + wL*L[r]:.6g}；(θ·∇)y/γ L {L[f]/L[r]:.4g} H {H[f]/H[r]:.4g}；c_P 弧 {B[n]['Q']/4/(wH*H[r] + wL*L[r]):.4g} 最大 {B[n]['Q']/4/(wH*H['max|γ|'] + wL*L['max|γ|']):.4g}；max γ_H/1e-4 {H['max|γ|']/1e-4:.4g} 弧 {H[r]/1e-4:.4g}")
print(f"  24/36：γ 弧 L {K[24]['相 L'][r]/K[36]['相 L'][r]:.5g} H {K[24]['相 H'][r]/K[36]['相 H'][r]:.5g}；(θ·∇)y L {K[24]['相 L'][f]/K[36]['相 L'][f]:.5g} H {K[24]['相 H'][f]/K[36]['相 H'][f]:.5g}")

print("== 6 事後に見た割り算（語に使わない） ==")
for n in (24, 36):
    t1 = 1.8/n/n/32; L, H = K[n]["相 L"], K[n]["相 H"]; print(f"  {n}：ε_切/τ_1^2 Q {B[n]['ε の項']['ε_切']/t1**2:.5g} Q_n {B[n]['ε_n の項']['ε_切']/t1**2:.5g}；弧の 2 乗平均の差 L-H {L[r] - H[r]:.4g}（比 {(L[r] - H[r])/H[r]:.3g}）；最大の差 L-H {L['max|γ|'] - H['max|γ|']:.4g}；Q/(帯の (θ·∇)y H) {B[n]['Q']/H[f]:.4g}；線に落ちるには Q を {1 - 10*B[n]['ε']/B[n]['Q']:.4g} だけ減らす")
print(f"  ε_切 の比 24/36：Q {B[24]['ε の項']['ε_切']/B[36]['ε の項']['ε_切']:.5g}、Q_n {B[24]['ε_n の項']['ε_切']/B[36]['ε_n の項']['ε_切']:.5g}；τ_1^2 の比 {(36/24)**4:.5g}")
print("== 7 照らしの道具が外れを拾う事（わざと外した数。下の 4 行は「外れ」と出るのが正しい） =="); mae = len(hazure)
kuraberu("わざと 1：値の列の 3 つめを 1.001 倍", " ".join(cel("**値**")), [B[24]["Q"], B[24]["Q_n"], B[36]["Q"]*1.001, B[36]["Q_n"]]); kuraberu("わざと 2：符号を逆", cel("Ⅱd の sin 3φ")[0], [-v for a, v in J["24.honban"].items() if a.startswith("Ⅱd")])
kuraberu("わざと 3：格子を取り違え", cel("流量")[0], gv(36, "流量")); iu("わざと 4：線を外れた行", ateru(dict(名="Ⅱb Q（差）", 値=.03, 線="", 自分=1.)))
hirotta = len(hazure) - mae; del hazure[mae:]; print(f"わざと外した 4 つのうち、拾った数 {hirotta}")
print(f"外れ {len(hazure)}：{hazure}")
