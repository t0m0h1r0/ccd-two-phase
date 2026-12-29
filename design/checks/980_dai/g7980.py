"""G7（P・Pε・Pμ の 14 本）の道具の走り・段 1・段 2 を、台帳を通して順に流す。固定の表：980_LINES_G7_256.md（ea294080）と、その元の 980_LINES_G7.md（1d153bfa）の 5 節。線・組・数は替えない。
  道具の走り：python g7980.py OUT --ledger 台帳の入口 --naru T 理論の「成る」の投稿の番号 --dan 0 [-j 本数] [--yotei]
  段 1（4 本）：同じ OUT で --dan 1。段 2（10 本）：--dan 2 --kime P 統括の決めの投稿の番号（段 1 の後の 1 行。無ければ始まらない）。同じ命令をもう 1 度流すと、済んだ物を飛ばし、途中の走りは最後の歩の次から続ける。
まだ始まらない形：kotei980.json の ten.V（V 検証が点の数の決めを見た版）か、hyou.G7・hyou_han.G7（256 点の新しい固定の表の SHA-256 と、版と道）が空なら、1 本も流さない。hyou.G7 に前の 64 点の表 1d153bfa の SHA-256（hyou_64.G7）が入っていても流さない。点の数は同じ紙の ten.G7（256）の 1 か所。
流す前（1 本ごと）：木が commit どおり、hyou.G7 が固定の表の SHA-256 と同じ、14 本の数がそろう、使えるメモリが 16 GB 以上、1 本ごとの上限（RLIMIT_AS。台帳の GB の 2 倍 − 1。jogen980.sh）、計算に使うファイルが道具の走りの時の commit と同じ。
  出力の場所 OUT（表の 3 節。W・Wh・B には掛からない）：始める時に無いか空。続けるのは、OUT/hajime.json の hyou・ten・ten.V・commit が今と同じで、済みの走りの頭の hyou・ten も同じ時だけ。違えば 1 本も始めない。
道具の走り：PS_l・PL_l・PS_h・PL_h の _24_1、足しの無し 64 歩 ＋ 有り 64 歩（dougu980.sh）。判じ（5.1 節の 3〜7）は dougu980.g7。外れた組は「乱れの形 x 滴」で NOT RUN：
  ビットが違う・歩が足りない・stop が lines を超える・格子 24 の 5 か 6 の外れ → その単位の全部。格子 36 だけの 5・6 の外れ → 格子 36 の分だけ。費用の門（M4 の甲の形。P 統括 8168102957 の 1）：q =（足し有りの 1 歩の秒の中央の値 + .6）÷ 10.59、C = 50 q。1 歩の秒は 4 組の一番大きい物（途中で止まった組は除く。1 組も終えていなければ数が無い）。C が 80 以下でない・数が無い → 14 本を 1 本も始めない（式と数は dougu980.py の頭）。
  道具の走りが途中で止まった・有限でない数 → 語を付けず「256 点の道具の走りで止まった」と名指し、同じ単位で返す。残る組は流してよい。
段：1 は P0_l を先に、残りは同時でよい。2 は ① h の P0・PS・PL ② l の 3 本 ③ Pμ の 4 本。1 本ごとに 走り → 門 → 機械の確かめ。
止める：記録に died が在る・線に使う数が有限でない → 欄が欠けても、行が壊れていても FAIL（5.4 節の 2 と、ea294080 の 2 節の読みの順）：残りを始めず、この台本が起こした、流れている走りも PID で止める。欄が欠けた・門がそろわない → 新しく始めない。OUT/TOMERU_G7 を人が置く（読みで FAIL が出た時）→ 同じく止める（次の 1 本の始めの前か、30 秒ごとの見張りで）。
  止まった・始まらない時は、組・止まった本（止めた本を含む）・始まらない本・渡し先の 1 行を出す（dan980.shiraseru。#1046 の形。状態は `run_names.py show OUT/namae_<段>.jsonl`）。止める所（PID で、予約を残さずに）は dan980.korosu。
  done も died も無く切れた（メモリ・時間・人）→ FAIL ではない。始めるのをやめて人へ返す（同じ命令で続く）。
出口：OUT/deguchi.jsonl・OUT/deguchi_<段>.json。測った値は出さない（道具の走りは、表が読むのを許した物だけ）。符号：0 済み、4 外れか止めた物が在る（P 統括へ）、5 続きが在る。"""
import sys, os, re, json, time, math, threading, argparse, calendar, concurrent.futures as cf; os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")      # 台本の親と照らしも 1 スレッド（走りは env.sh）
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dan980 as DN, dougu980 as DG, kumu980 as KU, kotei980 as KO
from dan980 import Tomeru, Kireta, Tometa, now, sha, git; DN.SHIRUSHI["P"] = "G7"
DOUGU = ["PS_l_24_1", "PL_l_24_1", "PS_h_24_1", "PL_h_24_1"]; STEPS = 64
DAN = {1: ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"], 2: [f"{k}_{d}_36_1" for d in "hl" for k in ("P0", "PS", "PL")] + [f"{k}_{d}_36_1" for d in "lh" for k in ("P0m", "PSm")]}; ZENBU = DAN[1] + DAN[2]
TANI = dict(PS_l=["PS_l_24_1", "PSe_l_24_1", "PS_l_36_1", "PSm_l_36_1"], PL_l=["PL_l_24_1", "PL_l_36_1"], PS_h=["PS_h_36_1", "PSm_h_36_1"], PL_h=["PL_h_36_1"])      # 外れた道具の走り -> 流さず返す物（5.1 節の表）
BYOU = {("24", 1): (5.5, .6), ("36", 1): (15.5, 2.), ("36", 100): (23., 3.)}; MOTO = {1: 64, 100: 256}; OWARI = ('"paused"',); H_DOUGU, GB = .45, {"24": 2, "36": 3}      # 1 歩の秒の見積もり（走り、門を 1 歩に均した分）。格子 36 は表の 5.4 節の 15.5、256 点（粘性比 100）はその 1.5 倍。鍵は（格子, 粘性比）、MOTO はこの秒の見積もりの点の数
def bairitsu(name): v = KO.KINDS[KO.parse(name)[0]][2]; q = KO.Kazu().bussei(name)["ten"]/MOTO[v]; return 1.5 if q == 4 else max(1, q)      # 点の数を増やした時の、見積もりの引き上げ。64 → 256 は 1.5 倍（8160212495 の上の側。格子 16 の M4 c の比で、ここの組では測っていない）。GB は引き上げない
def byou(name): a, b = BYOU[name.split("_")[2], KO.KINDS[KO.parse(name)[0]][2]]; q = bairitsu(name); return a*q, b*q
def hanji(o, name):
    """道具の走り 1 つの判じ：(流さない走り, 訳)。o = dougu980.g7 の戻り（か {"dame": 訳}）"""
    t = TANI[name[:4]]; w = []
    if o.get("yuugen_de_nai"): return t, "256 点の道具の走りで止まった（有限でない数）"
    if "dame" in o or not o.get("bit") or o.get("steps") != STEPS: return t, o.get("dame") or ("足しの有りと無しがビットで同じでない" if not o.get("bit") else "歩の数が 64 でない")
    if any(o["stop_koeta"].values()): return t, f"stop が lines を超えた歩が在る {o['stop_koeta']}（N 計算へ）"
    for n in ("24", "36"):
        if not o["hi_yure"][n] >= 1: w.append((n, f"格子 {n}：𝓔′(0) が丸めの揺れの条件に届かない（{o['hi_yure'][n]:.2g} 倍）"))
        if not o["hi_K"][n] >= 1: w.append((n, f"格子 {n}：ΣK_n が 𝓔′(0)/10000 を超える見込み（余り {o['hi_K'][n]:.2g} 倍）"))
    if not w: return [], ""
    return ([x for x in t if "_36_" in x] if all(n == "36" for n, _ in w) or not any("_24_" in x for x in t) else t), "・".join(x for _, x in w)
class G7(DN.Dan):
    SAKI = "P0_l_24_1"      # 段 1 で、済むまで次を始めない 1 本
    FAIL_DIED, TOMERU_KOROSU = ("G7",), True      # died・有限でない数は FAIL（4.1 節の行 2・4.2 節）→ 流れている物も止める（5.4 節の 2）。1 つの紙 = この台本の 14 本
    HY, TEN_ = "G7", "G7"      # hyou・hyou_han・hyou_64 の欄の名と、ten の欄の名
    HIYOU_SEN, OKIBA = DG.SEN_G7, True      # 費用の門の線（コア時間）と、出力の場所を見るか。W・Wh・B は None・False（それぞれの表に無い。OUT に試しの字を先に置く）
    @property
    def HYOU_(s): return KO.Kazu()["hyou_han." + s.HY].split(":", 1)      # 固定の表の版と道
    def kara(s): k = KO.Kazu().d; q = [".".join(q) for q in (("ten", s.TEN_), ("ten", "V"), ("hyou", s.HY), ("hyou_han", s.HY), ("hyou_64", s.HY)) if k.get(q) is None]; return "まだ効いていない。空の欄：" + "・".join(q) if q else f"まだ効いていない。hyou.{s.HY} に、前の 64 点の表の SHA-256 が入っている" if KO.mae_no_hyou(k, s.HY) else ""
    def __init__(s, o): s.kara_datta = not os.path.exists(o.out) or not os.listdir(o.out); super().__init__(o); s.DAN = ZENBU; s.nuki = {}; s.SUB, s.NANI = "hon", f"段 {o.dan}"
    def kami(s, name): return s.HY
    def matome_f(s): return f"{s.out}/deguchi_{s.o.dan}.json"
    def ima(s): k = KO.Kazu().d; return dict(hyou=k["hyou", s.HY], ten=k["ten", s.TEN_], ten_V=k["ten", "V"], commit=git("rev-parse", "HEAD").stdout.decode().strip())
    def furui(s):
        """この OUT から始めて・続けてよいか（m4980.py と同じ形）。だめな訳（空ならよい）"""
        f = s.out + "/hajime.json"
        if not os.path.exists(f): return "OUT が空でなく、始めの記録が無い（新しい置き場で始める）"
        h, k = json.load(open(f)), s.ima(); t = [x for x in k if h.get(x) != k[x]]
        if t: return "この OUT の始めと違う：" + "・".join(t)
        for n, d in [(n, f"{s.out}/hon/{n}") for n in ZENBU if os.path.exists(f"{s.out}/hon/{n}/deguchi.json")] + [(n, f"{s.out}/dougu/{n}/{w}/{n}") for n in DOUGU if os.path.exists(f"{s.out}/dougu/{n}/kekka.json") for w in ("ari", "nashi")]:
            try: h = KU.load(d)[0]
            except Exception: h = {}
            if (h.get("hyou"), h.get("ten")) != (k["hyou"], KO.Kazu().bussei(n)["ten"]) and not (h == {} and "/dougu/" in d): return f"済みの走り {os.path.relpath(d, s.out)} の頭（hyou・ten）が違うか、読めない"
        return ""
    def mae(s, first=False):
        k = KO.Kazu().d
        if s.kara(): raise Tomeru(s.kara())
        if not re.fullmatch("[0-9a-f]{40}", k["ten", "V"]) or git("cat-file", "-t", k["ten", "V"]).stdout.strip() != b"commit": raise Tomeru("ten.V が、手元の git に在る 40 桁の版でない（git fetch）")
        if not re.fullmatch(r"[0-9a-f]{40}:design/checks/\S+\.md", k["hyou_han", s.HY]): raise Tomeru(f"hyou_han.{s.HY} の形が「40 桁の版:design/checks/….md」でない")
        super().mae(); f = s.out + "/hajime.json"
        if s.OKIBA:
            w = s.furui()
            if w: raise Tomeru(w)
        if not os.path.exists(f): json.dump(dict(commit=s.commit, naru=s.o.naru, utc=now()), open(f, "w"))
        c = json.load(open(f))["commit"]
        if not s.o.shiken and git("diff", "--quiet", c, "HEAD", "--", *DN.KEISAN).returncode: raise Tomeru("計算に使うファイルが、道具の走りの時の commit と違う")
    # ---- 道具の走り
    def dougu(s, name):
        d = f"{s.out}/dougu/{name}"; f = d + "/kekka.json"; g = s.gumi(name); na = "道具 " + name
        if os.path.exists(f): s.na.sumi(na); return
        if s.wait: return
        try:
            s.mae()
            if os.path.exists(d): os.rename(d, f"{d}.tochuu{int(time.time())}")      # 途中で切れた物は、続けると歩の数が替わるので、よけて始めから
            r, t = s.run(name, round(H_DOUGU*bairitsu(name), 2), ["bash", s.dg, str(STEPS), d], na=na)
        except Tomeru as e: s.wait = str(e); s.write(nani="道具の走り", name=name, kekka="始めない", wake=s.wait); s.matsu(g, na); return
        A, B = (f"{d}/{w}/{name}" for w in ("ari", "nashi")); L = [DN.owari(x + "/log") for x in (A, B)]
        if all(any(w in l for w in OWARI) for l in L):
            try: o = DG.g7(A, B)
            except Exception as e: o = dict(dame="読めない：" + type(e).__name__ + ": " + str(e)[:200])
        elif any('"died"' in l for l in L): o = dict(dame="256 点の道具の走りで止まった（died）")
        else: s.wait = f"道具の走り {name} が終わらずに切れた（メモリ・時間・人か、環境の門。gamen.txt）"; s.write(nani="道具の走り", name=name, kekka="切れた", wake=s.wait); s.matsu(g, na, Kireta()); return
        json.dump(dict(name=name, commit=s.commit, **o), open(f, "w"), ensure_ascii=False, indent=1); s.shiraseru(g, [na]) if "died" in o.get("dame", "") else s.na.sumi(na)
    def gumi(s, name): return f"{s.HY} の道具の走り {name}"
    def yomu_dougu(s, kaku=False):
        C = {}
        for n in DOUGU:
            f = f"{s.out}/dougu/{n}/kekka.json"
            if not os.path.exists(f): s.wait = s.wait or f"道具の走り {n} がまだ"; continue
            o = json.load(open(f)); x, w = hanji(o, n); [s.nuki.setdefault(q, f"道具の走り {n}：{w}") for q in x]
            if "dame" not in o: C[n] = o.get("hiyou_14", math.nan)
            if kaku: s.write(nani="道具の走り", kekka="外れ" if x else "通る", wake=w and f"{w} → 流さず P 統括へ：{'・'.join(x)}", **o)
        if s.HIYOU_SEN is None or not C and s.wait: return
        n = max(C, key=lambda n: math.inf if math.isnan(C[n]) else C[n], default=None); w = "" if C and C[n] <= s.HIYOU_SEN else "費用の門：" + (f"14 本の引き直し {C[n]:.2f} コア時間が {s.HIYOU_SEN:.0f} 以下でない（一番大きい道具の走り {n}）" if C else "終わりまで流れた道具の走りが無く、1 歩の秒が無い")
        if w: s.stop[s.HY] = w
        if kaku: s.write(nani="費用の門", name=n, kekka="外れ" if w else "通る", wake=w, hiyou_14=C.get(n), sen=s.HIYOU_SEN, kigen_made_3hon=round(3*(calendar.timegm(time.strptime(DN.KIGEN, "%Y-%m-%dT%H:%M:%SZ")) - time.time())/3600, 1))      # 乙の U（3 本 x 期限までの時間）。残り全部 Z は手で足して投稿に並べる。門ではない
    # ---- 段
    YOBI = ("dumax_L", "dumax_H")
    def shirabe_(s, d, name):
        o = super().shirabe_(d, name)
        if o and o[0].startswith("途中で止まった"): return o
        r = KU.load(d)[1]; fin = lambda v: isinstance(v, (int, float)) and math.isfinite(v)
        if not all({"before_U", "after_U", "work_s_U", "work_e_U"} <= set(a.get("kn", {})) for a in r[1:]) or not all({"dumax_L", "dumax_H", "surf_U"} <= set(a) for a in r): o.append("欄が欠けた（U を引いた形）")
        if not all(fin(a.get("dumax_L", 0.)) and fin(a.get("dumax_H", 0.)) for a in r): o.append("有限でない数")
        return o
    def mit(s, name): a, b = byou(name); return a, b, KO.Kazu().bussei(name)["M"]
    def ippon(s, name):
        d = f"{s.out}/hon/{name}"; f = d + "/deguchi.json"; tail = lambda: s.tail(name)
        if os.path.exists(f): s.rec[name] = "済み"; s.na.sumi(name); return
        if name in s.nuki or s.stop or s.wait: return
        a, b, M = s.mit(name); gb = GB[name.split("_")[2]]; t, mon = now(), 0.
        try:
            if time.time() + 1.5*(a + b)*M > calendar.timegm(time.strptime(DN.KIGEN, "%Y-%m-%dT%H:%M:%SZ")): raise Tomeru(f"枠の終わり（{DN.KIGEN}）までに {name} が終わらない見込み")
            s.mae()
            if not any(w in tail() for w in ('"done"', '"died"')): s.run(name, round(1.5*a*M/3600, 2), ["bash", s.go, d, "run"], gb, na=name)
            if '"done"' in tail(): t1 = time.time(); s.run(name, round(1.5*b*M/3600, 2), ["bash", s.go, d, "gate"], gb); mon = (time.time() - t1)/3600
            elif '"died"' not in tail() and not (s.HY in s.FAIL_DIED and s.nama(d)): raise Kireta(f"{name} が終わらずに切れた（メモリ・時間・人か、環境の門。gamen.txt。FAIL ではない）")
            bad = s.shirabe(d, name)
        except Tomeru as e: s.wait = s.wait or str(e); s.write(nani=s.NANI, name=name, kekka="始めない・続きが在る", wake=str(e)); s.matsu(s.HY, name, e); return
        except Tometa:
            if '"died"' not in tail(): s.tometa(s.HY, name); return
            bad = s.shirabe(d, name)      # 止める前に、自分で止まっていた
        except Exception as e: bad = [type(e).__name__ + ": " + str(e)[:200]]
        if bad:
            w = f"{name}：" + "・".join(bad); s.rec[name] = "外れ"; s.write(nani=s.NANI, name=name, kekka="外れ", wake="・".join(bad), hajime=t)
            s.tomeru(s.HY, w, name, s.HY in s.FAIL_DIED and s.shinda(bad)); return
        h, r, e = KU.load(d); o = dict(name=name, hajime=t, owari=now(), steps=r[-1]["k"], core_h=max(e["cpu"], sum(q.get("step_cpu", 0.) for q in r))/3600, mon_h=mon, GB=e["peak_GB"], cells=r[-1]["cells"], log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"), commit=s.commit); json.dump(o, open(f, "w"), ensure_ascii=False, indent=1); s.rec[name] = "済み"; s.na.sumi(name); s.write(nani=s.NANI, kekka="済み", **o)
    def matome(s):
        N = ZENBU if s.o.dan == 0 else DAN[s.o.dan]; done = [json.load(open(f"{s.out}/hon/{n}/deguchi.json")) for n in N if s.rec.get(n) == "済み"]; rest = {n: s.nuki.get(n) or s.stop.get(s.HY) or s.wait or "まだ" for n in N if s.rec.get(n) not in ("済み", "外れ")}
        if s.o.dan == 0 and (s.nuki or s.stop): s.namae({s.HY: list(ZENBU if s.stop else s.nuki)}, s.NAMAE_F); s.shiraseru(hajimenai=s.mei)      # 道具の走りの外れで、始まらないと分かった本
        elif s.o.dan: s.shiraseru(hajimenai=rest)
        q = dict(utc=now(), dan=s.o.dan, naru=s.o.naru, kime=s.o.kime, commit=s.commit, hyou=KO.Kazu().d["hyou", s.HY], sumi=[x["name"] for x in done], hazure=[n for n in N if s.rec.get(n) == "外れ"], NOT_RUN=rest, kaesu=s.nuki, tometa=s.stop, matsu=s.wait, core_h_run=sum(x["core_h"] for x in done), core_h_mon=sum(x["mon_h"] for x in done)); json.dump(q, open(s.matome_f(), "w"), ensure_ascii=False, indent=1)
        print(f"済み {len(done)}・外れ {len(q['hazure'])}・流していない {len(rest)}", *(f"P 統括へ返す {n}：{w}" for n, w in s.nuki.items()), *(f"止めた：{w}" for w in s.stop.values()), *([f"待ち：{s.wait}"] if s.wait else []), sep="\n"); return 4 if s.stop or s.nuki else 5 if s.wait else 0
    def main(s):
        o = s.o
        if o.yotei:
            if o.dan == 0:
                for n in DOUGU: print(f"道具 {n}：bash 台帳 run {n} {round(H_DOUGU*bairitsu(n), 2)} 2 -- bash dougu980.sh {STEPS} OUT/dougu/{n}。見積もり {2*STEPS*byou(n)[0]/3600:.2f} コア時間")
            else:
                for n in DAN[o.dan]: a, b, M = s.mit(n); g = GB[n.split("_")[2]]; print(f"段 {o.dan} {n}：bash 台帳 run {n} {1.5*a*M/3600:.2f} {g} -- bash {os.path.basename(s.go)} OUT/hon/{n} run → gate → 機械の確かめ。見積もり {(a + b)*M/3600:.2f} コア時間")
            return 0
        s.NAMAE_F = f"namae_{o.dan}.jsonl"; s.namae({s.gumi(n): ["道具 " + n] for n in DOUGU} if o.dan == 0 else {s.HY: DAN[o.dan]}, s.NAMAE_F)
        if not s.kara() and s.OKIBA and s.kara_datta: json.dump(dict(s.ima(), naru=s.o.naru, utc=now()), open(s.out + "/hajime.json", "w"), ensure_ascii=False, indent=1)
        w = s.kara() or s.OKIBA and s.furui()
        if w: s.wait = w; s.shiraseru(hajimenai=s.mei); s.write(nani=s.NANI if o.dan else "道具の走り", kekka="始めない", wake=s.wait); return s.matome()
        if o.dan == 0:
            with cf.ThreadPoolExecutor(o.j) as P: list(P.map(s.dougu, DOUGU))
            s.yomu_dougu(True); return s.matome()
        s.yomu_dougu()
        if o.dan == 2 and not s.wait:
            q = json.load(open(s.out + "/deguchi_1.json")) if os.path.exists(s.out + "/deguchi_1.json") else None
            if not q or q["hazure"] or q["tometa"] or set(DAN[1]) - set(q["sumi"]) - set(s.nuki): s.wait = "段 1 が済んでいない（か、外れが在る）"
        w = threading.Event(); m = threading.Thread(target=s.mihari, args=(w, s.HY), daemon=True); m.start(); L = list(DAN[o.dan])
        if os.path.exists(f"{s.out}/TOMERU_{s.HY}"): s.stop[s.HY] = f"TOMERU_{s.HY} が在る"
        s.shiraseru(s.HY) if s.stop else s.shiraseru(hajimenai=s.mei if s.wait else [*s.nuki, *getattr(s, "mada", ())])
        [s.ippon(L.pop(L.index(n))) for n in s.mukashi(L)]
        if o.dan == 1 and s.SAKI in L: s.ippon(L.pop(L.index(s.SAKI)))
        with cf.ThreadPoolExecutor(o.j) as P: list(P.map(s.ippon, L))
        w.set(); m.join(); return s.matome()
def yobu(cls, hoka=lambda p: None):
    p = argparse.ArgumentParser(); p.add_argument("out"); p.add_argument("--ledger", required=True); p.add_argument("--naru", required=True, help="T 理論の「成る」の投稿の番号（記録に書く）"); p.add_argument("--dan", type=int, required=True, choices=(0, 1, 2), help="0 = 道具の走り"); p.add_argument("--kime", help="段 2：P 統括の決めの投稿の番号"); p.add_argument("-j", type=int, default=1, choices=(1, 2, 3)); p.add_argument("--yotei", action="store_true"); p.add_argument("--mihari", type=float, default=30.); p.add_argument("--go", default=HERE + "/go980.sh"); p.add_argument("--dougu", default=HERE + "/dougu980.sh"); p.add_argument("--shiken", action="store_true", help="偽の走りの試しだけ"); hoka(p); o = p.parse_args()
    if (o.go, o.dougu) != (HERE + "/go980.sh", HERE + "/dougu980.sh") and not o.shiken: sys.exit("--go・--dougu は試し（--shiken）だけ")
    if o.dan == 2 and not o.kime and not o.yotei: sys.exit("段 2 は、段 1 の読みの後の P 統括の決め（--kime 投稿の番号）が要る")
    sys.exit(cls(o).main())
if __name__ == "__main__": yobu(G7)
