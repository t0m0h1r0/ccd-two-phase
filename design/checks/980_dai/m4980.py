"""M4 の a〜c の 12 本（格子 24 の 2、36 の 8、48 の 2）の流し直しを、台帳を通して順に流す。決め：P 統括 8160189086（組の全部を始めから）、8160486720（1 区間 256 点。8160299617 の字を直した版。8160598174 の 1 で訂正）、8160598174 の 2（費用の門 甲）。表の下書き：95128923 の design/checks/980_LINES_M4_256.md（固定ではない）。
  python m4980.py OUT --ledger 台帳の入口 --naru T 理論の「成る」の投稿 --kime その段を許す P 統括の投稿 --dan 0|1|2|3 [-j 本数] [--yotei]
  --dan 0：道具の走り MA_l_24_1（足しの無し 64 歩 ＋ 有り 64 歩）。1：格子 24。2：格子 36（前に止まった MA_h_36_2 が先頭）。3：格子 48。--yotei：順・命令・見積もりだけ（何も流さない）。
点の数は kotei980.json の ten.M4 の 1 か所。a〜c と 3 つの格子を通して同じ数。
まだ始まらない形（kotei980.json の欄が空なら、1 本も流さない）：
  ten.V：V 検証が、点の数の決め 8160486720 の字を見て「成る」とした紙の版（40 桁）。hyou.M4・hyou_han.M4：新しい固定の表の SHA-256 と、「40 桁の版:design/checks/….md」。前の表（hyou.SM）では M4 を流さない。
流す前（1 本ごと）：上の欄が埋まり、版が手元の git に在り、SHA-256 が表と同じ。木が commit どおり。計算に使うファイル・表・点の数が、この OUT の始めと同じ。OUT は新しい置き場（前の走りの状態・記録を使わない）。使えるメモリが 16 GB 以上。
段の間：前の段が全部済み・外れ無しで、--kime が前の段までの番号と違う時だけ進む（段ごとに P 統括の 1 行が要る）。
道具の走りの判じ（前の表 f3e581bf の 3.1 節の 4・6 の字）：足しの有りと無しがビットで同じ、ΣK_n（320 歩へ延ばす）≤ V/10000。費用の門 甲：12 本の見積もり 60 コア時間（8160212495 の ①、256 点）× 比 ≤ 96。比 ＝（足し有りの 1 歩の秒 ＋ 門の分 .6）÷ s₀（9.32 秒。下の S0。秒は経った時間）。外れたら 12 本の全部を流さず P 統括へ。乙（残りの全部）は判じない：引き直した 12 本の数（hiyou_12）を deguchi.jsonl に書くだけ。
止める（前の表の 4 節の 5。1 つの紙 = この 12 本。元の紙 90b9e078 の 0 節：M4 の止まった走りは FAIL）：
  died・有限でない数 → 残りを始めず、この台本が起こした、流れている走りも PID で止める（dan980.korosu）。欄が欠けた・門がそろわない → 新しく始めないだけ。OUT/TOMERU_M4 を人が置く（読みで FAIL）→ 流れている物も止める。
  done も died も無く切れた（時間・メモリ・人）→ FAIL ではない。始めるのをやめて人へ返す（同じ命令で続く）。
  どれも、組・止まった本（止めた本を含む）・始まらない本・渡し先（P 統括）の 1 行を画面と OUT/namae_<段>.jsonl に出す（#1046 の tools/ops/run_names.py。状態は `run_names.py show`）。値は出さない。
符号：0 済み、4 止めた（P 統括へ）、5 続きが在る。"""
import sys, os, re, json, math, time, threading, argparse, calendar; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dan980 as DN, kumu980 as KU, kotei980 as KO; from dan980 import Tomeru, Kireta, now, git
DOUGU = "MA_l_24_1"; STEPS = 64; DAN = {0: [], 1: ["MA_l_24_1", "MA_h_24_1"], 2: ["MA_h_36_2", "MA_l_36_1", "MA_h_36_1", "MA_l_36_2", "MA_l_36_3", "MA_h_36_3", "MC_l_36_1", "MC_h_36_1"], 3: ["MA_l_48_1", "MA_h_48_1"]}; ZENBU = DAN[1] + DAN[2] + DAN[3]
BYOU, KOMI, MC, HI0 = {"24": 6., "36": 15.5, "48": 40.5}, 1.2, 1.5, 1.5      # 1 歩の秒（門込み、64 点、空いた時。980_LINES_G7.md 5.4 節の 6・980_LINES_W.md 5.5 節）。道具の走りの後は、実測の比 × 混み 1.2。MC の 1.5 は手で置いた上の側（測っていない）。HI0：道具の走りの前の、256 点と 64 点の比の見積もり（G7 の見積もり 15.5 → 23 と同じ。実の走りは、道具の走りの実測の比だけを使う）
HIYOU, HIYOU_SEN = 60., 96.      # 8160212495 の ①（256 点の 12 本、コア時間）と、8160598174 の 2 の甲の線
S0 = 9.32                        # s₀：8160212495 の ① の 60 を出した時の、格子 24 の a の 1 歩の秒（門を含む）＝ 8.25 × 1.13。8.25 は 64 点の段 1 の MA_l_24_1・MA_h_24_1 の step_secs（経った時間。1 スレッドで step_cpu と同じ）の平均 8.615・7.896 の平均、1.13 は門の分
GB, MEM, H_DOUGU = {"24": 2, "36": 3, "48": 5}, {"24": 1., "36": 1.9, "48": 3.6}, .7
class M4(DN.Dan):
    HY, SUB = "M4", "hon"; DOUGU, DANS, ZENBU, NANI_ = DOUGU, DAN, ZENBU, "M4"      # HY：hyou・hyou_han の欄の名。m4d980.py（M4 の d）が、この行の欄と、下の V・hiyou・mon だけを替える
    HIYOU_KEY, TSUGI = "hiyou_12", "次の段は、V 検証の読みと、P 統括の 1 行（--kime）の後"
    def V(s, q, h): return KU.V(q, h)
    def hiyou(s, hi): return HIYOU*hi
    def mon(s, o): return () if o["hiyou_12"] <= HIYOU_SEN else (f"費用の門 甲：12 本の引き直し {o['hiyou_12']:.1f} コア時間が {HIYOU_SEN:.0f} を超える",)
    def __init__(s, o): s.f, s.kara_datta = "", not os.path.exists(o.out) or not os.listdir(o.out); super().__init__(o); s.DAN, s.NANI = s.DANS[o.dan] or [s.DOUGU], f"段 {o.dan}" if o.dan else "道具の走り"
    def chigau(s, d):
        """走りの頭の ten・hyou が、この表の物でない欄"""
        try: h = KU.load(d)[0]
        except Exception: return ["頭が読めない"]
        k = KO.Kazu().d; return [x for x, y in (("ten", k["ten", "M4"]), ("hyou", k["hyou", s.HY])) if h.get(x) != y]
    def furui(s):
        """この OUT から始めて・続けてよいか。だめな訳（空ならよい）"""
        k = KO.Kazu().d; f = s.out + "/hajime.json"
        if not os.path.exists(f): return "" if s.kara_datta else "OUT が空でなく、始めの記録が無い"
        h = json.load(open(f)); ima = dict(hyou=k["hyou", s.HY], ten=k["ten", "M4"], ten_V=k["ten", "V"], commit=git("rev-parse", "HEAD").stdout.decode().strip())
        t = [x for x in ima if h.get(x) != ima[x]]
        if t: return "この OUT の始めと違う：" + "・".join(t)
        d = [f"{s.out}/hon/{n}" for n in s.ZENBU if os.path.exists(f"{s.out}/hon/{n}/deguchi.json")]
        if os.path.exists(f"{s.out}/dougu/{s.DOUGU}/kekka.json"): d += [f"{s.out}/dougu/{s.DOUGU}/{w}/{s.DOUGU}" for w in ("ari", "nashi")]
        bad = [(os.path.relpath(x, s.out), s.chigau(x)) for x in d]
        return "・".join(f"済みの走り {x} の頭が違う（{'・'.join(c)}）" for x, c in bad if c)
    def matome_f(s): return f"{s.out}/deguchi_{s.o.dan}.json"
    @property
    def HYOU_(s): return KO.Kazu()["hyou_han." + s.HY].split(":", 1)
    def kara(s): k = KO.Kazu().d; q = [".".join(q) for q in (("ten", "M4"), ("ten", "V"), ("hyou", s.HY), ("hyou_han", s.HY)) if k[q] is None]; return "まだ効いていない。kotei980.json の空の欄：" + "・".join(q) if q else ""
    def mae(s, first=False):
        k = KO.Kazu().d
        if s.kara(): raise Tomeru(s.kara())
        if not re.fullmatch("[0-9a-f]{40}", k["ten", "V"]) or git("cat-file", "-t", k["ten", "V"]).stdout.strip() != b"commit": raise Tomeru("ten.V が、手元の git に在る 40 桁の版でない（git fetch）")
        if not re.fullmatch(r"[0-9a-f]{40}:design/checks/\S+\.md", k["hyou_han", s.HY]): raise Tomeru(f"hyou_han.{s.HY} の形が「40 桁の版:design/checks/….md」でない")
        super().mae(); f = s.out + "/hajime.json"
        w = s.furui()
        if w: raise Tomeru(w)
    def kekka(s): f = f"{s.out}/dougu/{s.DOUGU}/kekka.json"; return json.load(open(f)) if os.path.exists(f) else None
    def mit(s, name):
        """(走りの秒, 門の秒, 歩の数)。1 歩あたり"""
        q = s.kekka() or {}; g = name.split("_")[2]; t = BYOU[g]*KOMI*q.get("hi", HI0)*(MC if name[:2] == "MC" else 1.); return .9*t, .1*t, KO.Kazu().bussei(name)["M"]
    def ryou(s, name): a, b, M = s.mit(name); g = name.split("_")[2]; return round(1.5*a*M/3600, 2), round(1.5*b*M/3600, 2), max(GB[g], math.ceil(1.2*(s.kekka() or {}).get("GB", 0.)*MEM[g]))
    def dougu(s, name):
        d = f"{s.out}/dougu/{name}"; na = "道具 " + name; g = s.NANI_ + " の道具の走り"
        if s.kekka() and not s.f: "died" in s.kekka().get("dame", "") or s.na.sumi(na); return
        try:
            s.mae()
            if os.path.exists(d): os.rename(d, f"{d}.tochuu{int(time.time())}")      # 途中で切れた物はよけて、始めから
            r, t = s.run(name, H_DOUGU, ["bash", s.dg, str(STEPS), d], na=na); A, B = (f"{d}/{w}/{name}" for w in ("ari", "nashi")); L = [open(x + "/log").read().splitlines()[-1][:12] if os.path.exists(x + "/log") else "" for x in (A, B)]
            if any('"died"' in l for l in L): o = dict(dame="道具の走りが途中で止まった（died）")
            elif not all('"paused"' in l for l in L): raise Kireta(f"道具の走り {name} が終わらずに切れた（メモリ・時間・人か、環境の門。gamen.txt）")
            else:
                try:
                    import dougu980 as DG; h, q, e = KU.load(A); c = DG.hiyou(A, B); k = KO.Kazu(); o = dict(steps=len(q) - 1, bit=not DG.hazure(A, B), ten=h["ten"], byou_ari=c["step_ari"], byou_nashi=c["step_nashi"], GB=c["peak_ari"], hi=(c["step_ari"] + .6)/S0, core_h=(c["cpu_ari"] + c["cpu_nashi"])/3600, sumK_320=sum(KU.K(a, h["SGM"])[tuple(k["K.shiki"])] for a in q[1:])*h["M"]/(len(q) - 1), V=s.V(q, h)); o[s.HIYOU_KEY] = s.hiyou(o["hi"])
                except Exception as e: o = dict(dame="読めない：" + type(e).__name__ + ": " + str(e)[:200])
        except Tomeru as e: s.wait = str(e); s.write(nani="道具の走り", name=name, kekka="始めない・続きが在る", wake=s.wait); s.matsu(g, na, e); return
        json.dump(dict(name=name, commit=s.commit, **o), open(d + "/kekka.json", "w"), ensure_ascii=False, indent=1); s.shiraseru(g, [na]) if "died" in o.get("dame", "") else s.na.sumi(na)
    def hanji(s, o):
        """道具の走りの外れの訳（空なら通る）"""
        return o["dame"] if "dame" in o else "・".join(t for t, x in (("足しの有りと無しがビットで同じでない", not o["bit"]), (f"歩の数が {STEPS} でない", o["steps"] != STEPS), ("点の数が ten.M4 と違う", o["ten"] != KO.Kazu()["ten.M4"]), ("ΣK_n が V/10000 を超える見込み", not o["sumK_320"] <= o["V"]/1e4), *((t, True) for t in s.mon(o))) if x)
    def shirabe(s, d, name):
        o = super().shirabe(d, name)
        if not s.shinda(o):
            c = s.chigau(d)
            if c: o.append("head が固定の表・点の数と違う：" + "・".join(c))
        return o
    def ippon(s, name):
        if not s.f and os.path.exists(f"{s.out}/hon/{name}/deguchi.json"): s.rec[name] = "済み"; s.na.sumi(name); return
        if s.stop or s.wait: return
        a, b, M = s.mit(name)
        if time.time() + 1.5*(a + b)*M > calendar.timegm(time.strptime(DN.KIGEN, "%Y-%m-%dT%H:%M:%SZ")): s.wait = f"枠の終わり（{DN.KIGEN}）までに {name} が終わらない見込み"; s.write(nani=s.NANI, name=name, kekka="始めない", wake=s.wait); s.matsu("M4", name); return
        super().ippon(name)
    def mae_no_dan(s):
        """前の段の照らし。進めない訳"""
        o = s.o; q = s.kekka()
        if s.kara(): return s.kara()
        if not q: return "道具の走りがまだ"
        for n in range(1, o.dan):
            f = f"{s.out}/deguchi_{n}.json"; p = json.load(open(f)) if os.path.exists(f) else {}
            if p.get("sumi") != s.DANS[n] or p["hazure"] or p["tometa_kami"] or p["hyou"] != KO.Kazu().d["hyou", s.HY]: return f"段 {n} が、同じ表で、外れ無しに済んでいない"
            if p["kime"] == o.kime: return f"--kime が段 {n} と同じ番号（段ごとに P 統括の 1 行が要る）"
    def main(s):
        o = s.o
        if o.yotei:
            for n in s.DANS[o.dan] or [s.DOUGU]: h, m, g = s.ryou(n) if o.dan else (H_DOUGU, 0, GB["24"]); a, b, M = s.mit(n); print(f"{s.NANI} {n}：点 {KO.Kazu().bussei(n)['ten']}、bash 台帳 run {n} {h} {g} -- " + (f"bash go980.sh OUT/hon/{n} run → gate（{m} {g}） → 機械の確かめ。見積もり {(a + b)*M/3600:.1f} コア時間" if o.dan else f"bash dougu980.sh {STEPS} OUT/dougu/{n}。見積もり {2*STEPS*(a + b)/3600:.2f} コア時間"))
            return 0
        if not s.kara():
            f, k = s.out + "/hajime.json", KO.Kazu().d
            if s.kara_datta: json.dump(dict(hyou=k["hyou", s.HY], ten=k["ten", "M4"], ten_V=k["ten", "V"], commit=git("rev-parse", "HEAD").stdout.decode().strip(), naru=o.naru, utc=now()), open(f, "w"), ensure_ascii=False, indent=1)
            s.f = s.furui()
        f = f"namae_{o.dan}.jsonl"
        if o.dan == 0:
            s.namae({s.NANI_ + " の道具の走り": ["道具 " + s.DOUGU]}, f); s.dougu(s.DOUGU); q = None if s.f else s.kekka(); w = q and s.hanji(q)
            if q: s.write(nani="道具の走り", kekka="外れ" if w else "通る", wake=w, **q)
            if w: s.stop["M4"] = f"道具の走り {s.DOUGU}：{w}"; s.namae({"M4": s.ZENBU}, f); s.shiraseru("M4")
            json.dump(dict(utc=now(), dan=0, naru=o.naru, kime=o.kime, commit=s.commit, tometa_kami=s.stop, matsu=s.wait), open(s.matome_f(), "w"), ensure_ascii=False, indent=1); return 4 if s.stop else 5 if s.wait else 0
        s.namae({"M4": s.DANS[o.dan]}, f); w = s.f or s.mae_no_dan(); x = not s.f and s.kekka() and not s.kara() and s.hanji(s.kekka())
        if x: s.stop["M4"] = f"道具の走り {s.DOUGU}：{x}"
        elif os.path.exists(s.out + "/TOMERU_M4"): s.stop["M4"] = "TOMERU_M4 が在る"
        elif w: s.wait = w
        if s.stop: s.shiraseru("M4")
        elif s.wait: s.shiraseru(hajimenai=s.mei)
        owari = threading.Event(); m = threading.Thread(target=s.mihari, args=(owari, "M4"), daemon=True); m.start(); s.nagasu(s.DAN); owari.set(); m.join()
        return s.matome(None, s.TSUGI, dan=o.dan, naru=o.naru, kime=o.kime, ten=KO.Kazu().d["ten", "M4"])
def hajimari(cls):
    p = argparse.ArgumentParser(); p.add_argument("out"); p.add_argument("--ledger", required=True); p.add_argument("--dan", type=int, required=True, choices=tuple(cls.DANS)); p.add_argument("--naru"); p.add_argument("--kime"); p.add_argument("-j", type=int, default=1, choices=(1, 2, 3)); p.add_argument("--yotei", action="store_true"); p.add_argument("--mihari", type=float, default=30.); p.add_argument("--go", default=HERE + "/go980.sh"); p.add_argument("--dougu", default=HERE + "/dougu980.sh"); p.add_argument("--shiken", action="store_true", help="偽の走りの試しだけ"); o = p.parse_args()
    if (o.go, o.dougu) != (HERE + "/go980.sh", HERE + "/dougu980.sh") and not o.shiken: sys.exit("--go・--dougu は試し（--shiken）だけ")
    if not o.yotei and not all(re.fullmatch(r"\d{10}", v or "") for v in (o.naru, o.kime)): sys.exit("--naru（T 理論の「成る」）と --kime（この段を許す P 統括の 1 行）に、投稿の番号が要る")
    sys.exit(cls(o).main())
if __name__ == "__main__": hajimari(M4)
