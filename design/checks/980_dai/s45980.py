"""固定の表 980_LINES.md（f3e581bf）の 4 節の段 5（S2 の格子 60、6 本、時刻 .25、500 歩）を、台帳を通して流す。決め：P 統括 8200062800（終わりの時刻を表の字に合わせる kotei980.py の 1 式を、流す前に直した版。段 4 は版 518dbfa2 のまま流し、この版は受けない）。s48980.py の写し。
  python s45980.py OUT --dan 5 --dan1 段 1 の OUT --dan2 段 2 の OUT --ledger 台帳の入口 --mita 段の許しの投稿の番号 [-j 1〜6] [--yotei | --yosou]
  --yotei：順・量・見積もりだけ。--yosou：流れている物の歩の数・1 歩の秒・残りだけ。同じ命令をもう 1 度流すと、済んだ物を飛ばし、途中の走りは最後の歩の次から続く。OUT は段ごとに別。版の照らし：dan980.KEISAN のうち kotei980.py のほかは段 1・2 の版と 1 字も違わず、kotei980.py は中身の SHA-256 が KOTEI と同じ。始める前に 6 本の全部で T = .25・M = 500・T/M × 60² = 1.8。
流す前に人が見る物（この台本は見ない）：8200062800 の 3（V 検証の「中」、数の照らし terashi_s5.py、道具の走り S2_l_24_1 のビットの照らし、段 3・段 4 の読みの後の P 統括の 1 行）、表の 4 節の 6（格子 60 の S2 の窓の見積もりの commit と、入る見込み）、段 3 の S0 の格子 48 の結果。
秒の見積もり BYOU の走りの分は段ごと（段 5 は 1 歩 88.5 秒。根拠は #980 の投稿 8191297674 の引き直しの上の側。仮定で、実ではない）。門の分 3.8 秒と台帳の GB は s48980.py の S0 の格子 48 の数のまま（メモリは S2 の格子 60 で未確認）。
ほかの条件と止め方は s48980.py の頭の字と同じ（紙 = S）。出口：OUT/deguchi.jsonl・OUT/deguchi.json。測った値は、画面にも出口にも出さない。符号：0 済み、4 止めた（P 統括へ）、5 続きが在る。"""
import sys, os, re, json, time, threading, argparse, calendar, resource; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dan980 as DN, kumu980 as KU, kotei980 as KO; from dan980 import Tomeru, now, git
DANS = {4: ([f"S2_{d}_48_{p}" for p in "123" for d in "lh"], 48, 1280), 5: ([f"S2_{d}_60_{p}_500" for p in "123" for d in "lh"], 60, 500)}      # 段 -> (走りの名, 格子, 歩の数)。60 の名の 5 つ目は歩の数（時刻 .25）
TEN, STEPS = 64, 64      # HON・N・M は、下の --dan で DANS から入る
NAGASHITA = {"段 1": "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9", "段 2": "d9b645a3293e7c3847b9e080009188883f1d69bc"}      # S の格子 24・36 を流した版（出口の記録の commit）
KOTEI, KOTEI_SHA = "design/checks/980_dai/kotei980.py", "c1ab1ddbd1457ee54177a1cabbec627b2abc9e707e6b9809b78077152f211720"      # 段 5 だけ替えた数の読み手と、その中身の SHA-256（8200062800 の 2）
BYOUS = {4: (51., 3.8), 5: (88.5, 3.8)}      # 段 -> 1 歩の CPU 秒の見積もり（走り、門を 1 歩に均した分）。走りの根拠は 8191297674、門は README。BYOU は下の --dan で入る
GB, KAGIRI = 5, 12      # 台帳に取る GB と、1 本ごとのメモリの上限（RLIMIT_AS、GB。2 本で 24）
class S48(DN.Dan):
    SUB = "hon"
    def __init__(s, o): s.atarashii = not os.path.exists(o.out) or set(os.listdir(o.out)) <= {"TOMERU_S"}; super().__init__(o); s.DAN, s.NANI = HON, f"段 {o.dan} の S2"; s.d1, s.d2 = os.path.abspath(o.dan1), os.path.abspath(o.dan2)
    def nokori(s, name):
        """残りの歩（状態のファイルの名だけから）"""
        d = f"{s.out}/{s.SUB}/{name}"; return M - max([int(q[0]) for q in (re.findall(r"^s_(\d+)\.npz$", f) for f in (os.listdir(d) if os.path.isdir(d) else ())) if q], default=0)
    def ryou(s, name): a, b = BYOU; return round(max(.5, 1.5*a*s.nokori(name)/3600), 1), round(1.5*b*M/3600, 1), GB      # 走り、門、GB。見積もりの 1.5 倍
    def mae_no_dan(s):
        """段 1・段 2 の出口の照らし（S だけ）。進めない訳"""
        for d, n, L in ((s.d1, "段 1", [x for x in DN.DAN1 if x[0] == "S"]), (s.d2, "段 2", [x for x in DN.DAN2 if x[0] == "S"])):
            f = d + "/deguchi.json"; q = json.load(open(f)) if os.path.exists(f) else None
            if not q or set(L) - set(q["sumi"]) or any(x[0] == "S" for x in q["hazure"]) or "S" in q["tometa_kami"] or q["hyou"] != KO.Kazu().d["hyou", "SM"] or q["commit"] != NAGASHITA[n]: return f"{n} の S の {len(L)} 本が、同じ固定の表・決まった版で、外れ無しに済んでいない"
        f = f"{s.d1}/dougu/S2_l_24_1/kekka.json"; q = json.load(open(f)) if os.path.exists(f) else {}
        if not q.get("bit") or q.get("steps") != STEPS or "dame" in q: return "S の道具の走りが通っていない"
    def mae(s, first=False):
        super().mae()
        if DN.sha(os.path.join(HERE, "kotei980.py")) != KOTEI_SHA: raise Tomeru("kotei980.py の中身の SHA-256 が、この版で名指した物と違う")
        for n, c in NAGASHITA.items():
            if git("diff", "--quiet", c, "HEAD", "--", *[f for f in DN.KEISAN if f != KOTEI]).returncode: raise Tomeru(f"計算に使うファイル（kotei980.py のほか）が、{n} を流した版と違う（か、その版が手元に無い：git fetch）")
        for n in HON:
            b = KO.Kazu().bussei(n)
            if (b["M"], b["ten"]) != (M, TEN): raise Tomeru(f"{n} の歩の数か点の数が、{M}・{TEN} でない")
            if abs(b["T"] - .25) > 1e-12 or b["M"] != 500 or abs(b["T"]/b["M"]*60**2 - 1.8) > 1e-12: raise Tomeru(f"{n} の終わりの時刻が、表の字（T = .25・M = 500・T/M × 60² = 1.8）と違う")
        w = s.mae_no_dan()
        if w: raise Tomeru(w)
        if json.load(open(s.out + "/hajime.json"))["commit"] != s.commit: raise Tomeru("この OUT を始めた時の commit と違う（新しい置き場で始めるか、その commit に戻す）")
    def shirabe(s, d, name):
        o = super().shirabe(d, name)
        if o and o[0].startswith("途中で止まった"): return o
        h = KU.load(d)[0]
        if (h.get("N"), h["M"], h.get("ten")) != (N, M, TEN): o.append("head（格子・歩の数・点の数）")
        return o
    def ippon(s, name):
        k = DN.kami(name); d = f"{s.out}/{s.SUB}/{name}"
        if not (os.path.exists(d + "/deguchi.json") or k in s.stop or s.wait) and time.time() + 1.5*(BYOU[0]*s.nokori(name) + BYOU[1]*M) > calendar.timegm(time.strptime(DN.KIGEN, "%Y-%m-%dT%H:%M:%SZ")):
            s.wait = f"枠の終わり（{DN.KIGEN}）までに {name} が終わらない見込み"; s.write(nani=s.NANI, name=name, kekka="始めない", wake=s.wait); s.matsu(k, name); return
        super().ippon(name)
    def yosou(s):
        o = {}
        for n in HON:
            d = f"{s.out}/{s.SUB}/{n}"; k = M - s.nokori(n); f = lambda i: os.path.getmtime(f"{d}/s_{i:03d}.npz")
            if os.path.exists(d + "/deguchi.json"): o[n] = "済み"
            elif not k: o[n] = "まだ"
            else: b = (f(k) - f(max(0, k - 20)))/min(k, 20); o[n] = dict(ho=k, byou_saigo_20=round(b, 1), nokori_jikan_mon_nuki=round(b*(M - k)/3600, 1))      # 経った時間（続きから流した所をまたぐと長く出る）
        return o
    def main(s):
        if s.o.yosou: print(json.dumps(s.yosou(), ensure_ascii=False, indent=1)); return 0
        if s.o.yotei:
            for n in HON: a, b, g = s.ryou(n); print(f"{s.NANI} {n}：bash 台帳 run {n} {a} {g} -- bash go980.sh OUT/{s.SUB}/{n} run（残り {s.nokori(n)} 歩） → bn（0.02 {g}） → gate（{b} {g}） → 機械の確かめ。見積もり {(BYOU[0]*s.nokori(n) + BYOU[1]*M)/3600:.1f} コア時間")
            print(f"同時 {s.o.j} 本・{s.o.j*GB} GB まで。1 本ごとの上限 {KAGIRI} GB"); return 0
        f = s.out + "/hajime.json"
        if s.atarashii: json.dump(dict(commit=git("rev-parse", "HEAD").stdout.decode().strip(), mita=s.o.mita, dan=s.o.dan, utc=now()), open(f, "w"))
        elif not os.path.exists(f) or json.load(open(f)).get("dan") != s.o.dan: print(f"始めない：OUT が空でなく、この台本の同じ段の始めの記録が無い（ほかの走りか、ほかの段の置き場。何も書いていない）。P 統括 へ 1 行：組 S｜止まった本 無し｜始まらない本 {'・'.join(HON)}"); return 5
        resource.setrlimit(resource.RLIMIT_AS, (KAGIRI << 30, resource.getrlimit(resource.RLIMIT_AS)[1]))      # 起こす走りの全部に、1 本ごとに効く
        s.namae({"S": HON}); s.stop.update({"S": "TOMERU_S が在る"} if os.path.exists(s.out + "/TOMERU_S") else {}); s.stop and s.shiraseru("S")
        w = threading.Event(); m = threading.Thread(target=s.mihari, args=(w, "S"), daemon=True); m.start(); s.nagasu(HON); w.set(); m.join()
        return s.matome(None, "次の段は流さない：V 検証の読みと、P 統括の決めの後", mita=s.o.mita)
if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("out"); p.add_argument("--dan", type=int, required=True, choices=(5,)); p.add_argument("--dan1", required=True); p.add_argument("--dan2", required=True); p.add_argument("--ledger", required=True); p.add_argument("--mita", help="段の許しの投稿の番号（記録に書く）"); p.add_argument("-j", type=int, default=1, choices=(1, 2, 3, 4, 5, 6)); p.add_argument("--yotei", action="store_true"); p.add_argument("--yosou", action="store_true"); p.add_argument("--mihari", type=float, default=30.); p.add_argument("--go", default=HERE + "/go980.sh"); p.add_argument("--shiken", action="store_true", help="偽の走りの試しだけ"); o = p.parse_args(); o.dougu = None; HON, N, M = DANS[o.dan]; BYOU = BYOUS[o.dan]
    if o.go != HERE + "/go980.sh" and not o.shiken: sys.exit("--go は試し（--shiken）だけ")
    if not (o.yotei or o.yosou) and not re.fullmatch(r"\d{10}", o.mita or ""): sys.exit("--mita（段の許しの投稿の番号）が要る")
    os.environ.setdefault("PYTHON", sys.executable); sys.exit(S48(o).main())
