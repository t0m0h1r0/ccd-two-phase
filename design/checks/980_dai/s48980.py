"""固定の表 980_LINES.md（f3e581bf）の 4 節の段 3 のうち、G4 の S0 の格子 48 の 2 本（中が軽い滴・重い滴、位置 1、1 区間 64 点、時刻 1、1280 歩）を、台帳を通して流す。決め：P 統括 8162355167 の 1・8159983926 の 1。M4・段 4（S2）・段 5 は入らない。
  python s48980.py OUT --dan1 段 1 の OUT --dan2 段 2 の OUT --ledger 台帳の入口 --mita V 検証の「流してよい」の投稿の番号 [-j 1|2] [--yotei | --yosou]
  --yotei：順・量・見積もりだけ。--yosou：流れている物の歩の数・1 歩の秒・残りだけ（状態のファイルの名と時刻だけを見る。中は開かない）。同じ命令をもう 1 度流すと、済んだ物を飛ばし、途中の走りは最後の歩の次から続く。
1 本ごと：走り 1280 歩 → B_N → 門（129 歩）→ 機械の確かめ。1 つでも外れたら始めない物（1 本ごとの始めの前に見る）：
  dan980.Dan.mae の全部（木に commit していない替えが無い、commit が替わっていない、hyou.SM が表の SHA-256 と同じ、要る数がそろう、使えるメモリ 16 GB 以上）。計算に使うファイル（dan980.KEISAN）が、段 1・段 2 を流した版と 1 字も違わない。
  歩の数 1280・点の数 64。OUT は新しい（空の）置き場か、この台本が同じ commit で始めた物（ほかの置き場には何も書かずに終わる）。段 1・段 2 の出口の記録で S の 10 本・8 本が済み、S の外れ・止めが無い（M4 の止めは見ない）。S の道具の走り（格子 24）がビットで同じ（表の 3.1 節の 4。紙ごとに 1 度の字なので流し直さない）。枠の終わりまでに終わる見込み（残りの見積もりの 1.5 倍）。
  表の 3.1 節の 5（210）・6（M4 の ΣK_n）は段 1・2 と M4 の線で、4 節の 6（窓）は S2 だけの物なので、ここでは当てない。
止める（表の 4 節の 5。1 つの紙 = S）：
  途中で止まった（died）・有限でない数・欄が欠けた → 残りを始めない。S の止まった走りは INVALID で FAIL ではない（元の紙 90b9e078 の 0 節・2 節の語の表の行 1）ので、流れているもう 1 本は終わらせる。
  FAIL は、S では値を読んで初めて付く。読みで FAIL が出たら、人が OUT/TOMERU_S を置く → 新しく始めず、この台本が起こした、流れている走りも PID で止める（dan980.korosu。30 秒ごとの見張り）。
  done も died も無く切れた（メモリ・時間・人）・台帳が断った・木が替わった → 始めるのをやめて人へ返す（同じ命令で続く）。
  どれも、組・止まった本（止めた本を含む）・始まらない本・渡し先（P 統括）の 1 行を画面と OUT/namae.jsonl に出す（#1046 の tools/ops/run_names.py。状態は `run_names.py show OUT/namae.jsonl`）。
出口：OUT/deguchi.jsonl・OUT/deguchi.json。測った値は、画面にも出口にも出さない。符号：0 済み、4 止めた（P 統括へ）、5 続きが在る。"""
import sys, os, re, json, time, threading, argparse, calendar, resource; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dan980 as DN, kumu980 as KU, kotei980 as KO; from dan980 import Tomeru, now, git
HON = ["S0_l_48_1", "S0_h_48_1"]; M, TEN, STEPS = 1280, 64, 64
NAGASHITA = {"段 1": "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9", "段 2": "d9b645a3293e7c3847b9e080009188883f1d69bc"}      # S の格子 24・36 を流した版（出口の記録の commit）
BYOU = (23.7, 3.8)      # 1 歩の CPU 秒の見積もり（走り、門を 1 歩に均した分）。根拠は README
GB, KAGIRI = 5, 12      # 台帳に取る GB と、1 本ごとのメモリの上限（RLIMIT_AS、GB。2 本で 24）
class S48(DN.Dan):
    DAN, SUB, NANI = HON, "hon", "段 3 の S0"
    def __init__(s, o): s.atarashii = not os.path.exists(o.out) or set(os.listdir(o.out)) <= {"TOMERU_S"}; super().__init__(o); s.d1, s.d2 = os.path.abspath(o.dan1), os.path.abspath(o.dan2)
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
        for n, c in NAGASHITA.items():
            if git("diff", "--quiet", c, "HEAD", "--", *DN.KEISAN).returncode: raise Tomeru(f"計算に使うファイルが、{n} を流した版と違う（か、その版が手元に無い：git fetch）")
        for n in HON:
            b = KO.Kazu().bussei(n)
            if (b["M"], b["ten"]) != (M, TEN): raise Tomeru(f"{n} の歩の数か点の数が、{M}・{TEN} でない")
        w = s.mae_no_dan()
        if w: raise Tomeru(w)
        if json.load(open(s.out + "/hajime.json"))["commit"] != s.commit: raise Tomeru("この OUT を始めた時の commit と違う（新しい置き場で始めるか、その commit に戻す）")
    def shirabe(s, d, name):
        o = super().shirabe(d, name)
        if o and o[0].startswith("途中で止まった"): return o
        h = KU.load(d)[0]
        if (h.get("N"), h["M"], h.get("ten")) != (48, M, TEN): o.append("head（格子・歩の数・点の数）")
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
        if s.atarashii: json.dump(dict(commit=git("rev-parse", "HEAD").stdout.decode().strip(), mita=s.o.mita, utc=now()), open(f, "w"))
        elif not os.path.exists(f): print(f"始めない：OUT が空でなく、この台本の始めの記録が無い（ほかの走りの置き場。何も書いていない）。P 統括 へ 1 行：組 S｜止まった本 無し｜始まらない本 {'・'.join(HON)}"); return 5
        resource.setrlimit(resource.RLIMIT_AS, (KAGIRI << 30, resource.getrlimit(resource.RLIMIT_AS)[1]))      # 起こす走りの全部に、1 本ごとに効く
        s.namae({"S": HON}); s.stop.update({"S": "TOMERU_S が在る"} if os.path.exists(s.out + "/TOMERU_S") else {}); s.stop and s.shiraseru("S")
        w = threading.Event(); m = threading.Thread(target=s.mihari, args=(w, "S"), daemon=True); m.start(); s.nagasu(HON); w.set(); m.join()
        return s.matome(None, "段 4・段 5 は流さない：V 検証の読みと、P 統括の決めの後", mita=s.o.mita)
if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("out"); p.add_argument("--dan1", required=True); p.add_argument("--dan2", required=True); p.add_argument("--ledger", required=True); p.add_argument("--mita", help="V 検証の「流してよい」の投稿の番号（記録に書く）"); p.add_argument("-j", type=int, default=1, choices=(1, 2)); p.add_argument("--yotei", action="store_true"); p.add_argument("--yosou", action="store_true"); p.add_argument("--mihari", type=float, default=30.); p.add_argument("--go", default=HERE + "/go980.sh"); p.add_argument("--shiken", action="store_true", help="偽の走りの試しだけ"); o = p.parse_args(); o.dougu = None
    if o.go != HERE + "/go980.sh" and not o.shiken: sys.exit("--go は試し（--shiken）だけ")
    if not (o.yotei or o.yosou) and not re.fullmatch(r"\d{10}", o.mita or ""): sys.exit("--mita（V 検証の「流してよい」の投稿の番号）が要る")
    os.environ.setdefault("PYTHON", sys.executable); sys.exit(S48(o).main())
