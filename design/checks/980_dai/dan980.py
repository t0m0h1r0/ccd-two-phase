"""固定が効いた紙（G4 の S と、M4 の a〜c）の、道具の走りと段 1、段 2 を、台帳を通して順に流す。固定の表：980_LINES.md（f3e581bf）の 3.1・4 節。
段 2（格子 36 の 16 本。M4 d・G7・W は入らない）：python dan980.py OUT2 --dan 2 --dan1 段 1 の OUT --ledger 台帳の入口 [-j 本数] [--yotei | --yosou]。中身は下の Dan2。ここから後の字は段 1 の物。
python dan980.py OUT --ledger 台帳の入口 [-j 本数（1〜3）] [--yotei]
  --yotei：順・命令・見積もりを並べるだけ（流さない）。同じ命令をもう 1 度流すと、済んだ物を飛ばし、途中の走りは最後の歩の次から続ける。
流す前：木が commit どおり（980_dai と crest/step に替えた所が無い）、hyou.SM が固定の表の SHA-256 と同じ、段 1 の組の数がそろっている、使えるメモリが 16 GB 以上。
順：①道具の走り S2_l_24_1・MA_l_24_1（足しの無し 64 歩 ＋ 有り 64 歩）→ ②判じ → ③段 1（S0 2、M4 a・b 2、S1 2、S2 6。1 本ごとに 走り 320 歩 → B_N（S だけ）→ 門 → 機械の確かめ）。段 2 は流さない（段 1 の読みの後に P 統括が決める）。
止まる条件（線・歩・組は替えない。紙ごと：S か M4）：
  ビットで同じでない → その紙を流さない。費用 98.4 × 比 > 210 → 全部を流さない。M4 の ΣK_n（320 歩へ延ばす）> V/10000 → M4 を流さない。
  走りが途中で止まった・NaN・欄が欠けた → その紙の残りを始めない（流れている物は終わらせる）。台帳が断った・メモリが足りない・木が替わった → 何も新しく始めない（後で同じ命令で続ける）。
出口の記録：OUT/deguchi.jsonl（1 件 1 行）と OUT/deguchi.json（まとめ。NOT RUN の組と訳を含む）。段 1 の測った値は、画面にも出口の記録にも出さない（道具の走りの秒・ΣK_n・V だけ書く）。
符号：0 全部済み、4 どれかの紙を止めた（P 統括へ）、5 続きが在る（台帳・メモリ・木）。"""
import sys, os, json, math, time, hashlib, subprocess, threading, argparse, concurrent.futures as cf
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../../.."); sys.path.insert(0, HERE); import kotei980 as KO, kumu980 as KU
SHIRUSHI = {"S": "S", "M": "M4"}; kami = lambda n: SHIRUSHI[n[0]]; HYOU = ("f3e581bf41e6be8f880993bbf08a49eeed3b9954", "design/checks/980_LINES.md")
DOUGU = ["S2_l_24_1", "MA_l_24_1"]; DAN1 = ["S0_l_24_1", "S0_h_24_1", "MA_l_24_1", "MA_h_24_1", "S1_l_24_1", "S1_h_24_1"] + [f"S2_{d}_24_{p}" for p in "123" for d in "lh"]; STEPS = 64; H_DOUGU, H_HON, GB = .45, 1.1, 2      # 見積もり（980_hiyou.md の混んだ時の数。1 本は門を含む）
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest(); now = lambda: time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True)
class Tomeru(Exception): pass
class Dan:
    DAN, SUB, NANI = DAN1, "dan1", "段 1"; HY, HYOU_ = "SM", HYOU      # HY：kotei980.json の hyou の欄の名、HYOU_：固定の表の版と道（G7 は g7980.py が替える）
    def __init__(s, o):
        s.o, s.out, s.go, s.dg = o, os.path.abspath(o.out), o.go, o.dougu; s.stop, s.wait, s.lock, s.rec = {}, None, threading.Lock(), {}; os.makedirs(s.out, exist_ok=True); s.commit = None
    def write(s, **k):
        with s.lock:
            with open(s.out + "/deguchi.jsonl", "a") as f: f.write(json.dumps(dict(utc=now(), **k), ensure_ascii=False) + "\n")
        print(" ".join(str(k[q]) for q in ("nani", "name", "kekka", "wake") if k.get(q)), flush=True)
    def mae(s, first=False):
        """1 本ごとの始めの前。外れたら Tomeru"""
        if git("status", "--porcelain", "--", "design/checks/980_dai", "crest/step").stdout.strip() and not s.o.shiken: raise Tomeru("木に、commit していない替えが在る")
        c = git("rev-parse", "HEAD").stdout.decode().strip()
        if s.commit not in (None, c): raise Tomeru("木の commit が替わった")
        s.commit = c; k = KO.Kazu(); q = git("show", ":".join(s.HYOU_)).stdout
        if k.d["hyou", s.HY] != hashlib.sha256(q).hexdigest(): raise Tomeru(f"hyou.{s.HY} が、固定の表の SHA-256 と違う（か、表の版が手元に無い：git fetch）")
        bad = [n for n in s.DAN if k.karappo(n)]
        if bad: raise Tomeru("空の数が在る組：" + "・".join(bad))
        m = next(int(l.split()[1]) for l in open("/proc/meminfo") if l.startswith("MemAvailable"))/2**20
        if m < 16: raise Tomeru(f"使えるメモリが {m:.0f} GB（16 GB より少ない）")
    def ryou(s, name): return H_HON, .4, GB      # 台帳に取る量：走り、門、GB
    def run(s, name, h, cmd, gb=GB):
        """台帳を通して 1 つ。（符号, 出た字）"""
        p = subprocess.run(["bash", s.o.ledger, "run", name, str(h), str(gb), "--", *cmd], cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        with s.lock, open(s.out + "/gamen.txt", "a") as f: f.write(f"== {now()} {name} {os.path.basename(cmd[1])} {' '.join(cmd[3:])}\n{p.stdout}")
        if f"{name}: not started" in p.stdout: raise Tomeru("台帳が断った：" + p.stdout.splitlines()[0])
        return p.returncode, p.stdout
    # ---- 道具の走り
    def dougu(s, name):
        d = f"{s.out}/dougu/{name}"; f = d + "/kekka.json"; A, B = (f"{d}/{w}/{name}" for w in ("ari", "nashi"))
        if os.path.exists(f): return json.load(open(f))
        s.mae(); r, t = s.run(name, H_DOUGU, ["bash", s.dg, str(STEPS), d]); o = dict(name=name, bit="状態と記録：ビットで同じ" in t and r == 0)
        try:
            import dougu980 as DG; h, q, e = KU.load(A); o["steps"] = len(q) - 1; c = DG.hiyou(A, B); o.update(byou_ari=c["step_ari"], byou_nashi=c["step_nashi"], GB=c["peak_ari"], hi=(c["step_ari"] + .6)/6., hiyou_dan12=98.4*(c["step_ari"] + .6)/6., core_h=(c["cpu_ari"] + c["cpu_nashi"])/3600)
            if kami(name) == "M4": k = KO.Kazu().d; o.update(sumK_320=sum(KU.K(a, h["SGM"])[tuple(k["K", "shiki"])] for a in q[1:])*h["M"]/(len(q) - 1), V=KU.V(q, h))
        except Exception as e: o["dame"] = type(e).__name__ + ": " + str(e)[:200]
        os.makedirs(d, exist_ok=True); json.dump(o, open(f, "w"), ensure_ascii=False, indent=1); return o
    def hanji(s, D):
        """道具の走りの判じ：止める紙と訳"""
        for o in D:
            k = kami(o["name"]); n = o["name"]
            if not o["bit"] or o.get("steps") != STEPS or "dame" in o: s.stop[k] = f"道具の走り {n}：" + (o.get("dame") or ("足しの有りと無しがビットで同じでない" if not o["bit"] else "歩の数が足りない"))
            elif not o["hiyou_dan12"] <= 210: s.stop["S"] = s.stop["M4"] = f"費用の引き直しが 210 コア時間を超えた（{n}：{o['hiyou_dan12']:.0f}）"
            elif k == "M4" and not o["sumK_320"] <= o["V"]/1e4: s.stop[k] = "ΣK_n が V/10000 を超える見込み"
            s.write(nani="道具の走り", kekka="外れ" if k in s.stop else "通る", wake=s.stop.get(k), **o)
    # ---- 段 1
    YO, YO1 = ("E", "area", "u_rho", "umax_L", "umax_H", "mass_L", "mass_H", "kin_U", "surf_U"), ("E_step", "kn", "stop", "work", "dsurf", "q_mid", "q_end", "resid")
    def hoka(s, r):
        """有限でない数の在る、ほかの欄の名"""
        f = lambda v: any(map(f, v.values())) if isinstance(v, dict) else any(map(f, v)) if isinstance(v, list) else isinstance(v, float) and not math.isfinite(v); return sorted({k for a in r for k, v in a.items() if f(v)})
    def shirabe(s, d, name):
        """機械の確かめ（値は出さない）：歩を終えた、止まっていない、数が有限、欄がそろう。悪い所の一覧"""
        h, r, e = KU.load(d); o = []; L = open(d + "/log").read().splitlines(); need = {"dual_s", "dual_e", "work_s", "work_e", "L0", "L1", "mu", "dA", "n_pts", "n_curve"}
        if any('"died"' in l[:12] for l in L): return ["途中で止まった：" + json.loads(L[-1]).get("why", "")]
        if "done" not in e or r[-1]["k"] != h["M"] or len(r) != h["M"] + 1: o.append("予定の歩を終えていない")
        if h["hyou"] != KO.Kazu().d["hyou", s.HY] or h["name"] != name or not h["kn"]: o.append("head（固定の表・名・足し）")
        if not all(need <= set(a.get("kn", {})) and {"theta", "map", "solve", "curve"} <= set(a["stop"]) and "visc" in a["E_step"] for a in r[1:]): o.append("欄が欠けた")
        fin = lambda v: all(map(fin, v.values())) if isinstance(v, dict) else all(map(fin, v)) if isinstance(v, list) else not isinstance(v, float) or math.isfinite(v)
        if not all(all(k in a for k in s.YO) and fin({k: a[k] for k in s.YO}) for a in r) or not all(fin({k: a.get(k) for k in s.YO1}) for a in r[1:]): o.append("有限でない数")      # 線と床に使う欄だけ。ほかの比の欄は、速度 0 の始めなどで inf・nan になる（名を出口に書く）
        g = d + "/gate.jsonl"; K = [json.loads(l)["k"] for l in open(g)] if os.path.exists(g) else []
        if K != [1, *range(10, h["M"] + 1, 10)]: o.append("門の歩がそろっていない")
        if len([f for f in os.listdir(d) if f.startswith("s_") and f.endswith(".npz")]) != h["M"] + 1: o.append("状態のファイルの数")
        return o
    def ippon(s, name):
        k = kami(name); d = f"{s.out}/{s.SUB}/{name}"; f = d + "/deguchi.json"; H, Hm, gb = s.ryou(name)
        if os.path.exists(f): s.rec[name] = "済み"; return
        if k in s.stop or s.wait: return
        try:
            s.mae(); t, mon = now(), 0.; L = open(d + "/log").read().splitlines() if os.path.exists(d + "/log") else [""]
            if not any(w in L[-1][:12] for w in ('"done"', '"died"')): s.run(name, H, ["bash", s.go, d, "run"], gb)
            L = open(d + "/log").read().splitlines() if os.path.exists(d + "/log") else [""]
            if '"done"' in L[-1][:12]:
                if k == "S" and not os.path.exists(d + "/bn.json"): r, x = s.run(name, .02, ["bash", s.go, d, "bn"], gb); l = [q for q in x.splitlines() if q.startswith('{"name"')]; r == 0 and l and open(d + "/bn.json", "w").write(l[0] + "\n")
                t1 = time.time(); s.run(name, Hm, ["bash", s.go, d, "gate"], gb); mon = (time.time() - t1)/3600
            bad = s.shirabe(d, name) if os.path.exists(d + "/log") else ["始まらなかった"]
            if k == "S" and not bad and not os.path.exists(d + "/bn.json"): bad = ["B_N が出ない"]
        except Tomeru as e: s.wait = str(e); s.write(nani=s.NANI, name=name, kekka="始めない", wake=s.wait); return
        except Exception as e: bad = [type(e).__name__ + ": " + str(e)[:200]]
        if bad: s.stop.setdefault(k, f"{name}：" + "・".join(bad)); s.rec[name] = "外れ"; s.write(nani=s.NANI, name=name, kekka="外れ", wake="・".join(bad), hajime=t); return
        h, r, e = KU.load(d); o = dict(name=name, hajime=t, owari=now(), steps=r[-1]["k"], core_h=max(e["cpu"], sum(a.get("step_cpu", 0.) for a in r))/3600, mon_h=mon, GB=e["peak_GB"], cells=r[-1]["cells"], yuugen_de_nai_ran=s.hoka(r), log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"), commit=s.commit); json.dump(o, open(f, "w"), ensure_ascii=False, indent=1); s.rec[name] = "済み"; s.write(nani=s.NANI, kekka="済み", **o)
    def main(s):
        if s.o.yotei:
            for n in DOUGU: print(f"道具 {n}：bash 台帳 run {n} {H_DOUGU} {GB} -- bash dougu980.sh {STEPS} OUT/dougu/{n}")
            for n in DAN1: print(f"段 1 {n}：bash 台帳 run {n} {H_HON} {GB} -- bash go980.sh OUT/dan1/{n} run  → " + ("bn → " if kami(n) == "S" else "") + "gate → 機械の確かめ")
            print(f"見積もり（混んだ時の上）：{len(DOUGU)*H_DOUGU + len(DAN1)*H_HON:.1f} コア時間、同時 {s.o.j} 本・{s.o.j*GB} GB まで"); return 0
        try: s.mae(); s.hanji([s.dougu(n) for n in DOUGU])
        except Tomeru as e: s.wait = str(e); s.write(nani="道具の走り", kekka="始めない", wake=s.wait)
        if not s.wait:
            with cf.ThreadPoolExecutor(s.o.j) as P: list(P.map(s.ippon, s.DAN))
        return s.matome(.53, "段 2 は流さない：V 検証の読みと、P 統括の決めの後")
    def matome(s, hyoujun, tsugi, **more):
        rest = {n: s.stop.get(kami(n)) or s.wait for n in s.DAN if n not in s.rec}; done = [json.load(open(f"{s.out}/{s.SUB}/{n}/deguchi.json")) for n in s.DAN if s.rec.get(n) == "済み"]; c = sum(q["core_h"] for q in done)
        q = dict(utc=now(), commit=s.commit, hyou=KO.Kazu().d["hyou", s.HY], sumi=[q["name"] for q in done], hazure=[n for n in s.DAN if s.rec.get(n) == "外れ"], NOT_RUN=rest, tometa_kami=s.stop, matsu=s.wait, core_h_run=c, core_h_mon=sum(q.get("mon_h", 0.) for q in done), mitsumori_ni_taisuru_hi=c/(hyoujun*len(done)) if done and hyoujun else None, tsugi=tsugi, **more); json.dump(q, open(s.out + "/deguchi.json", "w"), ensure_ascii=False, indent=1)
        print(f"済み {len(done)}・外れ {len(q['hazure'])}・流していない {len(rest)}", *(f"止めた紙 {a}：{b}" for a, b in s.stop.items()), *([f"待ち：{s.wait}"] if s.wait else []), sep="\n"); return 4 if s.stop else 5 if s.wait or rest else 0
DAN2 = [f"MA_{d}_36_{p}" for p in "1" for d in "lh"] + ["S2_l_36_1", "S2_h_36_1"] + [f"MA_{d}_36_{p}" for p in "23" for d in "lh"] + ["MC_l_36_1", "MC_h_36_1", "S3_l_36_1", "S3_h_36_1"] + [f"S2_{d}_36_{p}" for p in "23" for d in "lh"]
MADO = ("2ce70ecf799ae91258b96ebecd49f52327789481", "design/checks/980_mado36.md", "4ea1eeadc8b2ce49cf9ae4ae1a75f0e0f8fdb273a292599ef6b8706a3c53ff04")      # S2 の格子 36 の窓（V 検証。上界 2.5e-12、線 約 1.5e-10）
KEISAN = ["crest/step"] + ["design/checks/980_dai/" + f for f in ("run980.py", "kn980.py", "kumu980.py", "mondai980.py", "nami980.py", "start145.py", "kotei980.py", "kotei980.json", "gate980.py", "bn980.py", "go980.sh")]      # 段 1・道具の走りと同じでなければならない物
KIGEN = "2027-01-05T15:00:00Z"      # 計算の枠の終わり（2027-01-06 00:00 JST）
BYOU = dict(S2=(9.8, 2.), MA=(20.8, 2.), S3=(20., 3.), MC=(31., 3.))      # 格子 36 の 1 歩の秒の見積もり（走り、門を 1 歩に均した分）。根拠は README
class Dan2(Dan):
    """段 2：固定の表 4 節の段 2 のうち、今流す 16 本（M4 a・b 6、c 2、S2 6、S3 2。格子 36、720 歩）。決め：P 統括 8142829513、S2 の窓：V 検証 8142848719。
    1 本ごとの始めの前（段 1 の物に足す分）：段 1 の OUT の出口の記録で、12 本が済み・外れと止めた紙が無い。道具の走り 2 つが通っている（ビットで同じ、費用 210 以下、M4 の ΣK_n が V/10000 以下。固定の表 3.1 節の 4〜6。段 2 の前にもう 1 度流す字は無い）。
      計算に使うファイル（KEISAN）が段 1 の commit と同じ。S2 の窓の紙が手元の git に在り、SHA-256 が同じ。段 1 ＋ 段 2 の見込みが 210 コア時間以下。枠の終わりまでに終わる見込み。
    止まる条件は段 1 と同じ（紙ごと）。足す物：見込みが 210 を超えた → 全部の新しい始めを止める（符号 4）。OUT2/TOMERU_S・OUT2/TOMERU_M4 というファイルを人が置く → その紙の新しい始めを止める（読みで FAIL が出た時。流れている物は PID で止める）。
    見込み ＝ 段 1 の実績 ＋ 済みの実績 ＋ 残り（この 16 本と、まだ流せない M4 d 2 本・G7 の 14 本）の見積もり × 実測の比（同じ形の走りの 1 歩の CPU 秒 ÷ 見積もり。無ければ 1。S3 は S2、MC・d・G7 は MA の比で代える）。
    段 1 の OUT からは deguchi.json と dougu/*/kekka.json だけを読む（測った値の記録は開かない）。段 2 の測った値も、画面にも出口にも出さない。--yosou：流れている物の歩・秒・GB と見込みだけを出す（何も流さない）。"""
    DAN, SUB, NANI = DAN2, "dan2", "段 2"
    def __init__(s, o): super().__init__(o); s.d1 = os.path.abspath(o.dan1); s.gb = 3
    def onaji(s, c): return git("diff", "--quiet", c or "-", "HEAD", "--", *KEISAN).returncode == 0      # 計算に使うファイルが、版 c と同じ
    def mit(s, name): a, b = BYOU[name[:2]]; return (a + b)*720/3600
    def ryou(s, name): a, b = BYOU[name[:2]]; return round(a*.3, 1), round(b*.3, 1), s.gb      # 見積もりの 1.5 倍
    def kiroku(s, name):
        """(歩, 1 歩の CPU 秒, GB)。測った値は取らない"""
        try: R = KU.load(f"{s.out}/{s.SUB}/{name}")[1][1:]
        except (OSError, ValueError, AssertionError): return 0, None, 0.      # 書いている途中の行に当たった時も
        return len(R), sum(a["step_cpu"] for a in R)/len(R) if R else None, max((a.get("rss_GB", 0.) for a in R), default=0.)
    def yosou(s):
        q = json.load(open(s.d1 + "/deguchi.json")); t = [json.load(open(f"{s.d1}/dougu/{n}/kekka.json")) for n in DOUGU]; c = q["core_h_run"] + 12*320*.6/3600 + sum(o["core_h"] for o in t); K = {n: s.kiroku(n) for n in s.DAN}; hi = {}
        for f in BYOU: v = [b/BYOU[f][0] for n, (k, b, g) in K.items() if n[:2] == f and b]; hi[f] = sum(v)/len(v) if v else None
        hi["S2"] = hi["S2"] or 1.; hi["MA"] = hi["MA"] or 1.; hi["S3"] = hi["S3"] or hi["S2"]; hi["MC"] = hi["MC"] or hi["MA"]
        for n in s.DAN:
            f = f"{s.out}/{s.SUB}/{n}/deguchi.json"
            if os.path.exists(f): o = json.load(open(f)); c += o["core_h"] + o["mon_h"]
            else: a, b = BYOU[n[:2]]; c += ((K[n][1] or a*hi[n[:2]]) + b)*.2
        nokori = hi["MA"]*(2*4.56*1.1 + 4*.8 + 6*4.56) + hi["MC"]*4*6.8; return dict(dan12=c + nokori, uchi_mada_nagasenai=nokori, hi=hi, GB=max(g for *_, g in K.values()), aruki={n: dict(ho=k, byou=b, GB=g) for n, (k, b, g) in K.items() if k})
    def mae(s, first=False):
        super().mae(); q = json.load(open(s.d1 + "/deguchi.json")); t = [json.load(open(f"{s.d1}/dougu/{n}/kekka.json")) for n in DOUGU]
        if sorted(q["sumi"]) != sorted(DAN1) or q["hazure"] or q["NOT_RUN"] or q["tometa_kami"] or q["hyou"] != KO.Kazu().d["hyou", "SM"]: raise Tomeru("段 1 の 12 本が、同じ固定の表で済んでいない")
        if not all(o["bit"] and o["hiyou_dan12"] <= 210 and "dame" not in o for o in t) or not t[1]["sumK_320"] <= t[1]["V"]/1e4: raise Tomeru("道具の走りが通っていない")
        if not s.o.shiken and not s.onaji(q["commit"]): raise Tomeru("計算に使うファイルが、段 1 の commit と違う（か、その commit が手元に無い）")
        if hashlib.sha256(git("show", ":".join(MADO[:2])).stdout).hexdigest() != MADO[2]: raise Tomeru("S2 の窓の紙が手元に無いか、違う：git fetch")
        y = s.yosou(); s.gb = max(3, math.ceil(1.2*y["GB"]))
        if y["dan12"] > 210:
            with s.lock: s.stop["S"] = s.stop["M4"] = f"段 1 ＋ 段 2 の見込みが 210 コア時間を超えた（{y['dan12']:.0f}）"
            raise Tomeru(s.stop["S"])
    def ippon(s, name):
        k = kami(name)
        if os.path.exists(f"{s.out}/TOMERU_{k}"): s.stop.setdefault(k, f"TOMERU_{k} が在る")
        if time.time() + 1.5*s.mit(name)*3600 > __import__("calendar").timegm(time.strptime(KIGEN, "%Y-%m-%dT%H:%M:%SZ")) and not os.path.exists(f"{s.out}/{s.SUB}/{name}/deguchi.json"): s.wait = s.wait or f"枠の終わり（{KIGEN}）までに {name} が終わらない見込み"
        super().ippon(name)
    def main(s):
        if s.o.yosou: print(json.dumps(s.yosou(), ensure_ascii=False, indent=1)); return 0
        if s.o.yotei:
            for n in s.DAN: a, b, g = s.ryou(n); print(f"段 2 {n}：bash 台帳 run {n} {a} {g} -- bash go980.sh OUT2/dan2/{n} run  → " + ("bn → " if kami(n) == "S" else "") + f"gate（{b} {g}） → 機械の確かめ。見積もり {s.mit(n):.1f} コア時間")
            t = sum(map(s.mit, s.DAN)); print(f"見積もり：{t:.0f} コア時間、同時 {s.o.j} 本で約 {t/s.o.j:.0f} 時間・{s.o.j*s.gb} GB まで。段 1 ＋ 段 2 の見込み {s.yosou()['dan12']:.0f}（線 210）"); return 0
        with cf.ThreadPoolExecutor(s.o.j) as P: list(P.map(s.ippon, s.DAN))
        y = s.yosou(); return s.matome(None, "段 3 は流さない：V 検証の読みと、P 統括の決めの後", dan12_mikomi=y["dan12"], mitsumori_no_hi=y["hi"])
if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("out"); p.add_argument("--ledger", required=True); p.add_argument("--dan", type=int, default=1, choices=(1, 2)); p.add_argument("--dan1"); p.add_argument("--yosou", action="store_true"); p.add_argument("-j", type=int, default=1, choices=(1, 2, 3)); p.add_argument("--yotei", action="store_true"); p.add_argument("--go", default=HERE + "/go980.sh"); p.add_argument("--dougu", default=HERE + "/dougu980.sh"); p.add_argument("--shiken", action="store_true", help="偽の走りの試しだけ"); o = p.parse_args()
    if (o.go, o.dougu) != (HERE + "/go980.sh", HERE + "/dougu980.sh") and not o.shiken: sys.exit("--go・--dougu は試し（--shiken）だけ")
    if (o.dan == 2) != bool(o.dan1) or (o.yosou and o.dan != 2): sys.exit("--dan 2 には --dan1（段 1 の OUT）が要る。--yosou は段 2 だけ")
    sys.exit((Dan2 if o.dan == 2 else Dan)(o).main())
