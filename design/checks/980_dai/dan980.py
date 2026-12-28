"""固定が効いた紙（G4 の S と、M4 の a〜c）の、道具の走りと段 1 を、台帳を通して順に流す。固定の表：980_LINES.md（f3e581bf）の 3.1・4 節。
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
        s.commit = c; k = KO.Kazu(); q = git("show", ":".join(HYOU)).stdout
        if k.d["hyou", "SM"] != hashlib.sha256(q).hexdigest(): raise Tomeru("hyou.SM が、固定の表の SHA-256 と違う（か、表の版が手元に無い：git fetch）")
        bad = [n for n in DAN1 if k.karappo(n)]
        if bad: raise Tomeru("空の数が在る組：" + "・".join(bad))
        m = next(int(l.split()[1]) for l in open("/proc/meminfo") if l.startswith("MemAvailable"))/2**20
        if m < 16: raise Tomeru(f"使えるメモリが {m:.0f} GB（16 GB より少ない）")
    def run(s, name, h, cmd):
        """台帳を通して 1 つ。（符号, 出た字）"""
        p = subprocess.run(["bash", s.o.ledger, "run", name, str(h), str(GB), "--", *cmd], cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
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
        if h["hyou"] != KO.Kazu().d["hyou", "SM"] or h["name"] != name or not h["kn"]: o.append("head（固定の表・名・足し）")
        if not all(need <= set(a.get("kn", {})) and {"theta", "map", "solve", "curve"} <= set(a["stop"]) and "visc" in a["E_step"] for a in r[1:]): o.append("欄が欠けた")
        fin = lambda v: all(map(fin, v.values())) if isinstance(v, dict) else all(map(fin, v)) if isinstance(v, list) else not isinstance(v, float) or math.isfinite(v)
        if not all(all(k in a for k in s.YO) and fin({k: a[k] for k in s.YO}) for a in r) or not all(fin({k: a.get(k) for k in s.YO1}) for a in r[1:]): o.append("有限でない数")      # 線と床に使う欄だけ。ほかの比の欄は、速度 0 の始めなどで inf・nan になる（名を出口に書く）
        g = d + "/gate.jsonl"; K = [json.loads(l)["k"] for l in open(g)] if os.path.exists(g) else []
        if K != [1, *range(10, h["M"] + 1, 10)]: o.append("門の歩がそろっていない")
        if len([f for f in os.listdir(d) if f.startswith("s_") and f.endswith(".npz")]) != h["M"] + 1: o.append("状態のファイルの数")
        return o
    def ippon(s, name):
        k = kami(name); d = f"{s.out}/dan1/{name}"; f = d + "/deguchi.json"
        if os.path.exists(f): s.rec[name] = "済み"; return
        if k in s.stop or s.wait: return
        try:
            s.mae(); t = now(); L = open(d + "/log").read().splitlines() if os.path.exists(d + "/log") else [""]
            if not any(w in L[-1][:12] for w in ('"done"', '"died"')): s.run(name, H_HON, ["bash", s.go, d, "run"])
            L = open(d + "/log").read().splitlines() if os.path.exists(d + "/log") else [""]
            if '"done"' in L[-1][:12]:
                if k == "S" and not os.path.exists(d + "/bn.json"): r, x = s.run(name, .02, ["bash", s.go, d, "bn"]); l = [q for q in x.splitlines() if q.startswith('{"name"')]; r == 0 and l and open(d + "/bn.json", "w").write(l[0] + "\n")
                s.run(name, .4, ["bash", s.go, d, "gate"])
            bad = s.shirabe(d, name) if os.path.exists(d + "/log") else ["始まらなかった"]
            if k == "S" and not bad and not os.path.exists(d + "/bn.json"): bad = ["B_N が出ない"]
        except Tomeru as e: s.wait = str(e); s.write(nani="段 1", name=name, kekka="始めない", wake=s.wait); return
        except Exception as e: bad = [type(e).__name__ + ": " + str(e)[:200]]
        if bad: s.stop.setdefault(k, f"{name}：" + "・".join(bad)); s.rec[name] = "外れ"; s.write(nani="段 1", name=name, kekka="外れ", wake="・".join(bad), hajime=t); return
        h, r, e = KU.load(d); o = dict(name=name, hajime=t, owari=now(), steps=r[-1]["k"], core_h=e["cpu"]/3600, GB=e["peak_GB"], cells=r[-1]["cells"], yuugen_de_nai_ran=s.hoka(r), log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"), commit=s.commit); json.dump(o, open(f, "w"), ensure_ascii=False, indent=1); s.rec[name] = "済み"; s.write(nani="段 1", kekka="済み", **o)
    def main(s):
        if s.o.yotei:
            for n in DOUGU: print(f"道具 {n}：bash 台帳 run {n} {H_DOUGU} {GB} -- bash dougu980.sh {STEPS} OUT/dougu/{n}")
            for n in DAN1: print(f"段 1 {n}：bash 台帳 run {n} {H_HON} {GB} -- bash go980.sh OUT/dan1/{n} run  → " + ("bn → " if kami(n) == "S" else "") + "gate → 機械の確かめ")
            print(f"見積もり（混んだ時の上）：{len(DOUGU)*H_DOUGU + len(DAN1)*H_HON:.1f} コア時間、同時 {s.o.j} 本・{s.o.j*GB} GB まで"); return 0
        try: s.mae(); s.hanji([s.dougu(n) for n in DOUGU])
        except Tomeru as e: s.wait = str(e); s.write(nani="道具の走り", kekka="始めない", wake=s.wait)
        if not s.wait:
            with cf.ThreadPoolExecutor(s.o.j) as P: list(P.map(s.ippon, DAN1))
        rest = {n: s.stop.get(kami(n)) or s.wait for n in DAN1 if n not in s.rec}; done = [json.load(open(f"{s.out}/dan1/{n}/deguchi.json")) for n in DAN1 if s.rec.get(n) == "済み"]; c = sum(q["core_h"] for q in done)
        q = dict(utc=now(), commit=s.commit, hyou=KO.Kazu().d["hyou", "SM"], sumi=[q["name"] for q in done], hazure=[n for n in DAN1 if s.rec.get(n) == "外れ"], NOT_RUN=rest, tometa_kami=s.stop, matsu=s.wait, core_h_run=c, mitsumori_ni_taisuru_hi=c/(.53*len(done)) if done else None, tsugi="段 2 は流さない：V 検証の読みと、P 統括の決めの後"); json.dump(q, open(s.out + "/deguchi.json", "w"), ensure_ascii=False, indent=1)
        print(f"済み {len(done)}・外れ {len(q['hazure'])}・流していない {len(rest)}", *(f"止めた紙 {a}：{b}" for a, b in s.stop.items()), *([f"待ち：{s.wait}"] if s.wait else []), sep="\n"); return 4 if s.stop else 5 if s.wait or rest else 0
if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("out"); p.add_argument("--ledger", required=True); p.add_argument("-j", type=int, default=1, choices=(1, 2, 3)); p.add_argument("--yotei", action="store_true"); p.add_argument("--go", default=HERE + "/go980.sh"); p.add_argument("--dougu", default=HERE + "/dougu980.sh"); p.add_argument("--shiken", action="store_true", help="偽の走りの試しだけ"); o = p.parse_args()
    if (o.go, o.dougu) != (HERE + "/go980.sh", HERE + "/dougu980.sh") and not o.shiken: sys.exit("--go・--dougu は試し（--shiken）だけ")
    sys.exit(Dan(o).main())
