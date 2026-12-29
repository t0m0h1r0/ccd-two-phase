"""W・B・G7 の 256 点の欄の試し：効く前は始まらない事と、環境の門の記録。写しの木だけ（utsusu980）で、偽の台帳は呼ばれた事を書いて断る。方式の 1 歩は流れない。python tameshi_ten980.py 空の置き場"""
import sys, os, json, subprocess; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); __import__("utsusu980").nagasu(__file__, sys.argv[1]); T = os.path.abspath(sys.argv[1]); BAD = []; NO = [0]; os.makedirs(T, exist_ok=True); __import__("ops980").oku(T)
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, "" if ok else more, flush=True); ok or BAD.append(n)
assert os.path.exists(HERE + "/../../../UTSUSHI"); F, FW = HERE + "/kotei980.json", HERE + "/kotei_wb980.json"; J, JW = json.load(open(F)), json.load(open(FW)); HAN = __import__("utsusu980").HAN; MAE = {**J["hyou_64"], **JW["hyou_64"]}      # 前の 64 点の表：版と道、SHA-256
open(T + "/daicho.sh", "w").write(f'echo "$@" >> {T}/yobareta; echo "$2: NO (nise)"; echo "$2: not started"; exit 1\n'); env = dict(os.environ, PYTHON=sys.executable)
def suuji(**k):
    j, w = json.loads(json.dumps([J, JW]))
    for n, v in k.items(): a, b = n.split("__"); (j if b in j.get(a, {}) else w)[a][b]["v"] = v
    [json.dump(x, open(f, "w"), ensure_ascii=False, indent=1) for x, f in ((j, F), (w, FW))]
def mae(kumi, han=False): return {"hyou__" + kumi: MAE[kumi]["v"], **({"hyou_han__" + kumi: HAN[kumi]} if han else {})}      # 前の表を入れる（han：版と道も）
K = dict(G7=(["g7980.py"], "G7", 4, 4), W=(["w980.py"], "W", 1, 2), Wh=(["wb_dan980.py", "Wh"], "W", 1, 4), B=(["wb_dan980.py", "B"], "B", 2, 2)); i = 0
def go(kumi, dan):
    global i; i += 1; c = K[kumi][0]; d = f"{T}/o{i}"; r = subprocess.run([sys.executable, "-B", HERE + "/" + c[0], *c[1:], d, "--ledger", T + "/daicho.sh", "--naru", "1", "--kime", "2", "--dan", str(dan), "--shiken"], env=env, capture_output=True, text=True); f = f"{d}/deguchi_{dan}.json"; return r, json.load(open(f)) if os.path.exists(f) else {}
for kumi, (_, t, n0, n1) in K.items():
    w = []
    for k, s in (({"ten__V": None, "hyou_han__" + kumi: None}, f"空の欄：ten.V・hyou_han.{kumi}"), ({"ten__V": None}, "空の欄：ten.V"), ({"hyou_han__" + kumi: None}, f"空の欄：hyou_han.{kumi}"), ({"ten__" + t: None}, f"空の欄：ten.{t}"), ({"hyou__" + kumi: None}, f"空の欄：hyou.{kumi}"), ({"ten__V": None, "hyou__" + kumi: None, "hyou_han__" + kumi: None}, f"空の欄：ten.V・hyou.{kumi}・hyou_han.{kumi}"), ({"hyou_64__" + kumi: None}, f"空の欄：hyou_64.{kumi}"), (mae(kumi), f"hyou.{kumi} に、前の 64 点の表"), (mae(kumi, True), f"hyou.{kumi} に、前の 64 点の表")):
        suuji(**k)
        for dan, n in ((0, n0), (1, n1)): r, q = go(kumi, dan); L = [l for l in r.stdout.splitlines() if "へ 1 行" in l]; na = sum(len(l.split("始まらない本 ")[1].split("・")) for l in L); r.returncode == 5 and s in (q.get("matsu") or "") and na == n and not q["sumi"] or w.append(f"{s} 段 {dan}：符号 {r.returncode}、名 {na}、{q.get('matsu')} {r.stderr[-300:]}")
    row(f"{kumi}：ten.V・hyou・hyou_han・ten・hyou_64 のどれが空でも、hyou に前の 64 点の表の SHA-256 が入っていても（版と道も前の物でも）、道具の走りも段 1 も始まらず、始まらない本の名が全部出る", not w and not os.path.exists(T + "/yobareta"), str(w[:2]))
def ima():
    """この版のままの数の紙（写しの木の始めの commit の字）"""
    R = os.path.normpath(HERE + "/../../.."); c = J["ten"]["V"]["v"]; [open(f, "wb").write(subprocess.run(["git", "-C", R, "show", f"{c}:design/checks/980_dai/{os.path.basename(f)}"], capture_output=True, check=True).stdout) for f in (F, FW)]
ima(); w = [(k, d, r.returncode, q.get("matsu")) for k in K for d in (0, 1) for r, q in [go(k, d)] if r.returncode != 5 or f"空の欄：ten.V・hyou.{k}・hyou_han.{k}" not in (q.get("matsu") or "")]; row("この版のままの数の紙：4 つの組とも、ten.V・hyou・hyou_han が空で、1 本も始まらない", not w and not os.path.exists(T + "/yobareta"), str(w))
suuji(ten__V="1"*40); r, q = go("G7", 0); suuji(hyou_han__G7="1d153bfa:design/checks/980_LINES_G7.md"); r1, q1 = go("G7", 0); suuji(hyou_han__G7=J["hyou_han"]["W"]["v"]); r2, q2 = go("G7", 0); suuji(); row("外れる例：V の版が手元に無い・表の版の形が違う・表の SHA-256 が違う → 始まらない", [x.returncode for x in (r, r1, r2)] == [5]*3 and "ten.V が" in q["matsu"] and "形が" in q1["matsu"] and "SHA-256 と違う" in q2["matsu"] and not os.path.exists(T + "/yobareta"), f"{q.get('matsu')} {q1.get('matsu')} {q2.get('matsu')}")
r, q = go("G7", 0); row("対照：全部の欄が埋まれば、台帳まで届く（偽の台帳が断る）", r.returncode == 5 and os.path.exists(T + "/yobareta") and "台帳" in q["matsu"], str(q.get("matsu")) + r.stderr[-300:])
# ---- 1 本ずつの口と、環境の門
os.rename(HERE + "/wb980.py", HERE + "/wb980_moto.py"); open(HERE + "/wb980.py", "w").write('import sys, os, runpy\nif "--env" in sys.argv: runpy.run_path(os.path.dirname(os.path.abspath(__file__)) + "/wb980_moto.py", run_name="__main__")\nelse: print("nise")\n'); open(HERE + "/run980.py", "w").write('print("nise")\n')
def mon(n):
    sh = "gowb980.sh" if n[:3] == "W_h" or n[0] == "B" else "go980.sh"; d = f"{T}/m/{n}"; os.makedirs(T + "/m", exist_ok=True); [os.remove(f"{T}/m/{x}") for x in os.listdir(T + "/m")]; r = subprocess.run(["bash", f"{HERE}/{sh}", d, "run"], env=env, capture_output=True, text=True); f = [x for x in os.listdir(T + "/m") if x.endswith(".env.json")]
    if r.returncode or not f: return r.returncode, (r.stdout + r.stderr)[-200:]
    k = json.load(open(f"{T}/m/{f[0]}")); return 0, int(float(k["case"]["NTH"])), int(float(k["values"]["NTH"])), r.stdout.strip()
import g7980, w980; G = ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"] + [f"{k}_{d}_36_1" for d in "hl" for k in ("P0", "PS", "PL", "P0m", "PSm") if k[:2] != "PL" or k == "PL"]; W = ["W_l_24_1", "W_l_36_1"] + [f"W_{d}_48_{p}{s}" for d in "lh" for p in "123" for s in ("_60", "_120", "_240", "")]; B = ["B_l_24_1", "B_h_24_1", "B_l_48_1", "B_h_48_1", "W_h_24_1"]
nc = lambda n: 2*int(n.split("_")[2])//3; o = {n: mon(n) for n in G + W + B}; w = {n: v for n, v in o.items() if v != (0, 256*nc(n), 256*nc(n), "nise")}; row(f"G7 の 14 本・W の 14 本・Wh の 12 本・B と道具の走り、合わせて {len(o)} 本：門を通り、記録に NTH が名指しで 256·NC と残る", len(G) == 14 and len(W) == 26 and not w, str(dict(list(w.items())[:3])))
o = {n: mon(n) for n in ("S0_l_24_1", "S2_h_36_3", "MA_l_24_1", "S3_l_36_1", "MC_l_36_1")}; row("S0〜S2 は 64、S3 は 256 のまま（この枝の M4 a・b は前の 64 のまま。M4 の直しは枝 n/980-m4）", [v[1]//nc(n) for n, v in o.items()] == [64, 64, 64, 256, 256], str(o))
suuji(ten__V=None); o = {n: mon(n) for n in ("PS_l_24_1", "PSm_l_36_1", "W_l_24_1", "W_h_24_1", "B_l_24_1", "S0_l_24_1")}; suuji(); row("外れる例：ten.V が空なら、1 本ずつの口も始まらない（S は始まる）", [v[0] for v in o.values()] == [3, 3, 3, 3, 3, 0], str(o))
w = []
for f in (lambda: suuji(**{"hyou__" + k: None for k in HAN}), lambda: suuji(**{a: b for k in HAN for a, b in mae(k, True).items()}), ima): f(); o = {n: mon(n)[0] for n in ("PS_l_24_1", "PSm_l_36_1", "W_l_24_1", "W_h_24_1", "B_l_24_1", "S0_l_24_1")}; list(o.values()) == [3, 3, 3, 3, 3, 0] or w.append(o)
suuji(); row("外れる例：hyou が空・前の 64 点の表・この版のまま、のどれでも、1 本ずつの口も始まらない（S は始まる）", not w, str(w))
print(f"{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
