"""Tables (Markdown) from out.json of count.py.  Usage: table.py out.json"""
import sys, json, math
o = json.load(open(sys.argv[1])); K2 = 2*math.pi; amp = lambda t: math.exp(-2*0.01*K2*K2*t)
f = lambda x, p=3: "—" if x is None else (f"{x:.{p}g}" if abs(x) < 1e4 and abs(x) >= 1e-3 or x == 0 else f"{x:.{p - 1}e}")
CK_circle = o["circle"]; fc = o["flat"]
def rows(src, label):
    out = []
    for name, r in src.items():
        if r.get("missing"): out.append((label + name, None)); continue
        out.append((label + name, r))
    return out
allr = rows(o["runs"], "") + rows(o["exact"], "厳密 N=")
print("### 表 1　補題 K の小さい数 γ₁〜γ₅（1 未満が条件）。終わりの歩、［ ］は見た歩（始め・¼・½・¾・終わり）の最大")
print("| 走り | N_c | r − 1 | ϑ | ω₂ | Λ | γ₁ | γ₂ | γ₃ | γ₄ | γ₅ | k₁ | k₂ | k₃ |"); print("|" + " --- |"*14)
for name, r in allr:
    if r is None: print(f"| {name} | 無い |" + " |"*12); continue
    st = r["steps"]; last = st[max(st, key=int)]; L = last["lemma"]
    mx = lambda key: max((s["lemma"].get(key) or float("inf")) if s["lemma"].get(key) is not None or key in ("g1", "g2", "g3") else float("nan") for s in st.values())
    g = lambda key: f(L.get(key)) + (f" [{f(mx(key))}]" if key in ("g1", "g2", "g3") else "")
    print(f"| {name} | {last['Nc']} | {f(last['r'] - 1)} | {f(last['vth'])} | {f(last['om2'])} | {f(last['Lam'])} | {g('g1')} | {g('g2')} | {g('g3')} | {g('g4')} | {g('g5')} | {f(L.get('k1'))} | {f(L.get('k2'))} | {f(L.get('k3'))} |")
print(f"\n円で γ₁〜γ₅ < 1 となる最小の N_c ＝ {CK_circle['Nmin']}（187 の字 6.3×10⁶ と合う）。")
print("\n### 表 2　K* の実の大きさ（終わりの歩）と、補題 K の境")
print("| 走り | xa | ya | xc | yc | 実の C_K（法線） | 実の C_K（接線の平均） | 補題の C_K（法線）÷ 実 | 階数 |"); print("|" + " --- |"*9)
for name, r in allr:
    if r is None: continue
    st = r["steps"]; last = st[max(st, key=int)]; L = last["lemma"]
    rat = f(L["CKn"]/last["CKn_real"]) if L.get("CKn") else "定義されない（γ ≥ 1）"
    print(f"| {name} | {f(last['xa'])} | {f(last['ya'])} | {f(last['xc'])} | {f(last['yc'])} | {f(last['CKn_real'])} | {f(last['CKt_real'])} | {rat} | {last['rank']}/{2*last['Nc']} |")
print("\n### 表 3　補題 K の証明の段の不等式の緩さ（左辺 ÷ 右辺。1 以下で成る。見た歩の最大）")
keys = ["S1a", "S1b", "S2", "S3", "S4", "S5", "S6", "S7", "S8"]
print("| 走り | " + " | ".join(keys) + " |"); print("|" + " --- |"*(len(keys) + 1))
for name, r in allr:
    if r is None: continue
    st = r["steps"]; print(f"| {name} | " + " | ".join(f(max(s['steps'][k] for s in st.values())) for k in keys) + " |")
print("\n### 表 4　補題 L：実の曲線のまわりの Lipschitz の比 Q（`‖∂_sξ‖ = 0.5h²`、模様 10 通りの最大）と、C_L の括弧の数（終わりの歩）")
print("| 走り | Q の最大 | Lip(w) | ‖ψ‖_∞ | (2 + (1 + r)Λ)‖w‖_∞ | Λℓ_K | 括弧の和 | Q ÷ 括弧 |"); print("|" + " --- |"*8)
for name, r in allr:
    if r is None: continue
    st = r["steps"]; k = max(st, key=int); last = st[k]; M = r.get("M", 0); t = 0.075 if k != "0" else 0.0
    lip = K2*amp(t); q = max(last["L"].values()); psi = last["N"]["psi"]; lk = last["Lam"]*last["N"]["lK"]; br = lip + psi + lk
    print(f"| {name} | {f(q)} | {f(lip)} | {f(psi)} | {f((2 + (1 + last['r'])*last['Lam'])*last['N']['wmax'])} | {f(lk)} | {f(br)} | {f(q/br)} |")
print("\n### 表 5　補題 N：① `sup|∂_sĊ|`（全ての歩の最大）、`ℓ_K`、`N_cℓ_K`、② `‖∂_s(Ċ(t+τ) − Ċ(t))‖_{L²(Γ)}/τ`（全ての隣りの歩の対）")
print("| 走り | τN² | ① 最大 | ① 最小 | ℓ_K 最大 | N_cℓ_K | ② 最大 | ② 中央 | ② 平均 |"); print("|" + " --- |"*9)
for name, r in allr:
    if r is None: continue
    a = r["N_all"]; Nc = 2*r["N"]//3; M = r.get("M"); tau = a.get("tau", 0.075/M if M else None)
    print(f"| {name} | {f(tau*r['N']**2)} | {f(a['dsC_max'])} | {f(a.get('dsC_min'))} | {f(a.get('lK_max'))} | {f(Nc*a['lK_max']) if a.get('lK_max') else '—'} | {f(a['n2_max'])} | {f(a.get('n2_med'))} | {f(a['n2_mean'])} |")
