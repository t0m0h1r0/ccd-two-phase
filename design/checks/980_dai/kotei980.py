"""#980 の問題の数。kotei980.json（固定の表の写しになる物）だけから読む。空（null）の数が要る組は、名指して止まる。
試しの数（tameshi_kazu.json）は、格子 16 以下でだけ重ねられる。格子 24 以上は、その組の固定の表の SHA-256（hyou.SM・Md・G7・W）が入るまで止まる。点の数を替えた紙（G7・W・Wh・B）は、前の 64 点の表の SHA-256（hyou_64）が入っていても止まる。
kotei980.py --env 名 [--kazu FILE]：環境変数の行。--karappo：段 1・2 の組ごとに、空の数の一覧。--dan 1|2：段の組の名（安い順でなく、紙の順）。"""
import json, os, re, sys; HEX = re.compile("[0-9a-f]{64}"); HERE = os.path.dirname(os.path.abspath(__file__)); FILE = HERE + "/kotei980.json"
KINDS = dict(S0=("S", "S0", 1), S1=("S", "S1", 1), S2=("S", "S2", 1), S3=("S", "S2", 100), MA=("M", "MA", 1), MC=("M", "MA", 100), MD=("M", "MD", 1), W=("W", "W", 1), P0=("P", "P0", 1), PS=("P", "PS", 1), PL=("P", "PL", 1), PSe=("P", "PSe", 1), PLe=("P", "PLe", 1), P0m=("P", "P0", 100), PSm=("P", "PS", 100), PLm=("P", "PL", 100))     # 名 -> (組, 作り, 粘性比)
TEN = dict(W="W", B="B", **{k: "G7" for k in ("P0", "PS", "PL", "PSe", "PLe")})      # 1 区間の標本の点の数を kotei980.json の ten の欄から読む組（組の名 -> 欄）。ここに無い組は、粘性比 1 で 64、100 で 256
def cross(ks, ds, ns, ps): return [f"{k}_{d}_{n}_{p}" for k in ks for d in ds for n in ns for p in ps]
# 波 W の 2 本（格子 24・36）は段 1・2 から外した（#980 の 8137401806）。作り直して固定するまで流さない。中が軽い滴の P-L は eps = 1e-2 だけ（8137598334）で、Pε の P-L（PLe_l）と同じ走りなので、PL_l の名で 1 本に数える
DAN = {1: cross(["MA"], "lh", [24], "1") + cross(["S0", "S1"], "lh", [24], "1") + cross(["S2"], "lh", [24], "123") + cross(["P0", "PS", "PL", "PSe"], "l", [24], "1"),
       2: cross(["MA"], "lh", [36], "123") + cross(["MC", "MD"], "lh", [36], "1") + cross(["S2"], "lh", [36], "123") + cross(["S3"], "lh", [36], "1") + cross(["P0", "PS", "PL"], "lh", [36], "1") + cross(["P0m", "PSm"], "lh", [36], "1")}
def hyou(name):
    """この走りの数を固定する表（kotei980.json の hyou の欄）。表は紙ごとに別（980_LINES.md：まだの紙は別の紙に書く）"""
    k = parse(name)[0]; return "Md" if k == "MD" else dict(S="SM", M="SM", P="G7", W="W")[KINDS[k][0]]
def parse(name):
    a = name.split("_"); assert len(a) in (4, 5) and a[0] in KINDS and a[1] in "lh", f"unknown run {name}"; return a[0], a[1], int(a[2]), a[3], int(a[4]) if len(a) == 5 else None
def mae_no_hyou(d, h):
    """hyou.h に、前の（64 点の）表の SHA-256 が入っている"""
    return d.get(("hyou", h)) in {v for p, v in d.items() if p[0] == "hyou_64"}
class Kazu:
    def __init__(s, extra=None):
        j = json.load(open(FILE)); s.d = {}
        def walk(q, p):
            if "v" in q and "moto" in q: s.d[p] = q["v"]
            else: [walk(v, p + (k,)) for k, v in q.items()]
        walk(j, ()); s.extra = extra
        def lay(q, p):
            for k, v in q.items():
                if p + (k,) in s.d: assert s.d[p + (k,)] is None, f"試しの数が、紙の数 {p + (k,)} を替えている"; s.d[p + (k,)] = v
                else: lay(v, p + (k,))
        if extra: lay(json.load(open(extra)), ())
    def __getitem__(s, k):
        v = s.d.get(tuple(k.split(".")))
        if v is None: raise SystemExit(f"固定の表に要る数が空：{k}")
        return v
    def need(s, name):
        """この走りに要る数の名"""
        kind, drop, *_ = parse(name); f, b, v = KINDS[kind]; o = [f + ".T", f + ".R", f"{f}.{drop}.rho_omoi", f"{f}.{drop}.gamma"] + ([f"{f}.{drop}.mu"] if v == 1 else [f"{f}.{drop}100.mu_omoi", f"{f}.{drop}100.mu_karui"]); return o + dict(S0=[], S1=["S.fukintou"], S2=["S.fukintou"], MA=["M.katachi", "M.setten", "M.uzu"], MD=["M.katachi", "M.setten", "M.uzu", "M.chikara"], W=["W.eps", "W.sou", "W.chi_soto", "W.chi_kai"], P0=["P.U"], PS=["P.U", "P.PS", "P.eps"], PL=["P.U", "P.PL", "P.epsPLl" if drop == "l" and kind == "PL" else "P.eps"], PSe=["P.U", "P.PS", "P.eps2"], PLe=["P.U", "P.PL", "P.eps2"])[b]
    def karappo(s, name): t, h = TEN.get(parse(name)[0]), hyou(name); return [k for k in s.need(name) + (["ten." + t] if t else []) + (["ten.V", "hyou_han." + h] if ("hyou_han", h) in s.d else []) if s.d.get(tuple(k.split("."))) is None]      # hyou_han の欄が在る表（点の数を替えた紙）は、その版と ten.V も要る
    def ready(s, name, aruku=True):
        """aruku=False：歩を流さず数えるだけの時（chi980.py）。試しの数でも格子 24 で数えられる"""
        n = parse(name)[2]; e = s.karappo(name)
        if n >= 24 and s.extra and aruku: raise SystemExit("試しの数は、格子 16 以下でだけ使える")
        if n >= 24 and not HEX.fullmatch(s.d["hyou", hyou(name)] or "") and aruku: raise SystemExit(f"固定の表（hyou.{hyou(name)}）の SHA-256 が入っていない：格子 24 以上は流さない")
        if n >= 24 and aruku and mae_no_hyou(s.d, hyou(name)): raise SystemExit(f"hyou.{hyou(name)} に、前の 64 点の表の SHA-256 が入っている：流さない")
        if e: raise SystemExit("固定の表に要る数が空：" + "、".join(e))
    def bussei(s, name):
        """滴 L・外 H の密度と粘性、表面張力、時刻と歩の数、Theta の点の数"""
        kind, drop, n, pos, st = parse(name); f, b, v = KINDS[kind]; ro = s[f"{f}.{drop}.rho_omoi"]; rk = ro/s["kyotsu.mitsudohi"]; mo, mk = (s[f"{f}.{drop}.mu"],)*2 if v == 1 else (s[f"{f}.{drop}100.mu_omoi"], s[f"{f}.{drop}100.mu_karui"]); inn = drop == "l"; T = s[f + ".T"]; q = T*n*n/s["kyotsu.tau_h2"]; M = st or round(q); T = T if st or abs(q - M) < 1e-9 else M*s["kyotsu.tau_h2"]/n**2; assert v == 1 or abs(max(mo/mk, mk/mo)/s["kyotsu.nenseihi"] - 1) < 1e-12, "粘性比が 100 でない"
        return dict(rL=rk if inn else ro, rH=ro if inn else rk, muL=mk if inn else mo, muH=mo if inn else mk, gamma=s[f"{f}.{drop}.gamma"], T=T, M=M, ten=s["ten." + TEN[kind]] if kind in TEN else 64 if v == 1 else 256)
def env(k, name): b = k.bussei(name); n = parse(name)[2]; return dict(RHO=repr(b["rH"]/b["rL"]), RV=repr(b["muH"]/b["muL"]), M=b["M"], NTH=b["ten"]*(2*n//3))
if __name__ == "__main__":
    a = sys.argv[1:]; x = a[a.index("--kazu") + 1] if "--kazu" in a else None; k = Kazu(x)
    if "--env" in a: n = a[a.index("--env") + 1]; k.ready(n, "--chi" not in a); print(" ".join(f"{p}={q}" for p, q in env(k, n).items()))
    elif "--dan" in a: print("\n".join(DAN[int(a[a.index("--dan") + 1])]))
    elif "--karappo" in a: [print(f"{n:12s} {'、'.join(k.karappo(n)) or '揃い'}") for d in (1, 2) for n in DAN[d]]; print({d: len(v) for d, v in DAN.items()})
