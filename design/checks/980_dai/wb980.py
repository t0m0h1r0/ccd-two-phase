"""中が重い滴の波（W_h_*）と、波に流れを足した組（B_l_*・B_h_*）の入口。3 つの取り方の chi（chi3980.py）は、軽い滴の W_l_* もここから。kotei980・mondai980・run980・gate980・chi980 は 1 字も替えず、読み込んだ後に足す：組の名 B、数の紙 kotei_wb980.json、作り（nami_omoi980 の NamiO・Nagare）、B の home。
wb980.py --env 名 [--kazu FILE] [--chi]：環境変数の行。wb980.py DIR run|chi|chi3|gate|tameshi_wb [引数]：gowb980.sh から（DIR が先：環境の門が、その横に記録を書く）（引数は run980・chi980・gate980 と同じ）。W_l_* は chi3 だけ、ほかの組は断る（go980.sh で）。--eps E：chi3 だけ。数の紙の W.eps・W.epsh の代わり。"""
import sys, os, json, hashlib, runpy, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import kotei980 as KO
FILE = HERE + "/kotei_wb980.json"; KO.KINDS["B"] = ("W", "B", 1); EPS = None; _init, _need, _hyou = KO.Kazu.__init__, KO.Kazu.need, KO.hyou
def init(s, extra=None):
    _init(s); s.extra = extra
    def walk(q, p):
        for k, v in q.items():
            if "v" in v and "moto" in v: assert p + (k,) not in s.d, p + (k,); s.d[p + (k,)] = v["v"]
            else: walk(v, p + (k,))
    walk(json.load(open(FILE)), ())
    def lay(q, p):
        for k, v in q.items():
            if p + (k,) in s.d: assert s.d[p + (k,)] is None, f"試しの数が、紙の数 {p + (k,)} を替えている"; s.d[p + (k,)] = v
            else: lay(v, p + (k,))
    if extra: lay(json.load(open(extra)), ())
    if EPS: s.d["W", "eps"] = s.d["W", "epsh"] = EPS
def need(s, name):
    kind, drop, *_ = KO.parse(name); assert kind in ("B", "W"), f"{name} は go980.sh で流す"; o = ["W.T", "W.R", f"W.{drop}.rho_omoi", f"W.{drop}.gamma", f"W.{drop}.mu"]; return o + (["W.epsh"] if drop == "h" else ["W.eps", "W.sou", "W.chi_soto", "W.chi_kai"]) + (["B.U"] if kind == "B" else [])
KO.Kazu.__init__, KO.Kazu.need = init, need; KO.hyou = lambda name: "B" if KO.parse(name)[0] == "B" else "Wh" if name.startswith("W_h_") else _hyou(name)
def tasu():
    """run980 と mondai980 に足す"""
    import run980 as Q, mondai980 as MO, start145 as ST, nami980 as NA, nami_omoi980 as NO; make0, home0 = MO.make, Q.home; sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    def make(name, kz, G=None):
        kind, drop, N, pos, _ = KO.parse(name)
        if drop == "l": o = make0(name, kz, G)
        else:
            B = kz.bussei(name); R = kz["W.R"]; n = 2*N//3; ctr = .5 + np.array(kz["kyotsu.ichi"][pos])/N; ST.CTR = ctr; ST.Z0 = complex(*ctr); w = NO.NamiO(N, R, kz["W.epsh"], B["rL"], B["rH"], B["muL"], B["gamma"], ctr); o = MO.types.SimpleNamespace(ctr=ctr, U=np.zeros(2), field=None, force=None, nami=w, B=B, R=R, notes={}); o.c = ST.interp(MO.koutouka(lambda t: complex(*ctr) + w.rho_(t, 0.)*np.exp(1j*t), n))
        if kind == "B": o.U = np.array(kz["B.U"], float); o.nami = NO.Nagare(o.nami, o.U, N, Q.CELLS)
        o.field = lambda p, x, y: tuple(o.nami.velocity(p, x, y, 0.)); o.notes.update(wb980={f: sha(HERE + "/" + f) for f in ("wb980.py", "nami_omoi980.py", "kotei_wb980.json")}); return o
    def home(P, y, cells):
        """B：run980.home と同じ決め（中心が N/8 セル動いたら戻す）を、波にも。W：戻さない"""
        if not isinstance(Q.MON.nami, NO.Nagare): return P, y, cells
        w, Q.MON.nami = Q.MON.nami, None
        try: return home0(P, y, cells)
        finally: Q.MON.nami = w
    MO.make, Q.home = make, home; return Q
if __name__ == "__main__":
    a = sys.argv[1:]; x = os.path.abspath(a[a.index("--kazu") + 1]) if "--kazu" in a else None
    if a[0] == "--env": k = KO.Kazu(x); k.ready(a[1], "--chi" not in a); print(" ".join(f"{p}={q}" for p, q in KO.env(k, a[1]).items())); sys.exit()
    what, a = a[1], [a[0], *a[2:]]; fv = lambda f: a[a.index(f) + 1] if f in a else None; assert what == "chi3" or not (fv("--eps") or os.path.basename(a[0]).startswith("W_l")), "軽い滴の W は go980.sh で流す。--eps は chi3 だけ"; EPS = float(fv("--eps") or 0) or None; Q = tasu(); Q.KAZU = x; iv = lambda f: int(a[a.index(f) + 1]) if f in a else None
    if what == "run": sys.exit(Q.main(a[0], iv("--steps"), "--nashi" in a))
    if what == "chi3": import chi3980; print(json.dumps(chi3980.main(a[0], x, iv("--nt") or 16, [float(q) for q in fv("--t").split(",")] if fv("--t") else None, "--kari" in a), default=float)); sys.exit()
    if what == "chi": import chi980; assert not os.path.basename(a[0]).startswith("B"), "B の体積力と荷重は、W の物を動かしただけ：W で数える"; print(json.dumps(chi980.main(a[0], iv("--nt") or 16, x, iv("--made")), default=float)); sys.exit()
    if what in ("gate", "tameshi_wb"): sys.argv = [what + "980.py", *a]; runpy.run_path(f"{HERE}/{what}980.py", run_name="__main__"); sys.exit()
    sys.exit("run | chi | chi3 | gate | tameshi_wb")
