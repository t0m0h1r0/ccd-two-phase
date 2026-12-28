"""#980 M4 段 1 の読みの台本 2 本（a・b）の突き合わせ。作った入力だけを読む。2 本の台本は版から取り出し、直さない。
python -I awase.py <repo の木> <作業の場所の親> <結果の json>
作業の場所は親の下に作り、終わりに消す。門は偽の物だけ（呼ばれた事を記録し、断る設定で先に確かめる）。台本の起動は PATH を空にする。"""
import os, sys, json, math, re, shutil, subprocess, tempfile, collections

A_V, B_V = "1c1578935a84cdd1921dd049e6b79fad4aa32ef7", "ca6e0feeb4c59d7d20bd41f9267937d2a29dfd59"
HAN, DAI, MOTO = "cda161667c80a5208f7cf85c57c653155624541b", "242c7efd8fe4379ca98ec1edf45500895c6a62a0", "7b53d457"
RUNS = ("MA_l_24_1", "MA_h_24_1")
A, B = RUNS
SEN = ("1", "1a", "2", "3", "4")
NISE = '''import os
def require_open(ver, group):
    with open(os.environ["NISE_LOG"], "a") as f: f.write("nise %s %s\\n" % (ver, group))
    if os.environ.get("NISE_DENY"): raise SystemExit("nise: deny")
'''
WRAP = '''import sys, runpy, atexit
log, sys.argv = sys.argv[1], sys.argv[2:]
seen = []
def hook(ev, a):
    if ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)) and "/dan1" in str(a[0]): seen.append(str(a[0]))
def owari():
    with open(log, "w") as f: f.write("\\n".join(seen))
atexit.register(owari)
sys.addaudithook(hook)
runpy.run_path(sys.argv[0], run_name="__main__")
'''


def main(repo, oya, kekka):
    W = tempfile.mkdtemp(prefix="awase-work-", dir=oya)
    try:
        run(repo, W, kekka)
    finally:
        shutil.rmtree(W)


def put(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(text if isinstance(text, bytes) else text.encode())


def extra(T):
    """tsukuri_b の器に足す場合。期待は置かない（2 本の一致だけを見る）"""
    J, rec, baai = T.jk, T.rec, T.baai
    names = []

    def add(na, kae):
        baai("X_" + na, kae, {}); names.append("X_" + na)
    boxes = {None: ("area", "u_rho", "umax_L", "umax_H", "work", "dsurf", "cells"), "E_step": ("before", "after", "visc"), "stop": ("theta", "map"),
             "kn": ("L0", "L1", "work_s", "work_e", "drop", "mu", "dA", "dual_s", "dual_e", "n_pts", "n_curve", "sg")}
    for box, keys in boxes.items():
        for k in keys:
            at = (lambda J_, box=box: rec(J_, 2)[box] if box else rec(J_, 2))
            add(f"kake_{k}", {A: J(lambda j, at=at, k=k: at(j).pop(k) and None)})
            if k != "cells":
                add(f"nan_{k}", {A: J(lambda j, at=at, k=k: at(j).update({k: math.nan}))})
    add("kake_area0", {A: J(lambda j: rec(j, 0).pop("area") and None)})
    add("nan_area0", {A: J(lambda j: rec(j, 0).update(area=math.nan))})
    add("nan_E_next", {A: J(lambda j: j[-1].update(E_next=[math.nan, 0.]))})
    add("inf_E_visc", {B: J(lambda j: rec(j, 3)["E_step"].update(visc=math.inf))})
    add("ji_work_s", {A: J(lambda j: rec(j, 2)["kn"].update(work_s="x"))})
    add("name", {A: lambda q: q.h.update(name="MA_h_24_1")})
    add("kn_false", {A: lambda q: q.h.update(kn=False)})
    add("done_false", {A: J(lambda j: j[-1].update(done=False))})
    add("nashi_ryouhou", {n: T.kw(lambda d: os.rename(d, d + ".doko")) for n in RUNS})
    add("log_nai", {A: T.kw(lambda d: os.remove(d + "/log"))})
    add("s_kowareta", {A: T.kw(lambda d: put(d + "/s_002.npz", "kowareta"))})
    add("deg_nai", {A: T.kw(lambda d: os.remove(d + "/deguchi.json"))})

    def deg(f):
        def g(d):
            q = json.load(open(d + "/deguchi.json")); f(q); json.dump(q, open(d + "/deguchi.json", "w"))
        return T.kw(g)
    add("deg_name", {A: deg(lambda q: q.update(name="x"))})
    add("deg_steps", {A: deg(lambda q: q.update(steps=3))})
    add("deg_log_sha_nai", {A: deg(lambda q: q.pop("log_sha256"))})

    def mon_ho(d):
        import hashlib
        put(d + "/gate.jsonl", json.dumps(dict(k=2)) + "\n")
        q = json.load(open(d + "/deguchi.json")); q["gate_sha256"] = hashlib.sha256(open(d + "/gate.jsonl", "rb").read()).hexdigest()
        json.dump(q, open(d + "/deguchi.json", "w"))
    add("mon_ho_kake", {A: T.kw(mon_ho)})

    def yabu(d):
        with open(d + "/log", "a") as f: f.write('{"torn\n')
    add("torn", {A: T.kw(yabu)})
    add("torn_died", {A: T.ryou(J(T.shinu), T.kw(yabu))})
    add("torn_ten", {A: T.ryou(T.hd(ten=64), T.kw(yabu))})

    def atama(d):
        L = open(d + "/log").read().split("\n"); L[0] = '{"head'; put(d + "/log", "\n".join(L))
    add("atama_kowarete_died", {A: T.ryou(J(T.shinu), T.kw(atama))})
    add("ten_nan", {A: T.ryou(T.hd(ten=64), J(lambda j: rec(j, 2)["kn"].update(work_s=math.nan)))})
    add("nan_died", {A: J(lambda j: j[:4] + [dict(died=2, why="x")] if rec(j, 1)["kn"].update(work_s=math.nan) is None else j)})
    return names


def run(repo, W, kekka):
    def git(rev, path):
        return subprocess.run(["git", "-C", repo, "show", f"{rev}:{path}"], check=True, capture_output=True).stdout
    for x, v in (("a", A_V), ("b", B_V)):
        put(f"{W}/{x}/design/checks/980_yomi_{x}/yomi_{x}.py", git(v, f"design/checks/980_yomi_{x}/yomi_{x}.py"))
        put(f"{W}/{x}/tools/ops/open_gate.py", NISE)
    put(f"{W}/tsukuri/tsukuri_b.py", git(B_V, "design/checks/980_yomi_b/tsukuri_b.py"))
    for n in ("ba", "a14", "curve", "t4"):
        put(f"{W}/moto/{n}.py", git(MOTO, f"crest/step/{n}.py"))
    put(f"{W}/moto/bn980.py", git(MOTO, "design/checks/980_dai/bn980.py"))
    put(f"{W}/in/hyou.md", git(HAN, "design/checks/980_LINES_M4_256.md"))
    put(f"{W}/in/kotei980.json", git(DAI, "design/checks/980_dai/kotei980.json"))
    put(f"{W}/wrap.py", WRAP)
    sys.dont_write_bytecode = True
    sys.path.insert(0, f"{W}/tsukuri")
    import tsukuri_b as T, hashlib
    hs = hashlib.sha256(open(f"{W}/in/hyou.md", "rb").read()).hexdigest()
    T.moto(f"{W}/moto")
    moto_names = list(T.BAAI)
    names = moto_names + extra(T)

    def yomu(x, na, deny=False):
        out = f"{W}/out/{x}_{na}{'_deny' if deny else ''}.json"
        os.makedirs(f"{W}/out", exist_ok=True)
        env = dict(PATH="", NISE_LOG=out + ".nise", **({"NISE_DENY": "1"} if deny else {}))
        p = subprocess.run([sys.executable, "-I", "-B", f"{W}/wrap.py", out + ".seen", f"{W}/{x}/design/checks/980_yomi_{x}/yomi_{x}.py",
                            f"{W}/case/{na}/dan1", f"{W}/case/{na}/kotei980.json", f"{W}/in/hyou.md", out], env=env, capture_output=True, text=True, timeout=300)
        read = lambda f: open(f).read() if os.path.exists(f) else ""
        o = json.loads(read(out)) if os.path.exists(out) else None
        s = json.loads(read(out + ".shousai.json")) if os.path.exists(out + ".shousai.json") else None
        return dict(rc=p.returncode, err=(p.stderr.strip().splitlines() or [""])[-1][:200], o=o, s=s, nise=read(out + ".nise").split("\n")[:-1], seen=read(out + ".seen").split("\n"))

    os.makedirs(f"{W}/case")
    # 偽の門が使われる事を先に（断る設定で、1 回呼ばれ、走りを開かず、出力が無い）
    T.tsukuru("zenbu", hs, f"{W}/in/kotei980.json", f"{W}/case")
    mon = {}
    for x in "ab":
        r = yomu(x, "zenbu", deny=True)
        ok = r["rc"] != 0 and r["o"] is None and r["nise"] == [f"nise {HAN} 980-M4abc-256-dan1"] and r["seen"] == [""]
        mon[x] = dict(ok=ok, nise=r["nise"], err=r["err"])
        if not ok:
            raise SystemExit(f"偽の門の確かめが外れた：{x} {mon[x]}")
    print("nise gate ok")
    cases, akeru = {}, []
    for na in names:
        if na != "zenbu":
            T.tsukuru(na, hs, f"{W}/in/kotei980.json", f"{W}/case")
        R = {x: yomu(x, na) for x in "ab"}
        d1 = f"{W}/case/{na}/dan1/"
        for x, r in R.items():
            if r["nise"] != [f"nise {HAN} 980-M4abc-256-dan1"]:
                akeru.append(f"{na} {x}: 門 {r['nise']}")
            bad = [p for p in r["seen"] if p and not any(p.startswith(d1 + n + "/") for n in RUNS)]
            if bad:
                akeru.append(f"{na} {x}: {bad[:3]}")
        cases[na] = hikaku(T, na, R, na in moto_names)
        shutil.rmtree(f"{W}/case/{na}")
    with open(kekka, "w") as f:
        json.dump(dict(mon=mon, n_moto=len(moto_names), n_extra=len(names) - len(moto_names), akeru=akeru, cases=cases), f, ensure_ascii=False, indent=1)
    matome(moto_names, names, cases, akeru)


def fuda_a(note, n):
    """a は区分の欄を持たない。紙の note の「名（訳）」の訳の字で分ける"""
    body = note.split("：", 1)[1].split("。格子 24 は")[0]
    w = next(p for p in body.split("／") if p.startswith(n + "（"))[len(n) + 1:-1]
    return "INVALID" if w.startswith("INVALID") else "FAIL" if "（died）" in w else "読めない"


def fuda_b(run_, sai):
    if run_["complete"]:
        return "合う"
    w = sai["wake"][0]
    return "INVALID" if w.startswith("INVALID") else "FAIL" if re.match(r"歩 \S+ で止まった", w) else "読めない"


def hikaku(T, na, R, has_ki):
    out = dict(sa=[], katachi=[], ki=[], runs={}, worst_abs=0., worst_rel=0.)
    for x in "ab":
        if R[x]["o"] is None:
            out["sa"].append(f"{x} は出力無し（rc {R[x]['rc']}）：{R[x]['err']}")
    if out["sa"]:
        return out
    a, b, s = R["a"]["o"], R["b"]["o"], R["b"]["s"]
    an, bn = a["sheets"]["MA"], b["sheets"]["MA"]
    for n in RUNS:
        ra, rb, sb = a["runs"][n], b["runs"][n], s[n]
        fa, fb = ("合う" if ra["complete"] else fuda_a(an["note"], n)), fuda_b(rb, sb)
        m = re.search(re.escape(n) + r"=([^、。]+)", an["note"])
        ga = m.group(1) if m else None
        gb = f"行{sb['row']} {sb['word']}" if sb["word"] else "未達・判定不能の行に当たらない"
        soto = {x: " ".join(k for k in SEN if r["lines"][k]["pass"] is False) for x, r in (("a", ra), ("b", rb))}
        out["runs"][n] = dict(a=dict(fuda=fa, complete=ra["complete"], soto=soto["a"], go=ga), b=dict(fuda=fb, complete=rb["complete"], soto=soto["b"], go=gb, wake=sb["wake"]))
        for key in ("complete", "hyou_ok"):
            if ra[key] != rb[key]:
                out["sa"].append(f"{n} {key}: a={ra[key]} b={rb[key]}")
        if fa != fb:
            out["sa"].append(f"{n} 札: a={fa} b={fb}（b の訳：{'・'.join(sb['wake'])}）")
        for k in ra["lines"]:
            p, q = ra["lines"][k], rb["lines"][k]
            if p["pass"] != q["pass"]:
                out["sa"].append(f"{n} 線 {k} の内外: a={p['pass']} b={q['pass']}")
            if (p["worst"] is None) != (q["worst"] is None):
                out["sa"].append(f"{n} 線 {k} の worst の有無: a={p['worst']} b={q['worst']}")
            elif p["worst"] is not None:
                d = abs(p["worst"] - q["worst"])
                out["worst_abs"] = max(out["worst_abs"], d)
                if d:
                    out["worst_rel"] = max(out["worst_rel"], d / max(abs(p["worst"]), abs(q["worst"])))
        for key in ("F", "p_RA_max", "p_nominalR_max"):
            if ra[key] is not None or rb[key] is not None:
                out["sa"].append(f"{n} {key}: a={ra[key]} b={rb[key]}")
        p, q = ra["ident_dn_max"], rb["ident_dn_max"]
        if (p is None) != (q is None) or (p is not None and abs(p - q) > 1e-15):
            out["sa"].append(f"{n} ident_dn_max: a={p} b={q}")
        if ra["complete"] and rb["complete"] and ga is not None and ga != gb:
            out["sa"].append(f"{n} 走りの語: a={ga} b={gb}")
        if ra["jigo"] != "事後" or "事後" not in sb["chui"]:
            out["sa"].append(f"{n} 事後の字が無い")
        if has_ki:
            ki = T.BAAI[na][1].get(n, ("", None, None, True))
            for x, r in (("a", ra), ("b", rb)):
                if r["complete"] != ki[3] or (ki[3] and soto[x] != ki[0]):
                    out["ki"].append(f"{n} {x}: complete={r['complete']} 外={soto[x]!r} 期待={ki}")
                g = out["runs"][n][x]["go"]
                if ki[3] and g is not None and g != (f"行{ki[1]} {ki[2]}" if ki[1] else "未達・判定不能の行に当たらない"):
                    out["ki"].append(f"{n} {x}: 語={g} 期待={ki}")
    if "事後" not in an["note"] or "事後" not in bn["note"]:
        out["sa"].append("紙の note に事後の字が無い")
    out["sheet"] = dict(a=[an["row"], an["word"]], b=[bn["row"], bn["word"]])
    if out["sheet"]["a"] != out["sheet"]["b"]:
        out["katachi"].append(f"紙の語: a={out['sheet']['a']} b={out['sheet']['b']}")
    return out


def matome(moto_names, names, cases, akeru):
    print(f"cases: tsukuri_b {len(moto_names)} + extra {len(names) - len(moto_names)} = {len(names)}")
    print("S/others opened or gate anomaly:", akeru or "none")
    print("worst abs max %.3e rel max %.3e" % (max(c["worst_abs"] for c in cases.values()), max(c["worst_rel"] for c in cases.values())))
    print("== sa (case)")
    g = collections.defaultdict(list)
    for na, c in cases.items():
        if c["sa"]:
            g[" | ".join(re.sub(r"（b の訳：.*", "", x) for x in c["sa"])].append(na)
    for k, v in g.items():
        print(f"[{len(v)}] {' '.join(v)}\n    {k}")
    print("n cases with sa:", sum(bool(c["sa"]) for c in cases.values()), " moto with sa:", [n for n in moto_names if cases[n]["sa"]])
    print("== ki (tsukuri_b expectation)")
    for na, c in cases.items():
        if c["ki"]:
            print(na, c["ki"])
    print("== sheet word differs")
    g = collections.defaultdict(list)
    for na, c in cases.items():
        for x in c["katachi"]:
            g[x].append(na)
    for k, v in g.items():
        print(f"[{len(v)}] {k}: {' '.join(v)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
