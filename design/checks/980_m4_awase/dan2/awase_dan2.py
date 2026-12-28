"""#980 M4 段 2・段 3 の読みの台本 2 本（a・b）の突き合わせ。作った入力だけを読む。台本は版から取り出し、直さない。
python -I awase_dan2.py <repo の木> <作業の場所の親> <結果の json> [場合の名 ...]
門は偽物だけ（許す組を環境で指す。呼ばれた事を記録し、全部断る設定で先に確かめる）。台本は fork した子で流し、PATH を空にする。
CPU が BUDGET 秒を超えたら、新しい場合を始めない（残りの名を出す）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math, re, shutil, subprocess, tempfile, collections, runpy, hashlib, traceback
import numpy, mpmath

A_V, B_V = "23147f7bf95293c3c2435b96757d3ea9c73ebc51", "07ae3a5c0bce154268931a7ce60359f658c88fc2"
HAN, DAI, MOTO = "cda161667c80a5208f7cf85c57c653155624541b", "242c7efd8fe4379ca98ec1edf45500895c6a62a0", "7b53d457"
G2, G3, G1 = "980-M4abc-256-dan2", "980-M4abc-256-dan3", "980-M4abc-256-dan1"
SEN = ("1", "1a", "2", "3", "4")
BUDGET = 320
NISE = '''import os
def require_open(ver, group):
    with open(os.environ["NISE_LOG"], "a") as f: f.write("nise %s %s\\n" % (ver, group))
    if group not in os.environ.get("NISE_ALLOW", "").split(","): raise SystemExit("nise: deny")
'''


def put(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(text if isinstance(text, bytes) else text.encode())


def nagasu(script, argv, env, log):
    """子で台本を流す。(終了の符号, 断りか例外の 1 行, 開いた dan1 の下の道)"""
    pid = os.fork()
    if pid == 0:
        rc, msg, seen = 0, "", []
        try:
            os.environ.clear(); os.environ.update(env)
            fd = os.open(log + ".stdout", os.O_WRONLY | os.O_CREAT, 0o600); os.dup2(fd, 1); os.dup2(fd, 2)

            def hook(ev, a):
                if ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)) and "/dan1" in str(a[0]):
                    seen.append(str(a[0]))
            sys.argv = [script] + argv
            sys.addaudithook(hook)
            runpy.run_path(script, run_name="__main__")
        except SystemExit as e:
            rc, msg = (0 if e.code in (None, 0) else 1), str(e)
        except BaseException as e:
            rc, msg = 2, f"{type(e).__name__}: {e}"
        try:
            with open(log + ".ko", "w") as f:
                json.dump([rc, msg[:200], list(seen)], f)
        finally:
            os._exit(0)
    os.waitpid(pid, 0)
    return json.load(open(log + ".ko"))


def extra(T):
    """tsukuri_b_dan2_256 の器に足す場合。期待は置かない（2 本の一致だけを見る）"""
    J, rec, baai = T.jk, T.rec, T.baai
    A, B, C, Cl, D48, E48 = T.A, T.B, T.C, "MC_l_36_1", T.D48, T.E48
    names = []

    def add(na, kae):
        baai("X_" + na, kae, {}); names.append("X_" + na)
    # 頼まれた場合
    for t, k in ((A, "A"), (C, "C"), (D48, "48")):
        add(f"tochu_{k}", {t: J(lambda j: [q for q in j if q.get("rec", {}).get("k") != 2])})
        add(f"saigo_{k}", {t: J(lambda j: j[:-2] + j[-1:])})
        add(f"owari_{k}", {t: J(lambda j: j[:-1])})
    add("nensei_Cl1", {Cl: lambda q: q.h.update(muL=.01, muH=.01)})
    add("nensei_Cl_gyaku", {Cl: lambda q: q.h.update(muL=.01, muH=1e-4)})
    add("hyou_C_died", {C: T.ryou(T.hd(hyou=T.HYOU_SM), J(T.shinu))})
    add("hyou_48_died", {D48: T.ryou(T.hd(hyou=T.HYOU_SM), J(T.shinu))})
    add("ten_hyou_48_died", {E48: T.ryou(T.hd(ten=64, hyou=T.HYOU_SM), J(T.shinu))})
    add("ten_C", {C: T.hd(ten=64)})
    add("nai_48_kata", {E48: T.kw(lambda d: os.rename(d, d + ".doko"))})
    add("nai_36_zenbu", {n: T.kw(lambda d: os.rename(d, d + ".doko")) for n in T.KUMI["MA"]})
    # 段 1 と同じ、欄を 1 つずつ
    boxes = {None: ("area", "u_rho", "umax_L", "umax_H", "work", "dsurf", "cells"), "E_step": ("before", "after", "visc"), "stop": ("theta", "map"),
             "kn": ("L0", "L1", "work_s", "work_e", "drop", "mu", "dA", "dual_s", "dual_e", "n_pts", "n_curve", "sg")}
    for box, keys in boxes.items():
        for k in keys:
            at = (lambda j, box=box: rec(j, 2)[box] if box else rec(j, 2))
            add(f"kake_{k}", {A: J(lambda j, at=at, k=k: at(j).pop(k) and None)})
            if k != "cells":
                add(f"nan_{k}", {A: J(lambda j, at=at, k=k: at(j).update({k: math.nan}))})
    add("kake_area0", {A: J(lambda j: rec(j, 0).pop("area") and None)})
    add("nan_area0", {A: J(lambda j: rec(j, 0).update(area=math.nan))})
    add("nan_E_next", {A: J(lambda j: j[-1].update(E_next=[math.nan, 0.]))})
    add("inf_E_visc", {B: J(lambda j: rec(j, 3)["E_step"].update(visc=math.inf))})
    add("ji_work_s", {A: J(lambda j: rec(j, 2)["kn"].update(work_s="x"))})
    add("name", {A: lambda q: q.h.update(name=B)})
    add("kn_false", {A: lambda q: q.h.update(kn=False)})
    add("done_false", {A: J(lambda j: j[-1].update(done=False))})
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


def fuda_a(note, n):
    """a は区分の欄を持たない。紙の note の「名（訳）」の訳の字で分ける"""
    body = note.split("：", 1)[1]
    w = next(p for p in body.split("／") if p.startswith(n + "（"))[len(n) + 1:]
    return "INVALID" if w.startswith("INVALID") else "FAIL" if "（died）" in w else "読めない"


def fuda_b(run_, sai):
    if run_["complete"]:
        return "合う"
    w = sai["wake"][0]
    return "INVALID" if w.startswith("INVALID") else "FAIL" if re.match(r"歩 \S+ で止まった", w) else "読めない"


def hikaku(T, R, groups, ki_of):
    """groups：許した段の {鍵: 走りの名}。ki_of：走りの名 -> 期待（器の BAAI）か None"""
    out = dict(sa=[], katachi=[], ki=[], fuda={}, sheets={}, worst_abs=0., worst_rel=0.)
    for x in "ab":
        if R[x]["o"] is None:
            out["sa"].append(f"{x} は出力無し（rc {R[x]['rc']}）：{R[x]['msg']}")
    if out["sa"]:
        return out
    a, b, s = R["a"]["o"], R["b"]["o"], R["b"]["s"]
    want = sorted(n for v in groups.values() for n in v)
    for x, o in (("a", a), ("b", b)):
        if sorted(o["runs"]) != want:
            out["sa"].append(f"{x} の runs の名が、許した段の物と違う：{sorted(o['runs'])}")
    if sorted(a["sheets"]) != sorted(b["sheets"]):
        out["katachi"].append(f"sheets の鍵: a={sorted(a['sheets'])} b={sorted(b['sheets'])}")
    for key, names in groups.items():
        if key not in a["sheets"] or key not in b["sheets"]:
            out["sa"].append(f"sheets に {key} が無い側が在る")
            continue
        an, bn = a["sheets"][key], b["sheets"][key]
        out["sheets"][key] = dict(a=[an["row"], an["word"]], b=[bn["row"], bn["word"]])
        if out["sheets"][key]["a"] != out["sheets"][key]["b"]:
            out["sa"].append(f"紙の語 {key}: a={out['sheets'][key]['a']} b={out['sheets'][key]['b']}")
        for x, note in (("a", an["note"]), ("b", bn["note"])):
            if "事後" in note:
                out["sa"].append(f"{x} の {key} の note に事後の字が在る")
        for n in names:
            if n not in a["runs"] or n not in b["runs"]:
                continue
            ra, rb, sb = a["runs"][n], b["runs"][n], s[n]
            fa, fb = ("合う" if ra["complete"] else fuda_a(an["note"], n)), fuda_b(rb, sb)
            m = re.search(re.escape(n) + r"=([^、。]+)", an["note"])
            ga = m.group(1) if m else None
            gb = f"行{sb['row']} {sb['word']}" if sb["word"] else "未達・判定不能の行に当たらない"
            soto = {x: " ".join(k for k in SEN if r["lines"][k]["pass"] is False) for x, r in (("a", ra), ("b", rb))}
            out["fuda"][n] = [fa, fb]
            for k_ in ("complete", "hyou_ok"):
                if ra[k_] != rb[k_]:
                    out["sa"].append(f"{n} {k_}: a={ra[k_]} b={rb[k_]}")
            if fa != fb:
                out["sa"].append(f"{n} 札: a={fa} b={fb}")
            for k in ra["lines"]:
                p, q = ra["lines"][k], rb["lines"][k]
                if p["pass"] != q["pass"]:
                    out["sa"].append(f"{n} 線 {k} の内外: a={p['pass']} b={q['pass']}")
                if (p["worst"] is None) != (q["worst"] is None):
                    out["sa"].append(f"{n} 線 {k} の worst の有無が違う")
                elif p["worst"] is not None:
                    d = abs(p["worst"] - q["worst"])
                    out["worst_abs"] = max(out["worst_abs"], d)
                    if d:
                        out["worst_rel"] = max(out["worst_rel"], d / max(abs(p["worst"]), abs(q["worst"])))
            for k_ in ("F", "p_RA_max", "p_nominalR_max"):
                if ra[k_] is not None or rb[k_] is not None:
                    out["sa"].append(f"{n} {k_}: a={ra[k_]} b={rb[k_]}")
            p, q = ra["ident_dn_max"], rb["ident_dn_max"]
            if (p is None) != (q is None) or (p is not None and abs(p - q) > 1e-15):
                out["sa"].append(f"{n} ident_dn_max: a={p} b={q}")
            if ra["complete"] and rb["complete"] and ga is not None and ga != gb:
                out["sa"].append(f"{n} 走りの語: a={ga} b={gb}")
            if "jigo" in ra or "事後" in sb["chui"]:
                out["sa"].append(f"{n} 事後の字が在る")
            ki = ki_of(n)
            if ki is not None:
                for x, r, g in (("a", ra, ga), ("b", rb, gb)):
                    if r["complete"] != ki[3] or (ki[3] and soto[x] != ki[0]):
                        out["ki"].append(f"{n} {x}: complete={r['complete']} 外={soto[x]!r} 期待={ki}")
                    if ki[3] and g is not None and g != (f"行{ki[1]} {ki[2]}" if ki[1] else "未達・判定不能の行に当たらない"):
                        out["ki"].append(f"{n} {x}: 語={g} 期待={ki}")
    return out


def run(repo, W, kekka, only):
    def git(rev, path):
        return subprocess.run(["git", "-C", repo, "show", f"{rev}:{path}"], check=True, capture_output=True).stdout
    S = {"a": f"{W}/a/design/checks/980_yomi_a/yomi_a_dan2.py", "b": f"{W}/b/design/checks/980_yomi_b/yomi_b_dan2_256.py"}
    put(S["a"], git(A_V, "design/checks/980_yomi_a/yomi_a_dan2.py"))
    put(S["b"], git(B_V, "design/checks/980_yomi_b/yomi_b_dan2_256.py"))
    for x in "ab":
        put(f"{W}/{x}/tools/ops/open_gate.py", NISE)
    put(f"{W}/tsukuri/tsukuri_b_dan2_256.py", git(B_V, "design/checks/980_yomi_b/tsukuri_b_dan2_256.py"))
    for n in ("ba", "a14", "curve", "t4"):
        put(f"{W}/moto/{n}.py", git(MOTO, f"crest/step/{n}.py"))
    put(f"{W}/moto/bn980.py", git(MOTO, "design/checks/980_dai/bn980.py"))
    put(f"{W}/in/hyou.md", git(HAN, "design/checks/980_LINES_M4_256.md"))
    put(f"{W}/in/kotei980.json", git(DAI, "design/checks/980_dai/kotei980.json"))
    sys.dont_write_bytecode = True
    sys.path.insert(0, f"{W}/tsukuri")
    import tsukuri_b_dan2_256 as T
    hs = hashlib.sha256(open(f"{W}/in/hyou.md", "rb").read()).hexdigest()
    T.moto(f"{W}/moto")
    moto_names = list(T.BAAI)
    names = moto_names + extra(T)
    os.makedirs(f"{W}/case"); os.makedirs(f"{W}/out")
    KUMI = T.KUMI
    akeru, count = [], [0]

    def yomu(x, na, allow):
        count[0] += 1
        out = f"{W}/out/{count[0]}.json"
        env = dict(PATH="", NISE_LOG=out + ".nise", NISE_ALLOW=",".join(allow))
        rc, msg, seen = nagasu(S[x], [f"{W}/case/{na}/dan1", f"{W}/case/{na}/kotei980.json", f"{W}/in/hyou.md", out], env, out)
        read = lambda f: open(f).read() if os.path.exists(f) else ""
        o = json.loads(read(out)) if os.path.exists(out) else None
        sai = json.loads(read(out + ".shousai.json")) if os.path.exists(out + ".shousai.json") else None
        nise = read(out + ".nise").split("\n")[:-1]
        if sorted(nise) != [f"nise {HAN} {g}" for g in (G2, G3)]:
            akeru.append(f"{na} {x}: 門の呼ばれ方 {nise}")
        dirs = [f"{W}/case/{na}/dan1/{n}/" for k, g in (("MA", G2), ("MA48", G3)) if g in allow for n in KUMI[k]]
        bad = [p.split("/dan1/")[-1] for p in seen if not any(p.startswith(d) for d in dirs)]
        if bad:
            akeru.append(f"{na} {x} allow={allow}: 許しの外を開いた {bad[:3]}")
        return dict(rc=rc, msg=msg, o=o, s=sai, seen=len(seen))

    cpu = lambda: sum(os.times()[:4])
    # 1. 偽の門と、許しの組み合わせ（S・格子 24・格子 60 を置いた場合の木）
    T.tsukuru("zenbu", hs, f"{W}/in/kotei980.json", f"{W}/case")
    both = [G2, G3]
    yurushi = {}
    tsuzuki = only == ["@nokori"]          # 結果の json に無い場合だけを流して足す。許しは、門の確かめの 2 通りだけ
    kumiawase = (("nashi", []), ("dan1", [G1]), ("both", both), ("dan2", [G2]), ("dan3", [G3]))
    for label, allow in (kumiawase[:2] if tsuzuki else kumiawase):
        R = {x: yomu(x, "zenbu", allow) for x in "ab"}
        if label in ("nashi", "dan1"):
            ok = {x: R[x]["rc"] != 0 and R[x]["o"] is None and R[x]["seen"] == 0 for x in "ab"}
            yurushi[label] = dict(allow=allow, tomaru=ok, msg={x: R[x]["msg"] for x in "ab"})
            if not all(ok.values()) or akeru:
                raise SystemExit(f"偽の門の確かめが外れた：{label} {yurushi[label]} {akeru}")
            continue
        groups = {k: KUMI[k] for k, g in (("MA", G2), ("MA48", G3)) if g in allow}
        c = hikaku(T, R, groups, lambda n: None)
        if label == "both":
            zen = {x: R[x]["o"] for x in "ab"}
        else:
            for x in "ab":
                o = R[x]["o"]
                if o and zen[x] and not (all(o["runs"][n] == zen[x]["runs"][n] for n in o["runs"]) and all(o["sheets"][k] == zen[x]["sheets"][k] for k in groups)):
                    c["sa"].append(f"{x}：片方の段だけの出力が、両方の時と違う")
        c["closed"] = {x: {k: (R[x]["o"] or {}).get("sheets", {}).get(k) for k in KUMI if k not in groups} for x in "ab"}
        yurushi[label] = dict(allow=allow, **c)
    print("nise gate ok")
    # 2. 場合
    mae = json.load(open(kekka)) if tsuzuki else None
    todo = [n for n in names if n not in mae["cases"]] if tsuzuki else (only or names)
    cases, nokori = {}, []
    for na in todo:
        if cpu() > BUDGET:
            nokori.append(na)
            continue
        if na != "zenbu":
            T.tsukuru(na, hs, f"{W}/in/kotei980.json", f"{W}/case")
        R = {x: yomu(x, na, both) for x in "ab"}
        ki_of = (lambda n, na=na: T.BAAI[na][1].get(n, ("", None, None, True))) if na in moto_names else (lambda n: None)
        cases[na] = hikaku(T, R, KUMI, ki_of)
        shutil.rmtree(f"{W}/case/{na}")
    if tsuzuki:
        print("new:", len(cases), "of", len(todo))
        cases = {**mae["cases"], **cases}
        yurushi = mae["yurushi"]
        akeru = mae["akeru"] + akeru
    with open(kekka, "w") as f:
        json.dump(dict(n_moto=len(moto_names), n_extra=len(names) - len(moto_names), akeru=akeru, nokori=nokori, yurushi=yurushi, cases=cases), f, ensure_ascii=False, indent=1)
    print(f"cases: tsukuri {len(moto_names)} + extra {len(names) - len(moto_names)} = {len(names)}, run {len(cases)}, not run {nokori}")
    print("cpu s", round(cpu(), 1))
    print("opened outside / gate anomaly:", akeru or "none")
    for k, v in yurushi.items():
        print(k, {q: v.get(q) for q in ("tomaru", "msg", "sa", "katachi", "sheets", "closed") if q in v})
    print("worst abs max %.3e rel max %.3e" % (max(c["worst_abs"] for c in cases.values()), max(c["worst_rel"] for c in cases.values())))
    for part in ("sa", "ki", "katachi"):
        print("==", part)
        g = collections.defaultdict(list)
        for na, c in cases.items():
            if c[part]:
                g[" | ".join(c[part])[:400]].append(na)
        for k, v in g.items():
            print(f"[{len(v)}] {' '.join(v)}\n    {k}")
        print("n:", sum(bool(c[part]) for c in cases.values()))


def main(repo, oya, kekka, *only):
    W = tempfile.mkdtemp(prefix="awase-work-", dir=oya)
    try:
        run(repo, W, kekka, list(only))
    finally:
        if os.getpid() == MAIN:
            shutil.rmtree(W)


MAIN = os.getpid()
if __name__ == "__main__":
    main(*sys.argv[1:])
