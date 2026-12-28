"""読みの台本 a・b の突き合わせ（作った入力だけ。実の走りの物・本物の門は使わない）。
python -I awase.py <空の置き場（無いこと）>
台本の字は git の版から取り出したまま使う。偽の門を置いた隔離の木で、両方の main を同じ入力に当てる（中で呼ぶ。純な関数の結果だけを覚えて速くする）。
組：A-nama（a の試しの入力のまま）、A-soroe（a の試しの入力の head に T = 1 を足し、cells が替わる場合は記録の cells を状態に合わせた物）、
    B-nama（b の作った入力と、場合ごとの kotei の写しのまま）、B-soroe（kotei の写しを T = 1・4 歩にした物。自分の T を持つ場合はそのまま）、P（実の形の探り）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import io, re, json, math, hashlib, shutil, subprocess, importlib.util, contextlib, types, collections

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(HERE + "/../../..")
VA, VB = "f56d3ff802846e91084b896635ebd846f49450b2", "42d2ca3d0b50361d56b5ea9a0351bcf2f631309c"
VT, VD = "f3e581bf41e6be8f880993bbf08a49eeed3b9954", "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9"
SHEETS = ("S", "MA")


def take(rev, path, to):
    os.makedirs(os.path.dirname(to), exist_ok=True)
    data = subprocess.run(["git", "-C", REPO, "show", f"{rev}:{path}"], capture_output=True, check=True).stdout
    with open(to, "wb") as f:
        f.write(data)


def load(path, name):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def sha(f):
    with open(f, "rb") as h:
        return hashlib.sha256(h.read()).hexdigest()


def read(f):
    with open(f, "rb") as h:
        return h.read()


def put(f, b):
    with open(f, "wb") as h:
        h.write(b)


def main(oki):
    oki = os.path.abspath(oki)
    os.makedirs(oki)
    src, ins, moto = oki + "/src", oki + "/ins", oki + "/moto"
    for f in ("yomi_a.py", "tameshi_a.py"):
        take(VA, "design/checks/980_yomi_a/" + f, f"{src}/a/{f}")
    for f in ("yomi_b.py", "tsukuri_b.py"):
        take(VB, "design/checks/980_yomi_b/" + f, f"{src}/b/{f}")
    for f in ("ba.py", "a14.py", "curve.py", "t4.py"):
        take(VD, "crest/step/" + f, f"{moto}/{f}")
    take(VD, "design/checks/980_dai/bn980.py", moto + "/bn980.py")
    take(VD, "design/checks/980_dai/kotei980.json", ins + "/kotei980.json")
    take(VT, "design/checks/980_LINES.md", ins + "/980_LINES.md")
    os.environ["PATH"] = "/nai"                    # この先は git も gh も見つからない
    kotei, table = ins + "/kotei980.json", ins + "/980_LINES.md"
    print("版の照らし：hyou.SM と表の SHA-256", json.load(open(kotei))["hyou"]["SM"]["v"] == sha(table))

    mods, memo, tally, diffs, cases = {}, {}, collections.Counter(), [], collections.Counter()
    cur = dict(tree=None, checked=False)
    zettai = {}                                    # 絶対 1e-12 だけで合うとした欄：(組, 欄の種) -> [件, 相対の差の最大, 場合]

    def modules():
        """今の木の 2 本を読む"""
        tree = cur["tree"]
        if mods.get("tree") == tree:
            return
        os.makedirs(tree + "/design/checks/980_yomi_b", exist_ok=True)
        shutil.copy(src + "/b/yomi_b.py", tree + "/design/checks/980_yomi_b/yomi_b.py")
        A = load(tree + "/design/checks/980_yomi_a/yomi_a.py", "yomi_a_awase")
        B = load(tree + "/design/checks/980_yomi_b/yomi_b.py", "yomi_b_awase")
        cq0, bn0 = A.curve_quantities, A.bn_value

        def stamp(d):
            return tuple(sorted((e.name, e.stat().st_size, e.stat().st_mtime_ns) for e in os.scandir(d) if e.name.endswith(".npz")))

        def cq(d, C, areas):
            k = ("cq", d, stamp(d), C["M"], C["R"], tuple(areas))
            if k not in memo:
                memo[k] = cq0(d, C, areas)
            return memo[k]

        def bn(c, g):
            k = ("bnA", c.tobytes(), g)
            if k not in memo:
                memo[k] = bn0(c, g)
            return memo[k]
        A.curve_quantities, A.bn_value = cq, bn

        def pure(name):
            f = getattr(B, name)

            def g(*a):
                k = (name,) + tuple(v.tobytes() if hasattr(v, "tobytes") else v for v in a)
                if k not in memo:
                    memo[k] = f(*a)
                return memo[k]
            setattr(B, name, g)
        for n in ("atsuryoku", "katachi", "menseki", "BN"):
            pure(n)
        npz0 = B.npz

        def npz(f, *na):
            if not os.path.isfile(f):
                return npz0(f, *na)
            s = os.stat(f)
            k = ("npz", f, s.st_size, s.st_mtime_ns) + na
            if k not in memo:
                memo[k] = npz0(f, *na)
            return memo[k]
        B.npz = npz
        mods.update(tree=tree, A=A, B=B)

    def call(which, dan, kz, out):
        """台本の main を中で呼ぶ。(符号, 出力 | None, 断りの字)"""
        for f in (out, out + ".shousai.json"):
            if os.path.exists(f):
                os.remove(f)
        err, code = "", 0
        with contextlib.redirect_stdout(io.StringIO()):
            try:
                mods[which].main(dan, kz, table, out)
            except SystemExit as e:
                err, code = str(e), 1
            except Exception as e:                  # 台本が落ちる形も違いに数える
                err, code = "落ちた：" + type(e).__name__ + ": " + str(e)[:200], 2
        return code, json.load(open(out)) if os.path.exists(out) else None, err

    def compare(group, label, oa, ob, out_b):
        cases[group] += 1

        def diff(where, field, a, b, wake=""):
            diffs.append(dict(group=group, case=label, where=where, field=field, a=a, b=b, wake=wake))

        def same(where, field, a, b, wake="", exact=True):
            tally[group] += 1
            if a is None or b is None or exact or isinstance(a, bool):
                if a != b or type(a) is not type(b):
                    diff(where, field, a, b, wake)
            elif not math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-12):
                diff(where, field, a, b, wake)
            elif not math.isclose(a, b, rel_tol=1e-6):
                z = zettai.setdefault((group, field), [0, 0.0, set()])
                z[0] += 1
                z[1] = max(z[1], abs(a - b) / max(abs(a), abs(b)))
                z[2].add(label)
        if oa is None or ob is None:
            tally[group] += 1
            if (oa is None) != (ob is None):
                diff("-", "出力の有無", oa is not None, ob is not None)
            return
        sai = json.load(open(out_b + ".shousai.json"))
        for k in ("hyou_sha256", "kotei_sha256"):
            same("inputs", k, oa["inputs"][k], ob["inputs"][k])
        if set(oa["runs"]) != set(ob["runs"]):
            diff("runs", "走りの名", sorted(oa["runs"]), sorted(ob["runs"]))
        if set(oa["sheets"]) != set(ob["sheets"]):
            diff("sheets", "紙の名", sorted(oa["sheets"]), sorted(ob["sheets"]))
        for n in sorted(set(oa["runs"]) & set(ob["runs"])):
            x, y = oa["runs"][n], ob["runs"][n]
            sheet = "MA" if n.startswith("MA") else "S"
            why_a = next((p for p in oa["sheets"][sheet]["note"].split("：", 1)[-1].split("／") if p.startswith(n)), "") if not x["complete"] else ""
            wake = f"a[{why_a}] b[{'・'.join(sai.get(n, {}).get('wake', []))}]"
            same(n, "hyou_ok", x["hyou_ok"], y["hyou_ok"], wake)
            same(n, "complete", x["complete"], y["complete"], wake)
            if x["complete"] != y["complete"]:      # 片方だけ読めた走りは、ほかの欄は数えない
                continue
            for k in x["lines"]:
                same(n, f"線{k}.pass", x["lines"][k]["pass"], y["lines"][k]["pass"], wake)
                same(n, f"線{k}.worst", x["lines"][k]["worst"], y["lines"][k]["worst"], wake, exact=False)
            for k in ("F", "ident_dn_max", "p_RA_max", "p_nominalR_max"):
                same(n, k, x[k], y[k], wake, exact=False)
        for s in SHEETS:
            if s in oa["sheets"] and s in ob["sheets"]:
                for k in ("row", "word"):
                    same("sheet " + s, k, oa["sheets"][s][k], ob["sheets"][s][k], f"a[{oa['sheets'][s]['note'][:160]}] b[{ob['sheets'][s]['note'][:160]}]")

    def both(group, label, dan, kz):
        ca, oa, ea = call("A", dan, kz, oki + "/out_a.json")
        cb, ob, eb = call("B", dan, kz, oki + "/out_b.json")
        compare(group, label, oa, ob, oki + "/out_b.json")
        for c, e, w in ((ca, ea, "a"), (cb, eb, "b")):
            if c == 2:
                diffs.append(dict(group=group, case=label, where="-", field="落ちた " + w, a=e if w == "a" else "", b=e if w == "b" else "", wake=""))
        return ca, oa, ea

    def check_fake():
        """偽の門が使われる事を、比べる前に確かめる（木ごと）"""
        ops = cur["tree"] + "/tools/ops"
        allow = read(ops + "/allow.txt")
        put(ops + "/allow.txt", b"")
        calls = ops + "/calls.txt"
        for which in "AB":
            if os.path.exists(calls):
                os.remove(calls)
            code, o, err = call(which, oki + "/nai", kotei, oki + "/out_x.json")
            text = read(calls).decode() if os.path.exists(calls) else ""
            # b は偽の門の断りを自分の字にまとめるので、偽の門が書く呼ばれた記録で見る
            ok = code == 1 and o is None and text.count("FAKE ") == 2 and ("FAKE-GATE" in err or which == "B")
            print(f"偽の門が使われる（{which}、全部断る設定）：", ok)
            if not ok:
                raise SystemExit("偽の門が使われていない：止める " + err)
        os.remove(calls)
        put(ops + "/allow.txt", allow)
        cur["checked"] = True

    # ---- A の試しの入力
    for group in ("A-nama", "A-soroe"):
        TA = load(src + "/a/tameshi_a.py", "tameshi_a_" + group)
        wa = f"{oki}/w-{group}"
        cur.update(tree=wa + "/tree", checked=False)
        if group == "A-soroe":
            def soroe_write(dan1, name, sp, meta, head_edit=None, rows_edit=None, _w=TA.write_run, **kw):
                start = sp.get("cells_from")

                def rows(r, start=start, rows_edit=rows_edit):
                    if start is not None:
                        for q in r:
                            if "rec" in q and q["rec"]["k"] >= start:
                                q["rec"]["cells"] = [1, 0]
                    return rows_edit(r) if rows_edit else r
                return _w(dan1, name, sp, meta, head_edit={"T": 1.0, **(head_edit or {})}, rows_edit=rows, **kw)
            TA.write_run = soroe_write

        def fake_run(cmd, _g=group, **kw):
            label = sys._getframe(1).f_locals.get("label", "?")
            dan, kz, out = cmd[3], cmd[4], cmd[6]
            modules()
            if not cur["checked"]:
                check_fake()
            calls = cur["tree"] + "/tools/ops/calls.txt"
            had = read(calls) if os.path.exists(calls) else b""
            code, o, err = call("A", dan, kz, out)
            after = read(calls) if os.path.exists(calls) else had
            cb, ob, eb = call("B", dan, kz, oki + "/out_b.json")
            compare(_g, label, o, ob, oki + "/out_b.json")
            if cb == 2:
                diffs.append(dict(group=_g, case=label, where="-", field="落ちた b", a="", b=eb, wake=""))
            put(calls, after)
            return types.SimpleNamespace(returncode=code, stderr=err, stdout="")

        TA.subprocess = types.SimpleNamespace(run=fake_run)
        rc = TA.main(wa, kotei, table, True)
        print(group, "：a の試しの符号", rc)

    # ---- B の作った入力
    put(cur["tree"] + "/tools/ops/allow.txt", b"980-S-dan1 980-M4abc-dan1")
    sys.path.insert(0, src + "/b")
    TS = load(src + "/b/tsukuri_b.py", "tsukuri_b_awase")
    TS.moto(moto)
    hs = sha(table)
    utsushi = TS.kotei_utsushi

    def utsushi1(k, saki, **kw):
        return utsushi(k, saki, **(kw or dict(T=1.0, tau_h2=144)))

    for group, fn in (("B-nama", utsushi), ("B-soroe", utsushi1)):
        TS.kotei_utsushi = fn
        for na in TS.BAAI:
            TS.tsukuru(na, hs, kotei, f"{oki}/{group}")
            both(group, na, f"{oki}/{group}/{na}/dan1", f"{oki}/{group}/{na}/kotei980.json")
            shutil.rmtree(f"{oki}/{group}/{na}")
        print(group, "場合", len(TS.BAAI))

    # ---- 実の形の探り（run980・kn980・gate980・dan980 の字から）
    TS.kotei_utsushi = utsushi1
    A_ = "MA_l_24_1"

    def rec(J, k):
        return next(q["rec"] for q in J if q.get("rec", {}).get("k") == k)

    def extras(J):
        J[0]["head"].update(kazu=None, notes={"uzu_heikin": [0., 0.]})
        for q in J:
            if "rec" in q and q["rec"]["k"]:
                q["rec"]["stop"].update(curve_it=[1e-3, 1e-14], theta_it=[[1e-12, 1e-17]])
                q["rec"].update(e_L=math.nan, e_H=math.inf)
        i = next(i for i, q in enumerate(J) if q.get("rec", {}).get("k") == 2)
        J[i + 1:i + 1] = [dict(paused=2, secs=1., cpu=1., peak_GB=.5, E_next=[0., 0.]), dict(resumed=2)]

    def visc_neg(J):
        rec(J, 2)["E_step"]["visc"] = -1e-30

    def l_jump(J):
        r = rec(J, 2)
        r["kn"]["L1"] += 1e-4
        r["dsurf"] = r["kn"]["sg"] * (r["kn"]["L1"] - r["kn"]["L0"])

    def t_dake(J):
        J[0]["head"]["T"] = 2.0

    probes = [("tomete-tsuzuketa", "S0_l_24_1", extras), ("tomete-tsuzuketa-M", A_, extras),
              ("visc-fu-S", "S0_l_24_1", visc_neg), ("visc-fu-M", A_, visc_neg), ("L-tobi-M", A_, l_jump), ("head-T-dake", "S0_l_24_1", t_dake)]
    for label, name, f in probes:
        TS.BAAI["p"] = ({name: lambda q, f=f: q.ato.append(f)}, {}, {})
        TS.tsukuru("p", hs, kotei, oki + "/P")
        both("P", label, oki + "/P/p/dan1", oki + "/P/p/kotei980.json")
        a, b = json.load(open(oki + "/out_a.json")), json.load(open(oki + "/out_b.json"))
        print("探り", label, "complete", a["runs"][name]["complete"], b["runs"][name]["complete"])
        shutil.rmtree(oki + "/P")

    put(oki + "/kekka.json", json.dumps(dict(tally=tally, cases=cases, diffs=diffs), ensure_ascii=False).encode())
    print("絶対 1e-12 だけで合うとした欄（組・欄：件、相対の差の最大、場合の数、例の場合）")
    for (group, field), (c, m, ls) in sorted(zettai.items()):
        print(f"  {group} | {field} | {c} 件 | {m:.2e} | {len(ls)} 場合 | {sorted(ls)[:4]}")
    print("呼んだ組の数", dict(cases), "計", sum(cases.values()))
    print("比べた欄の数", dict(tally), "計", sum(tally.values()))
    n = collections.Counter(d["group"] for d in diffs)
    print("違いの数", dict(n), "計", len(diffs))
    agg = collections.defaultdict(list)
    for d in diffs:
        wake = re.sub(r"(S[0-2]|MA)_[lh]_24_[123]", "@", d["wake"]) if d["field"] in ("hyou_ok", "complete") else ""
        agg[(d["group"], d["field"], wake[:170])].append(d)
    print("--- まとめ（組・欄・訳：件、場合の数、例）")
    for (group, field, wake), v in sorted(agg.items()):
        e = v[0]
        print(f"{group} | {field} | {len(v)} 件 {len({d['case'] for d in v})} 場合 | {wake} | 例 {e['case']} {e['where']} a={str(e['a'])[:90]} b={str(e['b'])[:90]}")
        if group.endswith("soroe") or group == "P":
            for d in v:
                print("    ", d["case"], "|", d["where"], "|", d["field"], "| a", str(d["a"])[:40], "| b", str(d["b"])[:40])


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("使い方：awase.py <空の置き場>")
    main(sys.argv[1])
