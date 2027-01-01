"""#1303：読み終えた判定用の走りの頭の版と SHA-256 が、固定した版の中身と同じかを照らす。
読むのは、各走りの log の 1 行目（head）の sha256・hyou・notes の 64 桁の字と、deguchi.json の commit の欄だけ。ほかの欄は出さない。
python -I -B atama.py 走りの置き場の親 公開のリポジトリの写し   ／   python -I -B atama.py --tameshi"""
import hashlib, json, os, re, subprocess, sys, tempfile

M = lambda k, ds, ss: [f"{k}_{d}_{s}" for s in ss for d in ds]
GUMI = [  # 組, 走りの版, 固定の表の commit, 表の道, 置き場, 走り
    ("M4 段 1", "242c7efd8fe4379ca98ec1edf45500895c6a62a0", "cda161667c80a5208f7cf85c57c653155624541b", "design/checks/980_LINES_M4_256.md", "M4_256/hon", ["MA_l_24_1", "MA_h_24_1"]),
    ("M4 段 2", "242c7efd8fe4379ca98ec1edf45500895c6a62a0", "cda161667c80a5208f7cf85c57c653155624541b", "design/checks/980_LINES_M4_256.md", "M4_256/hon",
     ["MA_h_36_2", "MA_l_36_1", "MA_h_36_1", "MA_l_36_2", "MA_l_36_3", "MA_h_36_3", "MC_l_36_1", "MC_h_36_1"]),
    ("M4 の d", "827f41410103afb1b12e9bae06619cd79c38b43e", "5085c57baeff86bb292e09b184e67c7971ea7cf8", "design/checks/980_LINES_M4_d.md", "M4d_256c/hon", ["MD_l_36_1", "MD_h_36_1"]),
    ("G7 段 1", "1ac5b3661cbaa6545c041132f07030537a9f6276", "ea294080186557580102c8af618acd27bfdeb43c", "design/checks/980_LINES_G7_256.md", "G7_256b/hon", ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"]),
    ("波 W（軽）段 1", "f14db4ffaba82f4ad487ba5900d69b877bec9f41", "ec57618c49f8af9b0fc9b3236569455dbcfa151c", "design/checks/980_LINES_W_light_256.md", "W_light_256/hon", ["W_l_24_1", "W_l_36_1"]),
    ("波 W（軽）段 2", "f14db4ffaba82f4ad487ba5900d69b877bec9f41", "ec57618c49f8af9b0fc9b3236569455dbcfa151c", "design/checks/980_LINES_W_light_256.md", "W_light_256/hon",
     [f"W_l_48_{p}{s}" for s in ("_60", "_120", "_240", "") for p in "123"]),
    ("重い W 段 1", "dfb52b5f117d8023c27ee6a910149877f54c8acd", "f02234a8672d408ecd2569a40c387ce7d24baaec", "design/checks/980_LINES_Wh_256.md", "Wh_256/hon",
     [f"W_h_48_1{s}" for s in ("_60", "_120", "_240", "")]),
]
HEX = re.compile(r"[0-9a-f]{64}")
sha = lambda b: hashlib.sha256(b).hexdigest()


def git(repo, *a):
    return subprocess.run(["git", "-C", repo, *a], capture_output=True, check=True).stdout


def ki(repo, ver):
    """版の木の全部のファイル：名（basename）→ 道の組"""
    out = {}
    for p in git(repo, "ls-tree", "-r", "--name-only", ver).decode().splitlines():
        out.setdefault(os.path.basename(p), []).append(p)
    return out


def moji(x, michi=""):
    """入れ子の中の 64 桁の字を (道, 字) で"""
    if isinstance(x, dict):
        for k, v in x.items(): yield from moji(v, f"{michi}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x): yield from moji(v, f"{michi}/{i}")
    elif isinstance(x, str) and HEX.fullmatch(x):
        yield michi, x


def terasu(head, na_ki, blob_sha, hyou_sha):
    """(照らした数, 違う名, 木に無い名, hyou, notes の道ごとの語)"""
    chigau, nai, n = [], [], 0
    for f, v in head["sha256"].items():
        n += 1
        if f not in na_ki: nai.append(f)
        elif v not in {blob_sha(p) for p in na_ki[f]}: chigau.append(f)
    h = "無し" if not head.get("hyou") else "同じ" if head["hyou"] == hyou_sha else "違う"
    notes = {}
    for michi, v in moji(head.get("notes")):
        na = os.path.basename(michi)
        notes[michi] = ("同じ" if v in {blob_sha(p) for p in na_ki[na]} else "違う") if na in na_ki else "名が木に無い"
    return n, chigau, nai, h, notes


def hashiru(oya, repo):
    memo, out = {}, []
    for gumi, ver, hver, hmichi, oki, na in GUMI:
        na_ki = ki(repo, ver)
        def blob(p, ver=ver):
            if (ver, p) not in memo: memo[ver, p] = sha(git(repo, "show", f"{ver}:{p}"))
            return memo[ver, p]
        hsha = sha(git(repo, "show", f"{hver}:{hmichi}"))
        g = dict(gumi=gumi, ver=ver, hyou=f"{hver[:8]}:{hmichi}", hyou_sha256=hsha, hashiri=len(na), yomenai=[], files=set(), n=0, chigau={}, nai=set(), hyou_go={}, notes={}, commit={})
        for x in na:
            d = os.path.join(oya, oki, x)
            try:
                with open(os.path.join(d, "log")) as f: head = json.loads(f.readline())["head"]
                n, chigau, nai, h, notes = terasu(head, na_ki, blob, hsha)
            except (OSError, ValueError, KeyError):
                g["yomenai"].append(x); continue
            g["n"] += n; g["files"] |= set(head["sha256"]); g["nai"] |= set(nai)
            for f in chigau: g["chigau"].setdefault(f, []).append(x)
            g["hyou_go"][h] = g["hyou_go"].get(h, 0) + 1
            for k, v in notes.items(): g["notes"].setdefault(k, {}).setdefault(v, 0); g["notes"][k][v] += 1
            try:
                c = json.load(open(os.path.join(d, "deguchi.json"))).get("commit")
                c = "無し" if not c else "同じ" if ver.startswith(c) and len(c) >= 8 else "違う"
            except (OSError, ValueError, AttributeError):
                c = "deguchi.json が読めない"
            g["commit"][c] = g["commit"].get(c, 0) + 1
        g["files"] = sorted(g["files"]); g["nai"] = sorted(g["nai"])
        out.append(g)
    return out


def tameshi():
    ki_ = {"a.py": ["x/a.py"], "b.py": ["x/b.py", "y/b.py"]}
    blob = {"x/a.py": sha(b"a"), "x/b.py": sha(b"b1"), "y/b.py": sha(b"b2")}.__getitem__
    h = sha(b"hyou")
    rei = [("全部同じ", {"sha256": {"a.py": sha(b"a"), "b.py": sha(b"b2")}, "hyou": h}, (2, [], [], "同じ", {})),
           ("中身が違う", {"sha256": {"a.py": sha(b"x")}, "hyou": h}, (1, ["a.py"], [], "同じ", {})),
           ("木に無い名", {"sha256": {"c.py": sha(b"a")}, "hyou": h}, (1, [], ["c.py"], "同じ", {})),
           ("表が違う・無い", {"sha256": {}, "hyou": sha(b"x")}, (0, [], [], "違う", {})),
           ("notes の中の字", {"sha256": {}, "notes": {"wb980": {"a.py": sha(b"a"), "b.py": sha(b"z"), "q": sha(b"a")}}},
            (0, [], [], "無し", {"/wb980/a.py": "同じ", "/wb980/b.py": "違う", "/wb980/q": "名が木に無い"}))]
    ng = 0
    for na, head, kitai in rei:
        q = terasu(head, ki_, blob, h); ok = q == kitai; ng += not ok
        print("OK" if ok else "NG", na, "" if ok else q)
    print(f"{len(rei)} rows, {ng} bad"); return 1 if ng else 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--tameshi"]: raise SystemExit(tameshi())
    print(json.dumps(hashiru(sys.argv[1], sys.argv[2]), ensure_ascii=False, indent=1))
