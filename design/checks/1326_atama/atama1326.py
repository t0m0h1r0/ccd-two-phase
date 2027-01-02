"""#1326：まだ読んでいない判定用の走りの、頭の版と設定を、固定した物と照らす。
読むのは、各走りの log の 1 行目（head）と deguchi.json の commit の欄だけ。出すのは、本数と、違った欄の名・走りの名だけ（欄の中身は出さない）。
python -I -B atama1326.py ATAMA_DIR 走りの置き場の親 公開のリポジトリの写し 組 走り...
python -I -B atama1326.py ATAMA_DIR --tameshi        ATAMA_DIR は #1303 の atama.py（90409ded）の置き場"""
import hashlib, json, os, sys
sys.path.insert(0, sys.argv[1])
import atama as A

# 組：走りの版, 固定の表の commit, 表の道, 置き場, ten, 格子 -> 歩の数
GUMI = {"G7 段 2": ("1ac5b3661cbaa6545c041132f07030537a9f6276", "ea294080186557580102c8af618acd27bfdeb43c",
                   "design/checks/980_LINES_G7_256.md", "G7_256b/hon", 256, {36: 720}),
        "重い W 段 1": ("dfb52b5f117d8023c27ee6a910149877f54c8acd", "f02234a8672d408ecd2569a40c387ce7d24baaec",
                    "design/checks/980_LINES_Wh_256.md", "Wh_256/hon", 256, {48: 480}),
        "重い W 段 2": ("dfb52b5f117d8023c27ee6a910149877f54c8acd", "f02234a8672d408ecd2569a40c387ce7d24baaec",
                    "design/checks/980_LINES_Wh_256.md", "Wh_256/hon", 256, {48: 480}),
        "B": ("dfb52b5f117d8023c27ee6a910149877f54c8acd", "f02234a8672d408ecd2569a40c387ce7d24baaec",
              "design/checks/980_LINES_B_256.md", "B_256/hon", 256, {48: 480}),
        "S 段 4": ("518dbfa25892275e9ebfa3f620d37662d68449bc", "f3e581bf41e6be8f880993bbf08a49eeed3b9954",
                  "design/checks/980_LINES.md", "S_dan4/hon", 64, {48: 1280}),
        "M4 段 3": ("242c7efd8fe4379ca98ec1edf45500895c6a62a0", "cda161667c80a5208f7cf85c57c653155624541b",
                   "design/checks/980_LINES_M4_256.md", "M4_256/hon", 256, {48: 1280})}
FILES = 17


def settei(head, name, ten, ayumi):
    """名と固定の表から決まる欄のうち、違う欄の名。名の 5 つ目（_60 など）は、刻みを替えた本の歩の数"""
    a = name.split("_"); kind, drop, n, pos = a[0], a[1], int(a[2]), a[3]
    nc = 2 * n // 3
    kitai = dict(name=name, kind=kind, drop=drop, pos=pos, N=n, Nc=nc, ten=ten, NTH=ten * nc, kn=True)
    ng = [k for k, v in kitai.items() if type(head.get(k)) is not type(v) or head.get(k) != v]
    try:
        s = head["T"] / head["tau"]
        if abs(s - (int(a[4]) if len(a) > 4 else ayumi[n])) > 1e-6: ng.append("歩の数(T/tau)")
    except (KeyError, TypeError, ZeroDivisionError):
        ng.append("歩の数(T/tau)")
    return ng


def terasu(head, commit, name, ver, ten, ayumi, na_ki, blob, hsha):
    """違った欄の名の組と、木に無い名の組。head の 17 ファイル・hyou・notes・commit・設定"""
    n, chigau, nai, h, notes = A.terasu(head, na_ki, blob, hsha)
    ng = [f"file:{f}" for f in chigau] + settei(head, name, ten, ayumi)
    if n != FILES: ng.append("ファイルの数")
    if h != "同じ": ng.append("hyou")
    ng += [f"notes:{k}" for k, v in notes.items() if v == "違う"]
    if not (isinstance(commit, str) and len(commit) >= 8 and ver.startswith(commit)): ng.append("commit")
    nai = list(nai) + [f"notes:{k}" for k, v in notes.items() if v == "名が木に無い"]
    return ng, nai


def hashiru(oya, repo, gumi, hon):
    ver, hver, hmichi, oki, ten, ayumi = GUMI[gumi]
    na_ki, memo = A.ki(repo, ver), {}
    def blob(p):
        if p not in memo: memo[p] = A.sha(A.git(repo, "show", f"{ver}:{p}"))
        return memo[p]
    hsha = A.sha(A.git(repo, "show", f"{hver}:{hmichi}"))
    chigau, nai, yomenai, mada = {}, {}, [], []
    for x in hon:
        d = os.path.join(oya, oki, x)
        try:
            with open(os.path.join(d, "log")) as f: head = json.loads(f.readline())["head"]
            g = os.path.join(d, "deguchi.json")
            if os.path.exists(g):
                with open(g) as f: commit = json.load(f).get("commit")
            else: commit = ver; mada.append(x)      # 門の前：commit の欄はまだ無い。頭の他の欄だけを照らし、名を commit_mada に出す
            ng, m = terasu(head, commit, x, ver, ten, ayumi, na_ki, blob, hsha)
        except (OSError, ValueError, KeyError, AttributeError, TypeError, IndexError):
            yomenai.append(x); continue
        for k in ng: chigau.setdefault(k, []).append(x)
        for k in m: nai.setdefault(k, []).append(x)
    return dict(gumi=gumi, ver=ver, hyou=f"{hver[:8]}:{hmichi}", hyou_sha256=hsha, hashiri=len(hon), yomenai=yomenai, commit_mada=mada,
                chigau=chigau, ki_ni_nai=nai)


def tameshi():
    sha = A.sha
    files = {f"f{i}.py": sha(str(i).encode()) for i in range(FILES)}
    na_ki = {f: [f] for f in files}; blob = files.__getitem__; h = sha(b"hyou"); ver = "a" * 40
    name = "P0_h_36_1"
    moto = dict(name=name, kind="P0", drop="h", pos="1", N=36, Nc=24, ten=256, NTH=6144, kn=True, T=7.2, tau=0.01,
                hyou=h, notes=[], sha256=files)
    rei = [("全部同じ", {}, ver[:8], [], []),
           ("ten", {"ten": 64}, ver, ["ten"], []),
           ("格子", {"N": 24}, ver, ["N"], []),
           ("位置の型", {"pos": 1}, ver, ["pos"], []),
           ("滴", {"drop": "l"}, ver, ["drop"], []),
           ("歩の数", {"tau": 0.02}, ver, ["歩の数(T/tau)"], []),
           ("kn", {"kn": False}, ver, ["kn"], []),
           ("hyou", {"hyou": sha(b"x")}, ver, ["hyou"], []),
           ("中身", {"sha256": {**files, "f0.py": sha(b"x")}}, ver, ["file:f0.py"], []),
           ("16 本", {"sha256": {k: v for k, v in files.items() if k != "f0.py"}}, ver, ["ファイルの数"], []),
           ("木に無い名", {"sha256": {**{k: v for k, v in files.items() if k != "f0.py"}, "z.py": h}}, ver, [], ["z.py"]),
           ("notes", {"notes": {"w": {"f0.py": sha(b"x")}}}, ver, ["notes:/w/f0.py"], []),
           ("commit が違う", {}, "b" * 40, ["commit"], []),
           ("commit が無い", {}, None, ["commit"], [])]
    bad = 0
    for na, kae, c, ng_k, nai_k in rei:
        q = terasu({**moto, **kae}, c, name, ver, 256, {36: 720}, na_ki, blob, h); ok = q == (ng_k, nai_k); bad += not ok
        print("OK" if ok else "NG", na, "" if ok else q)
    print(f"{len(rei)} rows, {bad} bad"); return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[2:] == ["--tameshi"]: raise SystemExit(tameshi())
    oya, repo, gumi, *hon = sys.argv[2:]
    print(json.dumps(hashiru(oya, repo, gumi, hon), ensure_ascii=False))
