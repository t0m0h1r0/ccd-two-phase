"""#1048 の直し（781a84de）の新しい側：書いたプロセスの見分け。python -I -B sabun_tool.py PR の木 前の版(e99204d8)の木 空の置き場
権限・別の入れ物は、道具の /proc の読みを差し替えて似せる（本物の別の入れ物は使わない）。起こすのは、この試しの python の子だけ。"""
import sys, os, json, subprocess, time, hashlib, builtins
PR, OLD, T = map(os.path.abspath, sys.argv[1:4])
TOOL = PR + "/tools/ops/run_names.py"
sys.path.append(os.path.dirname(TOOL))
import run_names as RN
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.makedirs(T, exist_ok=True)
K = {"M4": ["m1", "m2", "m3"]}
TO = "P 統括"
KIDS = []


def say(tag, *a):
    print(f"[{tag}]", *a, flush=True)


def show(p):
    out = []
    r = RN.show(p, out.append)
    return r, "\n".join(out)


def writer(p, tool=TOOL, body="n.hajime('m1')"):
    """別のプロセスが予定と本の行を書き、生きたまま待つ"""
    code = (f"import sys,time; sys.path.append({os.path.dirname(tool)!r}); import run_names as R\n"
            f"n=R.Namae({p!r}, {K!r}, {TO!r}); {body}; print('ok', flush=True); time.sleep(60)")
    c = subprocess.Popen([sys.executable, "-I", "-B", "-c", code], stdout=subprocess.PIPE, text=True)
    while c.stdout.readline().strip() != "ok":
        pass
    KIDS.append(c)
    return c


def edit(p, **change):
    L = [json.loads(x) for x in open(p, encoding="utf-8")]
    for e in L:
        if e["e"] == "走行中":
            e.update(change)
    open(p, "w", encoding="utf-8").write("".join(json.dumps(e, ensure_ascii=False) + "\n" for e in L))


try:
    p = T + "/a.jsonl"; c = writer(p)
    h = hashlib.sha256(open(p, "rb").read()).hexdigest()
    say("対照 生きた書き手の走行中", show(p))
    say("show は書かない", h == hashlib.sha256(open(p, "rb").read()).hexdigest())

    # 権限が無い：/proc が読めない
    def deny(path, *a, **k):
        if str(path).startswith("/proc/"):
            raise PermissionError(path)
        return builtins.open(path, *a, **k)
    RN.open = deny
    say("権限 /proc が読めない（生きた書き手）", show(p))
    del RN.open

    # 別の入れ物：同じ番号が、こちらでは別のプロセス
    edit(p, start="1")
    say("使い回し／別の入れ物：番号は生きていて刻みが違う", show(p))
    m = RN.Namae(p, K, TO)
    m.tome(["M4"])
    edit(p, start=RN._start(c.pid))
    say("上の後で紙を止め、見分けを元に戻して show", show(p))

    p = T + "/z.jsonl"; c = writer(p)
    c.kill(); time.sleep(.3)
    say("親が回収していない終わったプロセス", show(p))

    # 前の版の記録
    p = T + "/o.jsonl"; c = writer(p, tool=OLD + "/tools/ops/run_names.py")
    say("前の版の記録、書き手は生きている", show(p))
    p = T + "/o2.jsonl"; c = writer(p, tool=OLD + "/tools/ops/run_names.py", body="[(n.hajime(x), n.sumi(x)) for x in ('m1','m2','m3')]")
    say("前の版の記録、全部済み", show(p))

    # 二重の起動：2 本目は m1 を始めていないが tori に入れる（台帳が同じ名を断る形）
    p = T + "/t.jsonl"; c = writer(p)
    m = RN.Namae(p, K, TO)
    say("二重の起動の tori、返り", m.hajimenai(["m2", "m3"], tori=["m1"]))
    say("二重の起動の tori、show（1 本目は m1 を流している）", show(p))

    # 状態の字が壊れたが JSON としては読める行
    p = T + "/e.jsonl"; m = RN.Namae(p, K, TO); m.hajime("m1")
    open(p, "ab").write(b'{"e": "\xe6\xad\xa2\xff", "names": ["m1"]}\n')
    say("知らない状態の行", show(p))

    # 字の途中で切れた行を残した流し直し
    p = T + "/g.jsonl"; m = RN.Namae(p, K, TO); m.hajime("m1")
    open(p, "ab").write('{"e": "済'.encode()[:-1])
    m = RN.Namae(p, K, TO); m.sumi("m1"); m.hajime("m2")
    say("切れた行の後の流し直し", show(p))
    say("記録に渡す行が入る", m.tome(["M4"], tomatta=["m2"])[0] in open(p, encoding="utf-8", errors="replace").read())
    say("記録の欄", sorted({k for x in open(p, encoding="utf-8", errors="replace") if x.endswith("}\n") for k in json.loads(x)}))
finally:
    for c in KIDS:
        c.kill(); c.wait()
