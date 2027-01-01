"""yomi.py の試し：作った記録だけ。本物の走りの置き場・main の許し・固定した SHA-256 の表は読まない（許しは偽の関数、表は作る）。外れが 1 つでも在れば終了 1。"""
import hashlib, json, math, os, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yomi as Y

A0 = .2
HYO = "0"*40
NG = []


def check(ok, what):
    print(("ok  " if ok else "NG  ") + what)
    ok or NG.append(what)


def make(name, dual=None, diff=0.0):
    """作った記録の行の並び。1 歩の dual_e は既定で線の半分、面積の外れは diff。"""
    kind, drop, _, pos = name.split("_")
    dual = Y.LINE/2 if dual is None else dual
    light, heavy = 1.0, 1000.0
    head = dict(name=name, kind=kind, drop=drop, pos=pos, kn=True, N=36, M=720, T=1.0, tau=1.0/720,
                rL=light if drop == "l" else heavy, rH=heavy if drop == "l" else light,
                muL=.01 if drop == "l" else 1.0, muH=1.0 if drop == "l" else .01, CQ=.01, DEEP=0, sha256={})
    rows = [dict(head=head), dict(lines=dict(solve=Y.LINE), CQ=.01), dict(rec=dict(k=0, area=A0))]
    rows += [dict(rec=dict(k=k, area=A0 + diff, kn=dict(dual_e=dual), stop=dict(solve=dual))) for k in range(1, 721)]
    return rows + [dict(done=True)]


def run(edit=None, target="S3_l_36_1", sha=None, **kw):
    """4 本を作って読む。edit(rows) は target の 1 本だけを壊す。SHA-256 の表は作った記録から取る。
    sha(lines) は表の行を壊す（None を返せば表を置かない）。戻り：(出口, runs)。開かなければ runs は None。"""
    with tempfile.TemporaryDirectory() as tmp:
        dirs, lines = [], []
        for name in Y.NAMES:
            d = os.path.join(tmp, name)
            os.mkdir(d)
            rows = make(name, **kw)
            if edit and name == target:
                rows = edit(rows)
            if rows is not None:
                with open(os.path.join(d, "log"), "w") as f:
                    f.writelines((r if isinstance(r, str) else json.dumps(r)) + "\n" for r in rows)
            dirs.append(d)
            digest = "-"
            if rows is not None:
                with open(os.path.join(d, "log"), "rb") as f:
                    digest = hashlib.sha256(f.read()).hexdigest()
            lines.append("%s %s" % (name, digest))
        if sha:
            lines = sha(lines)
        table = os.path.join(tmp, "kiroku_sha256.txt")
        if lines is not None:
            with open(table, "w") as f:
                f.writelines(s + "\n" for s in lines)
        got = []
        code = Y.main(["--hiraku", "--hyo", HYO, *dirs], gate=lambda h: "nise", out=got.append, sha_list=table)
        return code, None if code == 2 else json.loads(got[0])["runs"]


def ochiru(edit, what, why):
    """落ちるべき形：壊した 1 本だけが、その訳で読めない。ほかの 3 本は読める。"""
    code, runs = run(edit)
    bad = [n for n in Y.NAMES if "yomenai" in runs[n]]
    check(code == 3 and bad == ["S3_l_36_1"] and why in runs["S3_l_36_1"]["yomenai"], "落ちる：" + what)


def at(i, fn):
    def edit(rows):
        fn(rows[i])
        return rows
    return edit


def rec(k, fn):
    return at(k + 2, lambda r: fn(r["rec"]))


def head(**kw):
    return at(0, lambda r: r["head"].update(kw))


def main():
    h4 = 36.0**-4
    check(Y.MEYASU == .1*h4 and math.isclose(Y.LINE*720, .01*h4, rel_tol=1e-12), "定数：目安と線")

    code, runs = run()
    r = runs["MC_l_36_1"]
    check(code == 0 and all("yomenai" not in x for x in runs.values()), "鳴らない：作ったとおりの記録")
    check(math.isclose(r["bai"]["Q3"], .05, rel_tol=1e-9) and r["values"]["Q8"] == 0, "③ は目安の .05 倍、⑧ は 0")
    check(r["go"]["Q3"] == Y.W_LINE and r["go"]["Q8"] == "この評価で 0" and r["go"]["wa"] == Y.W_WA, "語：③ は線の数、⑧ は 0、和は語を付けない")

    code, runs = run(dual=Y.LINE)
    check(code == 0 and runs["MC_h_36_1"]["go"]["Q3"] == Y.W_LINE, "鳴らない：全歩が線ちょうど")

    def restart(rows):
        return rows[:100] + [dict(paused=97), dict(resumed=97)] + rows[100:]
    code, _ = run(restart)
    check(code == 0, "鳴らない：止めて続けた行が在る")

    code, runs = run(diff=1e-15)
    r = runs["S3_h_36_1"]
    check(code == 0 and 0 < r["values"]["Q8"] < Y.Q8_UE and r["go"]["Q8"] == "見込みの大きさの内" and r["go"]["wa"] == Y.W_WA, "語：見込みの大きさの内")

    code, runs = run(diff=3e-15)
    r = runs["S3_h_36_1"]
    check(code == 0 and math.isclose(r["values"]["Q8"], 720*3e-15, rel_tol=.05) and r["go"]["Q8"].startswith("見込みより大きい") and "超えた" not in r["go"]["Q8"] and r["go"]["wa"] == Y.W_WA, "語：見込みより大きいが目安の内")

    code, runs = run(diff=-1e-10)
    r = runs["S3_h_36_1"]
    check(code == 0 and math.isclose(r["bai"]["Q8"], 720e-10/(.1*h4), rel_tol=1e-3) and "超えた" in r["go"]["Q8"] and r["go"]["wa"] == Y.W_WA_KOE and r["go"]["Q3"] == Y.W_LINE, "語：⑧ だけで目安を超える、和も超える（負の差は絶対値）")
    check(Y.word("Q3", 2*Y.MEYASU) == Y.W_WAKARAN and Y.word("wa", 2*Y.MEYASU) == Y.W_WAKARAN, "語：超えた代理は分からない")
    check(math.isclose(r["values"]["wa"], r["values"]["Q3"] + r["values"]["Q8"], rel_tol=1e-15), "2 項の和")

    code, runs = run(diff=.97*Y.MEYASU/720)
    r = runs["S3_h_36_1"]
    check(code == 0 and r["values"]["Q8"] < Y.MEYASU < r["values"]["wa"] and r["go"]["wa"] == Y.W_WAKARAN, "語：⑧ は目安の内で和だけ超える時は分からない")

    ochiru(lambda rows: None, "記録が無い", "読めない")
    ochiru(lambda rows: rows + ["{"], "壊れた行", "読めない")
    ochiru(lambda rows: rows[:-1], "done が無い", "done")
    ochiru(lambda rows: rows + [dict(died=9, why="x")], "died", "died")
    ochiru(lambda rows: rows[:402] + rows[403:], "歩が欠ける", "欠けか重なり")
    ochiru(lambda rows: rows[:402] + rows[401:], "歩が重なる", "欠けか重なり")
    ochiru(lambda rows: rows[:-2] + rows[-1:], "終わりの歩が無い", "欠けか重なり")
    ochiru(rec(5, lambda r: r.pop("kn")), "kn が無い", "dual_e")
    ochiru(rec(5, lambda r: r.pop("stop")), "stop が無い", "stop.solve")
    ochiru(rec(5, lambda r: r.pop("area")), "area が無い", "area")
    ochiru(rec(0, lambda r: r.pop("area")), "歩 0 の area が無い", "歩 0")
    ochiru(rec(720, lambda r: r["kn"].update(dual_e=float("nan"))), "非数", "有限")
    ochiru(rec(1, lambda r: r.update(area=float("inf"))), "無限大", "有限")
    ochiru(rec(7, lambda r: r["kn"].update(dual_e=-1e-20)), "dual_e が負", "負")
    ochiru(rec(7, lambda r: (r["kn"].update(dual_e=2*Y.LINE), r["stop"].update(solve=2*Y.LINE))), "線を超える", "停止の線を超える")
    ochiru(rec(7, lambda r: r["kn"].update(dual_e=.6*Y.LINE)), "dual_e が stop より大きい", "より大きい")
    ochiru(head(name="MC_l_36_1"), "名が違う", "名")
    ochiru(head(kn=False), "kn を流していない", "kn")
    ochiru(head(N=24), "格子が違う", "格子")
    ochiru(head(M=150), "歩の数が違う", "格子")
    ochiru(head(T=.5), "時刻が違う", "時刻")
    ochiru(head(rH=100.0), "密度比が違う", "密度比")
    ochiru(head(muL=1.0), "粘性比が違う", "粘性比")
    ochiru(head(CQ=.02), "CQ が違う", "停止の線の設定")
    ochiru(head(DEEP=1), "DEEP", "停止の線の設定")
    ochiru(at(1, lambda r: r["lines"].update(solve=2*Y.LINE)), "lines が違う", "射影の停止の線")
    ochiru(rec(0, lambda r: r.update(area=0.0)), "歩 0 の area が 0", "正でない")
    ochiru(rec(0, lambda r: r.update(area=-A0)), "歩 0 の area が負", "正でない")
    ochiru(lambda rows: rows[1:], "head が無い", "head か lines")
    ochiru(lambda rows: rows[:1] + rows, "head が 2 つ", "head か lines")
    ochiru(lambda rows: rows[:1] + rows[2:], "lines が無い", "head か lines")
    ochiru(lambda rows: rows[:2] + rows[1:], "lines が 2 つ", "head か lines")

    code, runs = run(sha=lambda s: [x.split()[0] + " " + "0"*64 if x.startswith("S3_l") else x for x in s])
    check(code == 3 and [n for n in Y.NAMES if "yomenai" in runs[n]] == ["S3_l_36_1"] and "SHA-256" in runs["S3_l_36_1"]["yomenai"], "落ちる：記録の SHA-256 が表と違う")
    real = Y.read_log
    opened = []
    Y.read_log = lambda *a: opened.append(a)
    try:
        for what, fn in (("無い", lambda s: None), ("1 本足りない", lambda s: s[1:]), ("行が重なる", lambda s: s + s[:1]), ("値の形が違う", lambda s: [s[0][:-1]] + s[1:])):
            check(run(sha=fn)[0] == 2 and not opened, "落ちる：SHA-256 の表が%s（記録を開かない）" % what)
    finally:
        Y.read_log = real

    def boom(h):
        raise SystemExit("許しが無い")
    none = ["/nonexistent/" + n for n in Y.NAMES]
    called = []
    spy = lambda h: called.append(h)
    got = []
    check(Y.main(none, gate=spy, out=got.append) == 2 and not called and len(got) == 1, "落ちる：--hiraku が無い（許しも呼ばない）")
    check(Y.main(["--hiraku", "--hyo", "abc", *none], gate=spy, out=got.append) == 2 and not called, "落ちる：版が 40 字でない")
    check(Y.main(["--hiraku", "--hyo", HYO, *none[:3], none[0]], gate=spy, out=got.append) == 2 and not called, "落ちる：名が 4 つそろわない")
    real = Y.read_log
    opened = []
    Y.read_log = lambda *a: opened.append(a)
    try:
        Y.main(["--hiraku", "--hyo", HYO, *none], gate=boom, out=got.append)
        stopped = False
    except SystemExit:
        stopped = True
    finally:
        Y.read_log = real
    check(stopped and not opened, "落ちる：許しが無ければ記録を開かない")

    print("外れ %d" % len(NG))
    return 1 if NG else 0


if __name__ == "__main__":
    sys.exit(main())
