"""#980 の M4 の段 2 で止まった走り 1 本の、止まった事を示す欄だけを読む（一人目）。
使い方：python -I V_980_m4_a.py 記録の file
出すのは下の 5 行だけ。測った値・行の中身・行の数・why の字は、例外の時も出さない。
file を開く前に、作った入力で読み方を確かめ、外れたら開かない。"""
import sys, json

GO = ("memory", "memoryerror", "outofmemory", "timeout", "時間切れ", "keyboardinterrupt", "signal")  # 大文字と小文字は区別しない


def yomu(lines):
    """(died の値の並び, done が在るか, why に GO の字が在るか, 読めない行が在るか)。1 行ずつ JSON として読む"""
    died, done, go, dame = [], False, False, False
    for l in lines:
        try:
            q = json.loads(l)
        except Exception:
            dame = True
            continue
        if not isinstance(q, dict):
            dame = True
            continue
        if "done" in q:
            done = True
        if "died" in q:
            v, w = q["died"], q.get("why")
            died.append(v if type(v) is int else type(v).__name__)
            if not isinstance(w, str):
                go = None  # 字でない：判じられない
            elif go is not None and any(g in w.lower() for g in GO):
                go = True
    return died, done, go, dame


def tameshi():
    """作った入力での確かめ（記録の file は使わない）"""
    d = lambda *a: [json.dumps(q).encode() for q in a]
    r = dict(rec=dict(k=0, died=9, done=1, x=float("nan")))
    return (yomu(d(r, dict(died=3, why="nise"))) == ([3], False, False, False)
            and yomu(d(r, dict(done=True, secs=1.))) == ([], True, False, False)
            and yomu(d(r, dict(died=3, why="RuntimeError: Out of Memory"))) == ([3], False, True, False)
            and yomu(d(r, dict(died=3, why="時間切れ"))) == ([3], False, True, False)
            and yomu(d(r, dict(died=2.5, why="nise"))) == (["float"], False, False, False)
            and yomu(d(r, dict(died=3))) == ([3], False, None, False)
            and yomu(d(r) + [b'{"rec": {"k": 1', b"[1]"]) == ([], False, False, True))


def main():
    try:
        if not tameshi():
            print("作った入力での確かめが外れた：記録は開いていない")
            return 3
        with open(sys.argv[1], "rb") as f:
            died, done, go, dame = yomu(f)
        print("died の行が在る：", bool(died))
        print("died の値（歩の番号）：", "・".join(map(str, died)) or "無し")
        print("done の行が在る：", done)
        print("why に、メモリ切れ・時間切れ・人の停止の字が在る：", "判じられない" if go is None else go)
        print("読めない行が在る：", dame)
        return 0
    except BaseException as e:
        print("例外：", type(e).__name__)  # 型の名だけ
        return 2


if __name__ == "__main__":
    sys.exit(main())
