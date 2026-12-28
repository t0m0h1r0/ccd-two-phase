"""#1046 段 2：Namae が一覧に 1 行足すかの試験。python -I -B test_touroku.py 空の置き場（.arh-team の下でない所）"""
import contextlib, io, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(HERE + "/../../../tools/ops"))
import run_names as RN

T = os.path.abspath(sys.argv[1])
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.makedirs(T, exist_ok=True)
d = T
while True:
    assert not os.path.exists(os.path.join(d, ".arh-team")), "置き場が 5 役の場所の下に在る"
    if os.path.dirname(d) == d:
        break
    d = os.path.dirname(d)
BAD, NO = [], [0]


def row(what, ok, more=""):
    NO[0] += 1
    print("ok " if ok else "BAD", f"{NO[0]:2d}", what, "" if ok else more, flush=True)
    ok or BAD.append(what)


def start(rel):
    p = os.path.join(T, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        n = RN.Namae(p, {"M4": ["a"]}, "P 統括")
        n.hajime("a")
    return p, out.getvalue()


def listed(place):
    try:
        with open(os.path.join(place, ".arh-hashiri"), encoding="utf-8") as f:
            return [json.loads(x) for x in f if x.startswith("{") and x.endswith("}\n")]
    except OSError:
        return []


place = os.path.join(T, "team")
os.makedirs(place)
open(os.path.join(place, ".arh-team"), "w").close()
p, o = start("team/session-n/out/namae.jsonl")
row("印の在る場所の下：道と役を 1 行足し、何も出さない", listed(place) == [{"path": p, "role": "n"}] and o == "", (listed(place), o))
with open(os.path.join(place, ".arh-hashiri"), "a") as f:
    f.write('{"path": "書きか')
p2, o = start("team/session-n/x/session-t/namae.jsonl")
row("書きかけの行に続けず、役はいちばん深い session-<字>", listed(place)[-1] == {"path": p2, "role": "t"}, listed(place))
n = len(listed(place))
_, o = start("team/out/namae.jsonl")
row("session-<字> が道に無ければ足さず、「hook は見ない」", len(listed(place)) == n and o.count("\n") == 1 and "hook は見ない" in o, o)
p, o = start("soto/session-n/namae.jsonl")
row("印が無ければ「hook は見ない」。記録は今までどおり", "hook は見ない" in o and RN.read(p)[1] == {"a": "走行中"}, o)
os.remove(os.path.join(place, ".arh-hashiri"))
os.mkdir(os.path.join(place, ".arh-hashiri"))
p, o = start("team/session-n/y/namae.jsonl")
row("一覧に書けなくても、走りは止まらない", "hook は見ない" in o and RN.read(p)[1] == {"a": "走行中"}, o)
os.rmdir(os.path.join(place, ".arh-hashiri"))
os.mkfifo(os.path.join(place, ".arh-hashiri"))
p, o = start("team/session-n/z/namae.jsonl")
row("一覧が FIFO でも、待たされない", "hook は見ない" in o, o)

print(f"{NO[0]} rows, {len(BAD)} bad")
sys.exit(bool(BAD))
