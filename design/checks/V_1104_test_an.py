"""V_1104_test.py と同じ試しを、照らしの紙の「元 → 新」（M1・m1・m2・m3）を当てた道具で流す。さらに作った者の test_matsu.py を、案の道具と、わざと壊した道具 4 つで流す。
python3 -I V_1104_test_an.py。案は V 検証の副の下書きで、直しの確かめには数えない"""
import os
HERE_ = os.path.dirname(os.path.abspath(__file__))
KAE = [
    ("def _shirase(path, yonda):\n", 'def _fureta(b):\n    """今の台本が行を書いた本。ほかの本は、前の台本の状態のまま"""\n    out, me = set(), None\n    for e in _events(b):\n        if e and e["e"] == "yotei":\n            if (e.get("pid"), e.get("start")) != me:\n                out, me = set(), (e.get("pid"), e.get("start"))\n        elif e and "names" in e:\n            out |= set(e["names"])\n    return out\n\n\ndef _shirase(path, yonda):\n'),
    ('    nokori = [x for x, s in st.items() if s in ("予定", "走行中")]\n    owari = all(v == "済み" for v in st.values())', '    fureta = _fureta(b)\n    nokori = [x for x, s in st.items() if s in ("予定", "走行中") or x not in fureta]\n    owari = all(v == "済み" and x in fureta for x, v in st.items())'),
    ('    mada = [x for x, s in st.items() if s == "予定"]\n    if not iru:', '    mada = [x for x, s in st.items() if s == "予定" or x not in fureta]\n    if not iru:'),
    ("    return out, 4 if bad else 0, len(b)\n", "    return out, 4 if bad else 0, len(b), iru, owari\n"),
    ("out, code, pos = _shirase(path, yonda) or got", "out, code, pos, iru, owari = _shirase(path, yonda) or got"),
    ("        (_, st, _, _, _, _), iru = _miru(path)\n    except", "    except"),
    ('    if iru and any(v != "済み" for v in st.values()):\n        print(NAGASHIKATA)', "    if iru and not owari:\n        print(NAGASHIKATA)"),
    ('終わった。出力の記録（--log）を見る", flush', '終わった。出力の記録 " + log + " を見る", flush'),
    ("生きたまま。出力の記録（--log）を見る", "生きたまま。出力の記録 {log} を見る"),
    ("        yonda = len(_bytes(path)) if os.path.exists(path) else 0\n", '        yonda = len(_bytes(path)) if os.path.exists(path) else 0\n        try:\n            mae = read(path)[3] if yonda else (0, None)\n        except ValueError:\n            mae = (0, None)\n        if mae[1] is not None and _start(mae[0]) == mae[1]:\n            print(f"起こさない：この記録の台本（PID {mae[0]}）が生きている。待つだけなら matsu", flush=True)\n            return 2\n'),
]


def ateru(p, kae):
    s = open(p, encoding="utf-8").read()
    for a, b in kae:
        assert s.count(a) == 1, (s.count(a), a)
        s = s.replace(a, b)
    open(p, "w", encoding="utf-8").write(s)


exec(compile(open(HERE_ + "/V_1104_test.py", encoding="utf-8").read(), HERE_ + "/V_1104_test.py", "exec"), {"__file__": HERE_ + "/V_1104_test.py", "__name__": "an", "AN": lambda p: ateru(p, KAE)})

# 作った者の試験を、元の道具・案・壊した道具で
import subprocess, sys, tempfile, shutil
HEAD_ = "7c169116d3c82d39958ed78a45104d2551dbfd30"
KOWASU = {
    "元の道具": [], "案": KAE,
    "壊し：台本が居ない事を見ない": [("            return r, False\n", "            return r, True\n")],
    "壊し：走りを切り離さない": [("            os.setsid()\n", "")],
    "壊し：掛け直した時に前の出来事を飛ばす": [("            got = _shirase(path, yonda)\n", "            yonda = globals().setdefault('Y', len(_bytes(path)))\n            got = _shirase(path, yonda)\n")],
    "壊し：打ち切りが始まりの時刻を渡さない": [("print(_tsugi(path, yonda, mikomi, kankaku, uchikiri, hajimari), flush=True)\n                return 5", "print(_tsugi(path, yonda, mikomi, kankaku, uchikiri, time.time()), flush=True)\n                return 5")],
}
D = tempfile.mkdtemp(prefix="v1104m-")
try:
    ps = []
    for i, (na, kae) in enumerate(KOWASU.items()):
        for f in ("tools/ops/run_names.py", "design/checks/1046_run_names/test_matsu.py", "design/checks/1046_run_names/test_run_names.py"):
            os.makedirs(os.path.dirname(f"{D}/{i}/{f}"), exist_ok=True)
            with open(f"{D}/{i}/{f}", "wb") as g:
                g.write(subprocess.run(["git", "-C", HERE_, "show", f"{HEAD_}:{f}"], check=True, stdout=subprocess.PIPE).stdout)
        ateru(f"{D}/{i}/tools/ops/run_names.py", kae)
        a = [f"{D}/{i}/design/checks/1046_run_names/test_matsu.py"]
        ps.append((na, "test_matsu", subprocess.Popen([sys.executable, "-I", *a], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
        if i < 2:
            ps.append((na, "test_run_names", subprocess.Popen([sys.executable, "-I", "-B", f"{D}/{i}/design/checks/1046_run_names/test_run_names.py", f"{D}/{i}/oki"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
    for na, t, p in ps:
        o = p.communicate(timeout=150)[0].replace(D, "<D>")
        print(f"== {na}｜{t}：符号 {p.returncode}")
        print("\n".join(x[:230] for x in o.split("\n") if x.startswith(("BAD", "AssertionError")) or " rows" in x or "行" in x[:12]))
finally:
    shutil.rmtree(D)
