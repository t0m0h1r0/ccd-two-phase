"""#1048 の直し（781a84de）を偽の走りで。python -I -B sabun_dan.py PR の木 b6c9030a の自分の木 空の置き場
dan.py と同じ組み立てで、新しい ADD を当てる。足す場合：同時 3 本の途中で、枠の終わりの待ちが立つ
（写しの枠の条件を「名が S2_l_36_1」に替え、3 本目が始めに待ちを立てる形にする）。"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(HERE + "/dan.py", encoding="utf-8").read()
MARK = "    # 前の流しの書きかけ"
assert src.count(MARK) == 1
MORE = '''    # 枠の終わりの待ち、同時 3 本
    old = 'if time.time() + 1.5*s.mit(name)*3600 > '
    body = open(V, encoding="utf-8").read()
    i = body.index(old); j = body.index(': s.wait = s.wait or ', i)
    open(V, "w", encoding="utf-8").write(body[:i] + 'if name == "S2_l_36_1"' + body[j:])
    for t in ("kigen1", "kigen2"):
        k, _ = NS["ba"](t)
        p = run(k, *two)
        q = json.load(open(k + "/out/deguchi.json"))
        named = set()
        for x in okuri(p):
            v = x.split("始まらない本 ")[1]
            named |= set() if v == "無し" else set(v.split("・"))
        say(t, p.returncode, "済み", q["sumi"], "NOT_RUN の数", len(q["NOT_RUN"]), "渡す行に一度も出ない本", sorted(set(q["NOT_RUN"]) - named))
        say(t + " show", show(k))
    open(V, "w", encoding="utf-8").write(body)

'''
exec(compile(src.replace(MARK, MORE + MARK), HERE + "/dan.py", "exec"))
