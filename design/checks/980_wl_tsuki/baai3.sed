s/settei=False, aruita=0/settei=False, sha={}, sha_chigau=[], aruita=0/
s/sha="s", start=None/sha=None, start=None/
s/ippon(N60, f=nsha("run980.py")))/ippon(N60, f=nsha("run980.py")), {N60: "INVALID", G: TS})/
s/^\(.*\)case("正", "14 本の全部で run980.py の SHA が同じ別の値（[^"]*", al(nsha("run980.py")))/\1case("版", "14 本の全部で run980.py の SHA が同じ別の値", al(nsha("run980.py")), {n: "INVALID" for n in NA} | {G: TS})/
s/al(nsha("run980.py"), NA\[:2\]))/al(nsha("run980.py"), NA[:2]), {n: "INVALID" for n in NA[:2]} | {G: TS})/
s/al(nsha("run980.py"), NA\[:7\]))/al(nsha("run980.py"), NA[:7]), {n: "INVALID" for n in NA[:7]} | {G: TS})/
/^case("壊", "1 本だけ始めの状態/r tasu3.py
