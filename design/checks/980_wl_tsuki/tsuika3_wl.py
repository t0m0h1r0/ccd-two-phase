"""足し：始めの状態の SHA と FAIL の並び、違う版の走りが途中で切れた時の入口。作った入力だけ"""
import os, sys, json, math
HS = open("hashi3_wl.py").read(); exec(HS[HS.index("import os"):HS.index('print("## Infinity')])
exec(HS[HS.index("def yobu"):HS.index('print("## 端から端まで（入口の命令）")')])
def a0(b, off): b = b.copy(); b[0] = K.ANS[0] + off; return b
hd = lambda **k: (lambda L: L[0]["head"].update(k)); N60 = "W_l_48_1_60"; G = "(イ)・G4"; SO = ichi("2", (3.2*4e-5, 4e-5, 1e-5)); sx = lambda L: L[0]["head"]["sha256"].update({"run980.py": "%064x" % 1})
case("壊", "頭の start_sha256 が自分の s_000 と違う 1 本と、位置 2 の FAIL", {**ippon(N60, f=hd(start_sha256="0"*64)), **SO}, {N60: "INVALID", "2:1": "FAIL 行 6"})
case("環", "1 本だけ始めの状態がほかの 3 本と違う（頭と自分の状態は合う。最後の桁だけ 1e-15）", ippon(N60, a0(BASE[N60], BASE[N60][0] - K.ANS[0] + 1e-15)))
case("環", "  同じ 1 本と、位置 2 の FAIL", {**ippon(N60, a0(BASE[N60], BASE[N60][0] - K.ANS[0] + 1e-15)), **SO}, {"2:1": "FAIL 行 6"})
r = basho(); [os.symlink(f"{ROOTJ}/{n}", f"{r}/{n}") for n in NA if n != N60]; K.oku(r, DAI, N60, BASE[N60], dual(N60, 1e-8), True, lambda L: (sx(L), L[:23])[1], lambda k: True if k <= 20 else None)
for nr in ((), (N60,)): a, b, oa, ob = both(r, S0D, 2, nr); print(f"  違う版の 1 本が途中で切れた、NOT RUN の番号 {'在り' if nr else '無し'}：a 符号 {a[0]}｜b 符号 {b[0]}｜", mijika(oa, ob))
