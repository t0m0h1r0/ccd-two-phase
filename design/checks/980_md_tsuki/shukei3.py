import json, sys
d = json.load(open(sys.argv[1])); T = d["baai"]; print(d["main"], d["sha"])
g = lambda t: t["go_a"] == t["go_b"]; f = lambda t: t["fuda_a"] == t["fuda_b"]; s = lambda t: t["soto_a"] is None or t["soto_b"] is None or t["soto_a"] == t["soto_b"]; ok = lambda t: g(t) and f(t) and s(t)
P = lambda t, x: (t["kitai_fuda"] in (None, t["fuda_" + x])) and (t["kitai_go"] in ("?", t["go_" + x])) and (t["kitai_soto"] is None or t["soto_" + x] == t["kitai_soto"])
atama = lambda t: t["ba"].startswith("頭の")
for n, U in (("そろった記録", [t for t in T if not t["kowareta"] and not atama(t)]), ("頭の設定だけ違う", [t for t in T if not t["kowareta"] and atama(t)]), ("壊れ", [t for t in T if t["kowareta"]]), ("計", T)):
    print(n, len(U), "全部一致", sum(map(ok, U)), "語", sum(map(g, U)), "札", sum(map(f, U)), "線", sum(map(s, U)), "a 期待どおり", sum(P(t, "a") for t in U), "b", sum(P(t, "b") for t in U))
N = [t for t in T if "sa_sen" in t and "1e300" not in t["ba"] and "dsurf" not in t["ba"]]
print("線の差", max(t["sa_sen"] for t in N), "量", max(t["sa_ryou"] for t in N), len(N), "一番外の歩が違う", [t["ba"] for t in N if not t["ho_onaji"]])
print("--- 割れ")
for t in T:
    if not ok(t): print(t["ba"], "|a", t["fuda_a"], t["go_a"], t["soto_a"], "|b", t["fuda_b"], t["go_b"], t["soto_b"], "|期待", t["kitai_fuda"], t["kitai_go"], "|壊", t["kowareta"], "|", t["hyou"], "|", t["wake_a"], t["wake_b"])
print("--- 一致だが期待と違う")
for t in T:
    if ok(t) and not P(t, "a"): print(t["ba"], t["fuda_a"], t["go_a"], t["soto_a"], "期待", t["kitai_fuda"], t["kitai_go"], t["kitai_soto"], t["wake_a"], t["wake_b"])
print("--- 期待 ? で一致", [(t["ba"], t["fuda_a"], t["go_a"], t["soto_a"]) for t in T if t["kitai_go"] == "?" and ok(t) and not t["ba"].startswith("乱れ")])
K = d["kumi"]; print("組", len(K), "一致", sum(g(k) for k in K), "a 期待どおり", sum(k["go_a"] == k["kitai"] for k in K), "b", sum(k["go_b"] == k["kitai"] for k in K))
for k in K:
    if not (k["go_a"] == k["go_b"] == k["kitai"]): print(k)
