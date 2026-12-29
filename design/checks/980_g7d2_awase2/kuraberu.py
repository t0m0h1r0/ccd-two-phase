"""2 本の結果を比べ、流す前の見込み（mikomi.py）と照らす。python -I -B kuraberu.py W 出力.json。割れ = 行の番号のほかの項目の違い（行の番号の書き方は 2 本で違うので、数だけ出す）。"""
import collections, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mikomi

W = sys.argv[1]
cases = json.load(open(W + "/cases.json"))
A, B = (json.load(open(f"{W}/res_{q}.json")) for q in "ab")
n = dict(cases=len(cases), mae=sum(not c["name"].startswith("t_") for c in cases), fuda=0, gyou_dake=0, sen=0, sen_katagawa=0, go=0, reigai=0)
rows, hazure = [], []
for c in cases:
    a, b, d = A[c["dir"]], B[c["dir"]], {}
    if "reigai" in a or "reigai" in b:
        n["reigai"] += 1
        rows.append(dict(c, kata="例外", chigai={}, a=a.get("reigai"), b=b.get("reigai")))
        hazure.append("例外 " + c["name"])
        continue
    for h in sorted(set(a["runs"]) | set(b["runs"])):
        x, y = a["runs"].get(h), b["runs"].get(h)
        n["fuda"] += 1
        if x is None or y is None or x["fuda"] != y["fuda"]:
            d.setdefault("fuda", {})[h] = [x and [x["fuda"], x["wake"][:2]], y and [y["fuda"], y["wake"][:2]]]
            continue
        n["gyou_dake"] += x["gyou"] != y["gyou"] and x["fuda"] != "NOT RUN"
        for s in ("12", "13", "15"):
            p, q = x["sen"].get(s), y["sen"].get(s)
            if p is not None and q is not None:
                n["sen"] += 1
                if p != q:
                    d.setdefault("sen", {})[f"{h}:{s}"] = [p, q, x["fuda"]]
            elif p is not None or q is not None:
                n["sen_katagawa"] += 1
    for k in ("G7", "riyuu", "juuyon", "hajimenai", "tomeru", "han", "atama"):
        n["go"] += 1
        if a[k] != b[k]:
            d[k] = [a[k], b[k]]
    kata, want = mikomi.KATA.get(c["name"], ("見込みに無い", set()))
    if d:
        rows.append(dict(c, kata=kata, chigai=d))
    if set(d) != want:
        hazure.append(f"{c['name']}[{c['wake']}]：割れ {sorted(d)}、見込み {sorted(want)}")
shiranai = set(mikomi.KATA) - {c["name"] for c in cases}
hazure += ["見込みの名が場合に無い：" + x for x in sorted(shiranai)]
json.dump(dict(kazu=n, hazure=hazure, rows=rows), open(sys.argv[2], "w"), ensure_ascii=False, indent=0)
print("数", json.dumps(n, ensure_ascii=False))
g = collections.OrderedDict()
for r in rows:
    f = "・".join(sorted({f"{x and x[0]}|{y and y[0]}" for x, y in r["chigai"].get("fuda", {}).values()}))
    t = "、".join(f"{k} {r['chigai'][k][0]}|{r['chigai'][k][1]}" for k in ("G7", "riyuu", "juuyon", "hajimenai", "tomeru") if k in r["chigai"])
    o = "、".join(k for k in ("sen", "han", "atama") if k in r["chigai"])
    g.setdefault(r["kata"], collections.OrderedDict()).setdefault(f"札 a|b {f or '同じ'}；{t or '組の語は同じ'}{'；ほか ' + o if o else ''}", []).append(f"{r['name']}[{r['wake']}]")
for k, v in g.items():
    print(f"\n## {k}：{sum(map(len, v.values()))} 場合")
    for t, w in v.items():
        print(f"- {len(w)}：{t}\n  " + " ".join(w))
t_ = [r for r in rows if r["name"].startswith("t_")]
print(f"\n段 1 の側の ten・hyou だけ違う形（t_）：{n['cases'] - n['mae']} 場合のうち割れ {len(t_)}（組の語まで割れ {sum(bool(set(r['chigai']) & {'G7', 'juuyon'}) for r in t_)}）")
print(f"前の形：{n['mae']} 場合のうち割れ {len(rows) - len(t_)}（見込み {mikomi.MAE_KAZU}）")
print("見込みと違う所", len(hazure), *("\n  " + x for x in hazure))
print("判定：", "見込みに無い割れが在る。台本を直さず P へ" if hazure else "割れは、流す前に挙げた形だけ")
sys.exit(1 if hazure else 0)
