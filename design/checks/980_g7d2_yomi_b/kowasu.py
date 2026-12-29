"""台本を壊し、当たる場合の札か組の語が外れる事を見る。python kowasu.py 空の置き場（design/checks の下に写しを作って消す）"""
import importlib, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
out = os.path.abspath(sys.argv[1])
sys.path.insert(0, HERE)
import dkyoku, tsukuru, yomi

KOWASU = {      # 名：(元の字, 壊した字, 見る場合)
    "版の違いを見ない": ('    have = head.get("sha256")\n', '    return {}\n    have = head.get("sha256")\n', ["han_1hon"]),
    "版で組の語を替えない": ('        o["G7"] = HAN_GO\n', "        pass\n", ["han_1hon"]),
    "頭が読めない時の語を替えない": ('        o["G7"] = ATAMA_GO\n', "        pass\n", ["atama_kowareta"]),
    "頭が読めず died 無しを INVALID にしない": ('    if res["atama_yomenai"] and L["died"] is None:', "    if False:", ["atama_kowareta_yuugen"]),
    "頭 2 本を見ない": ("    return head, [h for h in tsukutta if h is not None], ng\n", "    return head, [h for h in tsukutta if h is not None], False\n", ["atama2_muL_mae", "atama2_lines"]),
    "版を作った側でなく始めの頭で照らす": ("    if tsukutta:\n        head = tsukutta[-1]\n", "    tsukutta = heads[:1]\n    if tsukutta:\n        head = tsukutta[-1]\n", ["atama2_han_ushiro", "atama2_muL_ushiro"]),
    "そろわない線 12 を False に戻す": ("                ok = None          # そろわない", "                ok = False          # そろわない", ["kire_sen12"]),
    "ΣK_n を丸めを補う和に戻す": ("    s = 0.0\n    for x in v:\n        s += x\n    return s\n", "    return math.fsum(v)\n", ["jun_wa"]),
}
MAE = ["karappo"]          # 壊さない台本でだけ見る場合
dk = dkyoku.Dkyoku(yomi.REPO)
os.makedirs(out, exist_ok=True)
m = tsukuru.Maker(out, "nise_", dk)
for name in yomi.DAN[1] + yomi.DAN[2]:
    m.run(f"{out}/_moto/nise_{name}", name, {})
C = {c[0]: c for c in tsukuru.cases()}
MIRU = sorted({n for v in KOWASU.values() for n in v[2]} | set(MAE))
for n in MIRU:
    m.case(n, C[n][2])


def hazure(mod, n):
    _, dan, _, want, g = C[n]
    r = mod.yomu(f"{out}/{n}", dan, lambda *a: "nise", "nise_", dk)
    bad = r["kami_no_go"]["G7"] != g or any(x["fuda"] != want.get(q, tsukuru.OK) for q, x in r["hashiri"].items())
    if n == "kire_sen12":
        bad = bad or r["hashiri"]["PS_l_24_1"]["sen"]["12"]["ok"] is not None
    if n == "jun_wa":
        x = r["hashiri"]["PS_l_24_1"]
        bad = bad or x["atai"]["sumK"] != (x["atai"]["E"][0] + x["atai"]["E"][1]) * (79000 + 1000) * 2.0 ** -53 + 0.5
    return bad


mitsukaranai = 0
moto = [n for n in MIRU if hazure(yomi, n)]
print("壊さない台本：場合", len(MIRU), "外れ", moto)
assert not moto, "壊す前から外れる"
for name, (old, new, ns) in KOWASU.items():
    d = tempfile.mkdtemp(prefix="_kowasu_", dir=HERE + "/..")
    try:
        s = open(HERE + "/yomi.py").read()
        assert s.count(old) == 1, name
        open(d + "/yomi_kowasu.py", "w").write(s.replace(old, new))
        sys.path.insert(0, d)
        sys.modules.pop("yomi_kowasu", None)
        importlib.invalidate_caches()
        got = [n for n in ns if hazure(importlib.import_module("yomi_kowasu"), n)]
        sys.path.remove(d)
    finally:
        shutil.rmtree(d)
    print(name, "→ 外れた場合", got)
    mitsukaranai += not got
print("壊し", len(KOWASU), "か所、気づかない所", mitsukaranai)
sys.exit(1 if mitsukaranai else 0)
