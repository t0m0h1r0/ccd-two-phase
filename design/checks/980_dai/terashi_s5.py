"""数の照らし（P 統括 8200062800 の 3 の 2）：前の版（518dbfa2）と今の版の kotei980.py で bussei を引き、中身を比べる。数を読むだけで、歩も走りの記録も読まない。
  python -B terashi_s5.py
数の紙は、両方の版に同じ物を読ませる（742bbbd9 の kotei980.json と kotei_wb980.json。G7・重い滴・B の数は、こちらにだけ在る）。重い滴と B の名は、同じ版の wb980.py を読み込んでから引く。S・M・kyotsu の欄が、この木の kotei980.json と同じ事も見る。
名：S は紙の 32 本。ほか（M4・G7・W・B）は、本の一覧を写さず、形の全部（滴 l・h × 格子 24・36・48 × 位置 1〜3 × 歩の数 無し・60・120・240・480）を引く。
符号：0 通る（違いは S2_*_60_*_500 の 6 つの T だけ（1.0 → .25）で、W・B の T は前後とも .375）、4 外れ。"""
import sys, os, json, hashlib, shutil, tempfile, subprocess, importlib.util
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../../.."); D = "design/checks/980_dai/"
MAE, KAZU = "518dbfa25892275e9ebfa3f620d37662d68449bc", "742bbbd9bfacdd9b62b446c16fe4b14dbd59c02a"
ATO_SHA = "c1ab1ddbd1457ee54177a1cabbec627b2abc9e707e6b9809b78077152f211720"      # s45980.py の KOTEI_SHA と同じ
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()

def utsusu(rev, name, to):
    q = subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{D}{name}"], capture_output=True, check=True).stdout
    os.makedirs(os.path.dirname(to), exist_ok=True); open(to, "wb").write(q); return to

def yomu(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); sys.modules[name] = m; spec.loader.exec_module(m); return m

def hiku(tag, path, tmp, names):
    """path の kotei980 に wb980 を足して、名ごとの bussei（引けない名は訳の字）"""
    ko = yomu("kotei980", path); ko.FILE = tmp + "/kotei980.json"; yomu("wb980_" + tag, tmp + "/wb980.py"); k = ko.Kazu(); o = {}
    for n in names:
        try: o[n] = k.bussei(n)
        except (Exception, SystemExit) as e: o[n] = dict(dame=type(e).__name__ + ": " + str(e))
    return o

def main():
    S = [f"S{i}_{d}_24_1" for i in "01" for d in "lh"] + [f"S2_{d}_{g}_{p}" for g in (24, 36, 48) for p in "123" for d in "lh"] + [f"S3_{d}_36_1" for d in "lh"] + [f"S0_{d}_48_1" for d in "lh"] + [f"S2_{d}_60_{p}_500" for p in "123" for d in "lh"]
    HOKA = [f"{k}_{d}_{g}_{p}{s}" for k in ("MA", "MC", "MD", "W", "B", "P0", "PS", "PL", "PSe", "PLe", "P0m", "PSm", "PLm") for d in "lh" for g in (24, 36, 48) for p in "123" for s in ("", "_60", "_120", "_240", "_480")]
    tmp = tempfile.mkdtemp(prefix="terashi_s5_")
    try:
        mae = utsusu(MAE, "kotei980.py", tmp + "/mae/kotei980.py")
        for f in ("kotei980.json", "kotei_wb980.json", "wb980.py"): utsusu(KAZU, f, f"{tmp}/{f}")
        a = hiku("mae", mae, tmp, S + HOKA); b = hiku("ato", HERE + "/kotei980.py", tmp, S + HOKA)
        x, y = (json.load(open(f)) for f in (HERE + "/kotei980.json", tmp + "/kotei980.json")); onaji = all(x[q] == y[q] for q in ("S", "M", "kyotsu"))
        atos = sha(HERE + "/kotei980.py"); print(f"kotei980.py 前 {sha(mae)}（{MAE[:8]}）\nkotei980.py 後 {atos}（名指した物と{'同じ' if atos == ATO_SHA else '違う'}）")
    finally: shutil.rmtree(tmp)
    dame = [n for n in a if "dame" in a[n] or "dame" in b[n]]; chigau = {n: {q: (a[n].get(q), b[n].get(q)) for q in {*a[n], *b[n]} if a[n].get(q) != b[n].get(q)} for n in a if a[n] != b[n]}
    W = [n for n in HOKA if n.split("_")[0] in ("W", "B")]
    for n in W: print(f"{n} T {a[n].get('T')} {b[n].get('T')} M {a[n].get('M')} {b[n].get('M')}")
    for n in dame: print(f"引けない {n}：{a[n].get('dame')} / {b[n].get('dame')}")
    for n, q in chigau.items(): print(f"違う {n}：" + "、".join(f"{k} {u} → {v}" for k, (u, v) in sorted(q.items())))
    w375 = all(a[n].get("T") == .375 and b[n].get("T") == .375 for n in W); toori = atos == ATO_SHA and onaji and not dame and chigau == {n: {"T": (1.0, .25)} for n in S if "_60_" in n} and w375
    print(f"数の紙の S・M・kyotsu がこの木と同じ {onaji}\n比べた名 {len(a)}（S {len(S)}・ほか {len(HOKA)}）、引けない {len(dame)}、違う {len(chigau)}\nW・B {len(W)} 名の T が前後とも .375 {w375}\n判じ：{'通る' if toori else '外れ'}")
    return 0 if toori else 4

if __name__ == "__main__":
    sys.exit(main())
