# S2 の格子 60 の窓の見積もり（事後の小さい読み。#980 の 8301477581）。読むのは段 1・段 2 の S2 の 12 本の log。
# 出すのは走りごとの 1 歩の残り e_n の最大（時刻 .25 まで：格子 24 は k=1..80、36 は k=1..180）と、そこから出す F だけ。
# e_n の定めは固定の表 f3e581bf の 1.3 節で、読みの台本 yomi_a.py の residual_sum を 1 歩ずつ呼ぶ。
# 引数：<yomi_a.py と yomi_a2.py（664aafc2）の置き場> <段 1 の走りの置き場> <段 2 の走りの置き場> <段 3 の読みの out_a.json>
import hashlib, importlib.util, json, math, os, sys

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

def e_max(d, name, A1, C):
    with open(os.path.join(d, name, "log"), "rb") as h: raw = h.read()
    with open(os.path.join(d, name, "deguchi.json"), encoding="utf-8") as h: dg = json.load(h)
    if dg.get("log_sha256") != hashlib.sha256(raw).hexdigest(): sys.exit(f"止め：{name} の log が出口の記録の SHA-256 と違う")
    rows = [json.loads(l) for l in raw.decode("utf-8").splitlines()]
    head = rows[0]["head"]
    if head.get("name") != name or head.get("M") != C["M"] or not math.isclose(head["tau"], C["tau"], rel_tol=1e-12): sys.exit(f"止め：{name} の頭が違う")
    recs = {}
    for r in rows:
        if "rec" in r:
            k = r["rec"]["k"]
            if k in recs: sys.exit(f"止め：{name} の歩が重なる")
            recs[k] = r["rec"]
    n = C["M"] // 4          # 時刻 .25 まで
    out = []
    for k in range(1, n + 1):
        try:
            r = recs[k]
            s = dict(dual_s=r["kn"]["dual_s"], dual_e=r["kn"]["dual_e"], visc=r["E_step"]["visc"], theta=r["stop"]["theta"], map=r["stop"]["map"])
        except KeyError: sys.exit(f"止め：{name} に e_n の欄が無いか形が違う")
        if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in s.values()): sys.exit(f"止め：{name} の e_n の欄が有限の数でない")
        out.append(A1.residual_sum({"steps": [s]}, C, 1))
    return max(out)

def main():
    src, d1, d2, s3 = sys.argv[1:5]
    A2 = load(os.path.join(src, "yomi_a2.py"), "yomi_a2_dan2"); A1 = A2.A1
    with open(s3, encoding="utf-8") as h: s0run = json.load(h)["runs"]
    names = {N: [f"S2_{d}_{N}_{p}" for d in "lh" for p in "123"] for N in (24, 36)}
    e = {n: e_max(d1 if N == 24 else d2, n, A1, A2.consts(n)) for N in (24, 36) for n in names[N]}
    for n, v in e.items(): print(f"{n}: e_n の最大 = {v:.4g}")
    p = math.log(60 / 36) / math.log(36 / 24); mado = 3e-12
    def F(e36, e24, s0):
        if e24 <= 0: return float("inf") if e36 > 0 else s0
        return 500 * e36 * max(1.0, (e36 / e24) ** p) + s0
    for d in "lh":
        s0 = 10 * s0run[f"S0_{d}_48_1"]["u_rho_max"]
        for i in "123":
            a = F(e[f"S2_{d}_36_{i}"], e[f"S2_{d}_24_{i}"], s0)
            b = F(max(e[f"S2_{d}_36_{j}"] for j in "123"), min(e[f"S2_{d}_24_{j}"] for j in "123"), s0)
            c = F(max(e[n] for n in names[36]), min(e[n] for n in names[24]), s0)
            big = max(a, b, c)
            print(f"F(60) S2_{d}_{i}: a={a:.3g} b={b:.3g} c={c:.3g} 大きい方={big:.3g}（窓の {big / mado:.3g} 倍、{'内' if big <= mado else '超え'}）")

if __name__ == "__main__": main()
