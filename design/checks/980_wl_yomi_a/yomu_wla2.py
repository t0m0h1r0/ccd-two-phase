"""#980：波 W（中が軽い滴、1 区間 256 点）の段 2 を読む台本 a（組 980-Wl-256-dan2）。値の前に書いた。読みは README_dan2.md。
  python yomu_wla2.py ROOT [--s0 DIR]                          値を出さない：14 本の札・歩の数・外れの訳だけ
  python yomu_wla2.py ROOT --hiraku --ki KI --s0 DIR --out F   値を開く（main の now.md の許しの行が要る）
  --kime 番号：流していない・途中の走りが在るまま開く時の、P 統括の決めの投稿
土台は yomu_wla.py（735aee56。丑の直しの入った版。SHA-256 で照らす）。足すのは、始めの速度 y1 の照らし（P 統括 8189024269 の 1）、外れた位置の log が空の走りを INVALID にする事（8190287283 の子）、床の 2 つの分の出し。段 1 だけの読みは yomu_wla.py でする。"""
import sys, os, re, json, itertools, hashlib, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import yomu_wla as A
DODAI = "dee632d022646fa3f641aab8962e3bc9b309294d4c034da75b4b82ce6cdd45b3"                # yomu_wla.py（735aee5645de86449418cdfc830e1fa20d48006d。0b900995 に丑の 1 か所を直した物）
def sha(f): return hashlib.sha256(open(f, "rb").read()).hexdigest()
if sha(A.__file__) != DODAI: raise SystemExit("止まる：土台の yomu_wla.py が、名指した版（735aee56）と違う")
HABA = 1e-10                                                                              # max|Δy1| / max(max|y1|, 1) の幅（8189024269 の 1）
_hashiri, _hajime, _hantei = A.hashiri, A.hajime, A.hantei

def hashiri(root, name, hiraku=True):
    """土台の読みに、s_000 の y1（始めの速度の係数）を足す"""
    r = _hashiri(root, name, hiraku); f = os.path.join(root, name, "s_000.npz"); r["y1"] = None; r["kara"] = os.path.exists(os.path.join(root, name, "log")) and not r["kiroku"]      # log が在って空（始まってすぐ殺された）
    if not hiraku or not os.path.exists(f): return r
    try:
        with np.load(f, allow_pickle=False) as q: y = np.asarray(q["y1"]) if "y1" in q else None
    except Exception: return r                                                            # s_000 が読めない事は、土台が札にしている
    if y is not None and y.dtype.kind == "f": r["y1"] = y; r["y1_sha"] = hashlib.sha256(y.tobytes()).hexdigest(); return r
    t = "s_000 に y1 が無い（始めの速度を照らせない）"
    if A.toku(name)[0] != 48 or r["ban"] == 6: r["chui"] = r["chui"] + [t]                # 対の無い格子と、途中の走りは、並べるだけ
    else: r["wake"] = r["wake"] + [t]; r["ban"] = r["ban"] or 7; r["fuda"] = "INVALID"      # done の在る走りの欠け（元の表の 4.1 節の行 1）
    return r
def kuraberu(a, b):
    """始めの速度の差：max|Δy1| / max(max|y1|, 1)。max|y1| は 2 本の大きい方。長さが違えば None"""
    if a.shape != b.shape: return None
    with np.errstate(all="ignore"): return float(np.max(np.abs(a - b), initial=0.)/max(np.max(np.abs(a), initial=0.), np.max(np.abs(b), initial=0.), 1.))
def hayasa(Q, na):
    """同じ格子・同じ位置の走りの対の全部で、y1 を照らす。戻り：(札を直した Q, 対の並び, {超えた位置の名: {SHA: [走り]}})"""
    Q = {m: dict(Q[m]) for m in na}; tsui, koe = [], {}
    for g in dict.fromkeys(A.toku(m)[:2] for m in na):
        ms = [m for m in na if A.toku(m)[:2] == g]; yo = [m for m in ms if Q[m].get("y1") is not None]; na_ = f"格子 {g[0]}・位置 {g[1]}"; dame = []
        for a, b in itertools.combinations(yo, 2):
            o = Q[a]["y1_sha"] == Q[b]["y1_sha"] and Q[a]["y1"].shape == Q[b]["y1"].shape; d = 0. if o else kuraberu(Q[a]["y1"], Q[b]["y1"]); ok = o or (d is not None and d <= HABA)      # NaN は「以下」でないので、同じとしない
            tsui.append(dict(ichi=na_, a=a, b=b, sha_onaji=o, sa=d, onaji=ok)); ok or dame.append((a, b))
        if not dame: continue
        v = koe[na_] = {}
        for m in yo: v.setdefault(Q[m]["y1_sha"], []).append(m)
        for m in ms:
            q = Q[m]
            if not q["kiroku"]: continue                                                  # 始まっていない走りは NOT RUN のまま（8184284558 と同じ扱い）
            if q["ban"] is None or q["ban"] > 5: q["ban"] = 5
            q["fuda"] = "INVALID"; q["wake"] = q["wake"] + [f"始めの速度 y1 の差が、{na_} の中で幅 {HABA:g} を超えた（この位置の走りは全部 INVALID）"]
    return Q, tsui, koe
KYOKU, SOKU = "始めの状態の SHA が、同じ格子・位置の中で違う", f"始めの速度 y1 の差が、同じ格子・位置の中で幅 {HABA:g} を超えた"
def hantei(Q, s0=None, aa=None):
    """段 2（14 本）の語。土台の hantei に、y1 で外れた位置を、始めの曲線の SHA が違う位置と同じ扱いで渡す"""
    mem = {}
    def hj(Q, na):
        Q, k = _hajime(Q, na); Q, mem["tsui"], mem["koe"] = hayasa(Q, na); mem["kyoku"] = dict(k)
        for m in na:      # 子（8190287283）：曲線か y1 が外れる位置の、log が空の走りは INVALID（NOT RUN にしない）
            p = "格子 {}・位置 {}".format(*A.toku(m)[:2])
            if Q[m].get("kara") and (p in k or p in mem["koe"]):
                q = Q[m]; q["ban"] = 5; q["fuda"] = "INVALID"; q["wake"] = q["wake"] + [f"log が空の走りが、始めの状態が外れる {p} に在る（INVALID。8190287283 の子）"]
        return Q, {**k, **{f"{p}（始めの速度 y1）": v for p, v in mem["koe"].items()}}
    A.hajime = hj
    try: o = _hantei(Q, 2, s0, aa)
    finally: A.hajime = _hajime
    if mem["koe"]:
        for k in ("kumi", "i", "G4"): o[k] = o[k].replace(KYOKU, "。".join(([KYOKU] if mem["kyoku"] else []) + [SOKU]))
        o["chui"] += [f"始めの速度 y1 の差が幅を超えた対（P 統括へ）：{x['a']} と {x['b']}、差 {A.ji(x['sa'], '.3e') if x['sa'] is not None else '長さが違う'}" for x in mem["tsui"] if not x["onaji"]]
    o["hajime_wakare"] = mem["kyoku"]; o["y1_wakare"] = mem["koe"]; o["y1_tsui"] = mem["tsui"]; o["y1_sha"] = {m: Q[m].get("y1_sha") for m in A.ZENBU}; return o
def hyouji(o):
    p = print; p(f"始めの速度 y1 の照らし（差 = max|Δy1| / max(max|y1|, 1)、幅 {HABA:g}。8189024269）：\n\n| 位置 | 対 | SHA-256 | 差 | 読み |\n" + "| --- "*5 + "|")
    for x in o["y1_tsui"]: p(f"| {x['ichi']} | {x['a']} と {x['b']} | {'同じ' if x['sha_onaji'] else '違う'} | {'長さが違う' if x['sa'] is None else format(x['sa'], '.3e')} | {'同じ' if x['onaji'] else '**超えた**'} |")
    nai = [m for m in A.ZENBU if A.toku(m)[0] == 48 and not o["y1_sha"][m]]
    if nai: p("y1 を照らせない走り：" + "、".join(nai))
    p(""); A.hyouji(o); p("床 F_a の 2 つの分（割る数は ε√(8πγR) = {:.6e}）：".format(A.WARU) + "、".join(f"位置 {k}：e_n の和 " + "・".join(A.ji(o["hashiri"][m]["F_a_nokori"]) for m in v["F_a"]) + f"（60・120・240・480 歩）、S0 の 10 倍 {A.ji(v['S0_bun'])}" for k, v in o["yuka"].items()))
def main(a=None, nmon=None):
    P = argparse.ArgumentParser(); P.add_argument("root"); P.add_argument("--hiraku", action="store_true")
    for k in ("ki", "s0", "kime", "out"): P.add_argument("--" + k)
    a = P.parse_args(a)
    if not a.hiraku: return A.main([a.root, "--dan", "2"] + (["--s0", a.s0] if a.s0 else []))
    if not a.ki or not a.out: raise SystemExit("開かない：--ki と --out が要る")
    if not a.s0: raise SystemExit("止まる：床の S0 の走り（--s0）が無い。値は出さない")
    na = A.ZENBU; yo = [x for x in sorted(os.listdir(a.root)) if x.startswith("W_l_") and x not in na]; mada = [m for m in na if _hashiri(a.root, m, False)["fuda"] == "NOT RUN"]
    if yo: print("数えない置き場（組の名でない）：" + "、".join(yo))
    if mada and not re.fullmatch(r"\d{6,}", a.kime or ""): raise SystemExit("開かない：終わっていない走りが在る（" + "、".join(mada) + "）。P 統括が止めると決めた後なら --kime 番号")
    if nmon is None: sys.path.insert(0, os.path.abspath(os.path.join(HERE, "../../.."))); from tools.ops.open_gate import require_open as nmon
    yurushi = nmon(A.HYOU, A.KUMI[2]); s0 = A.yomu_s0(a.s0); A.kariru(a.ki)
    o = hantei({m: hashiri(a.root, m) for m in na}, s0); o["kai"] = A.kai(a.ki); o.update(yurushi=yurushi, kime=a.kime, daihon={"yomu_wla2.py": sha(__file__), "yomu_wla.py": DODAI}); hyouji(o)
    with open(a.out, "w") as f: json.dump(o, f, ensure_ascii=False, indent=1)
    return 0
if __name__ == "__main__": sys.exit(main())
