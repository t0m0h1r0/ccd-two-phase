"""#1311 の読み：格子 36・密度比 1000・粘性比 100 の 4 本の記録（DIR/log）から、終わりの射影 ③ と面積 ⑧ の歩の和を読み、表と語を出す。読むだけ。
使い方：yomi.py --hiraku --hyo <表の版 40 字> DIR DIR DIR DIR（DIR の最後の名が走りの名）。--hiraku が無ければ何も開かない。
開く前に tools/ops/open_gate.py の require_open(表の版, GUMI) を呼ぶ。記録は、主が読みの直前に固定した kiroku_sha256.txt と照らしてから読む。
出口：0 4 本とも読めた／3 読めない走りが在る／2 引数か、SHA-256 の表が無いか形が違う。
欄と定め：README.md。"""
import hashlib, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
GUMI = "1311-2kou"
SHA_LIST = os.path.join(HERE, "kiroku_sha256.txt")   # 1 行に「走りの名 SHA-256」。取る時に記録が無い走りは「-」
NAMES = ("MC_l_36_1", "MC_h_36_1", "S3_l_36_1", "S3_h_36_1")
N, M, T, CQ = 36, 720, 1.0, .01
H4 = 1.0/N**4
MEYASU = .1*H4                      # 目安の量（合否の線ではない）
LINE = CQ*(T/M)*H4                  # 射影の停止の線（1 歩）
Q8_UE = 1e-12                       # ⑧ の見込みの上の端（手の見積もり）。③ と和には置かない
W_LINE = "停止の線から出る数（確かめ直し。代理）"
W_WA = "代理の和（語を付けない）"
W_WAKARAN = "この抑えからは分からない"
W_WA_KOE = "⑧ だけで目安 .1h⁴ を超える（和も超える）"
MARUME = "③ の q′_n そのもの（厳密な結びの空間）と、③⑧ の丸めの分：読めない（この欄に無い）"


class Yomenai(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Yomenai(why)


def num(d, key, what):
    need(isinstance(d, dict) and key in d, "欄が無い：" + what)
    v = d[key]
    need(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v), "有限の数でない：" + what)
    return float(v)


def near(a, b, rel):
    return math.isclose(a, b, rel_tol=rel, abs_tol=0.0)


def read_log(path, name, want):
    """1 本の記録を照らして、2 項の歩の和を返す。want は固定した SHA-256。外れは Yomenai。"""
    try:
        with open(path, "rb") as f:
            raw = f.read()
        need(hashlib.sha256(raw).hexdigest() == want, "記録の SHA-256 が固定した表と違う")
        rows = [json.loads(s) for s in raw.decode("utf-8").splitlines() if s.strip()]
    except (OSError, UnicodeDecodeError, ValueError) as e:
        raise Yomenai("記録が読めない（%s）" % type(e).__name__)
    need(rows and all(isinstance(r, dict) for r in rows), "記録の行の形が違う")
    need(not any("died" in r for r in rows), "走りが止まった（died）")
    need(sum(r.get("done") is True for r in rows) == 1, "終わりの行（done）が 1 つでない")
    heads = [r["head"] for r in rows if "head" in r]
    lines = [r for r in rows if "lines" in r]
    need(len(heads) == 1 and len(lines) == 1, "head か lines の行が 1 つでない")
    h = heads[0]
    kind, drop, _, pos = name.split("_")
    need(isinstance(h, dict) and (h.get("name"), h.get("kind"), h.get("drop"), h.get("pos")) == (name, kind, drop, pos), "head の名が置き場の名と違う")
    need(h.get("kn") is True, "kn の足しの無い走り")
    need(num(h, "N", "head.N") == N and num(h, "M", "head.M") == M, "格子か歩の数が表と違う")
    need(near(num(h, "T", "head.T"), T, 1e-12) and near(num(h, "tau", "head.tau"), T/M, 1e-12), "時刻か刻みが表と違う")
    rl, rh, ml, mh = (num(h, k, "head." + k) for k in ("rL", "rH", "muL", "muH"))
    need(min(rl, rh, ml, mh) > 0 and near(max(rl, rh)/min(rl, rh), 1000, 1e-9) and near(max(ml, mh)/min(ml, mh), 100, 1e-9), "密度比か粘性比が表と違う")
    need(num(h, "CQ", "head.CQ") == CQ and num(h, "DEEP", "head.DEEP") == 0, "停止の線の設定が表と違う")
    need(near(num(lines[0]["lines"], "solve", "lines.solve"), LINE, 1e-12), "射影の停止の線が表と違う")
    recs = [r["rec"] for r in rows if "rec" in r]
    need(all(isinstance(r, dict) for r in recs) and [r.get("k") for r in recs] == list(range(M + 1)), "歩の欠けか重なり（0..%d）" % M)
    a0 = num(recs[0], "area", "歩 0 の area")
    need(a0 > 0, "歩 0 の area が正でない")
    q, a = [], []
    for k in range(1, M + 1):
        r = recs[k]
        e = num(r.get("kn"), "dual_e", "歩 %d の kn.dual_e" % k)
        s = num(r.get("stop"), "solve", "歩 %d の stop.solve" % k)
        need(e >= 0, "歩 %d の dual_e が負" % k)
        need(s <= LINE*(1 + 1e-12), "歩 %d の stop.solve が停止の線を超える（終わった走りと食い違う）" % k)
        need(e <= s*(1 + 1e-6), "歩 %d の dual_e が stop.solve より大きい（欄の定めの読みと食い違う）" % k)
        q.append(e)
        a.append(abs(num(r, "area", "歩 %d の area" % k) - a0))
    v = dict(Q3=math.fsum(q), Q8=math.fsum(a))
    v["wa"] = v["Q3"] + v["Q8"]
    files = h.get("sha256") if isinstance(h.get("sha256"), dict) else {}
    return dict(values=v, log_sha256=hashlib.sha256(raw).hexdigest(), files=files, max_dual_e=max(q), max_area_diff=max(a))


def word(key, v, q8=0.0):
    """key は Q3（代理）・Q8（値）・wa（代理を含む和。q8 は ⑧ の和）。代理が目安を超えても、量が超えたとは言わない。"""
    if key == "Q3":
        return W_WAKARAN if v > MEYASU else W_LINE
    if key == "wa":
        if q8 > MEYASU:
            return W_WA_KOE
        return W_WAKARAN if v > MEYASU else W_WA
    if v == 0:
        w = "この評価で 0"
    elif v <= Q8_UE*(1 + 1e-9):
        w = "見込みの大きさの内"
    else:
        w = "見込みより大きい（上の端の %.3g 倍）" % (v/Q8_UE)
    if v > MEYASU:
        w += "。目安 .1h⁴ を超えた"
    return w


def sha_of(path):
    try:
        with open(path, "rb") as f:
            return hashlib.sha256(f.read()).hexdigest()
    except OSError:
        return None


def load_sha_list(path):
    """固定した SHA-256 の表。4 本の名がちょうど 1 行ずつでなければ None。"""
    try:
        with open(path, encoding="utf-8") as f:
            rows = [s.split() for s in f.read().splitlines() if s.strip()]
    except (OSError, UnicodeDecodeError):
        return None
    if not all(len(r) == 2 and re.fullmatch("[0-9a-f]{64}|-", r[1]) for r in rows) or sorted(r[0] for r in rows) != sorted(NAMES):
        return None
    return dict(rows)


def open_permit(hyo):
    sys.path.insert(0, REPO)
    from tools.ops.open_gate import require_open
    return require_open(hyo, GUMI)


def main(argv, gate=open_permit, out=print, sha_list=SHA_LIST):
    if not (len(argv) == 7 and argv[0] == "--hiraku" and argv[1] == "--hyo" and re.fullmatch("[0-9a-f]{40}", argv[2])):
        out("開かない：使い方は yomi.py --hiraku --hyo <表の版 40 字> DIR DIR DIR DIR")
        return 2
    dirs = {os.path.basename(os.path.normpath(d)): d for d in argv[3:]}
    if sorted(dirs) != sorted(NAMES):
        out("開かない：走りの名は %s の 4 つ" % "・".join(NAMES))
        return 2
    permit = gate(argv[2])          # 許しが無ければここで止まる。これより前に記録を開かない
    want = load_sha_list(sha_list)
    if want is None:
        out("開かない：記録の SHA-256 の表（kiroku_sha256.txt）が無いか形が違う")
        return 2
    stop_here = sha_of(os.path.join(REPO, "crest", "step", "setups", "stop_tau_h4", "stop.py"))
    runs, bad = {}, 0
    for name in NAMES:
        try:
            r = read_log(os.path.join(dirs[name], "log"), name, want[name])
        except Yomenai as e:
            runs[name] = dict(yomenai=str(e))
            bad += 1
            continue
        v = r["values"]
        r["bai"] = {k: v[k]/MEYASU for k in v}
        r["go"] = {k: word(k, v[k], v["Q8"]) for k in v}
        r["stop_py"] = "一致" if stop_here is not None and r["files"].get("stop.py") == stop_here else "違うか照らせない"
        runs[name] = r
    out(json.dumps(dict(hyo=argv[2], permit_main=permit, yomi_sha256=sha_of(os.path.abspath(__file__)), sha_list_sha256=sha_of(sha_list), meyasu=MEYASU, line=LINE, q8_ue=Q8_UE, yomenai_bun=MARUME, runs=runs), ensure_ascii=False, allow_nan=False, indent=1))
    out("| 走り | ③（代理）の和 | ③ ÷ .1h⁴ | ⑧ の和 | ⑧ ÷ .1h⁴ | 2 項の和 ÷ .1h⁴ | ③ の語 | ⑧ の語 | 2 項の和の語 |")
    out("|---|---|---|---|---|---|---|---|---|")
    for name in NAMES:
        r = runs[name]
        if "yomenai" in r:
            out("| %s | | | | | | 読めない：%s | 同 | 同 |" % (name, r["yomenai"]))
            continue
        v, b, g = r["values"], r["bai"], r["go"]
        out("| %s | %.4g | %.4g | %.4g | %.4g | %.4g | %s | %s | %s |" % (name, v["Q3"], b["Q3"], v["Q8"], b["Q8"], b["wa"], g["Q3"], g["Q8"], g["wa"]))
    out(MARUME + "。")
    out("添え：格子 36 の 1 点だけで、冪も次数も言わない。R の項は 13 の内の 2 つだけで、残りは測っていない（R が小さいとは言わない）。走りは 4 本を全部書き、平均も選びもしない。.1h⁴ は目安で、合否の線ではない。")
    return 3 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
