"""#1292：流し直し 1 本と元の走りを、紙（README.md）の 7.2 節の線で比べる。値は出さない（出すのは語、違った欄とファイルの名と数、相対の差の最大、died の why だけ）。
python -I -B kurabe.py 元の走りの置き場 流し直しの置き場 --ichiran moto_sha256.txt
（置き場と同じ階に 名.run980.env.json が在る形。照らし 6「新しい木が版どおり」は台本の外：外れていれば、この台本は掛けずに「読めない」）"""
import argparse, hashlib, json, os, re
import numpy as np

SEN = 1e-10
NOZOKU = ("step_secs", "step_cpu", "rss_GB", "secs")          # rec の時間とメモリ
NOZOKU_KN = ("secs", "cpu", "rss_up_GB")
ARR = ("c1", "y1", "cm", "ym")                                # 相対の差の線を当てる配列
SUE = ("y1", "ym")                                            # 末の 2 成分と残りに分ける配列
REC = ("E", "area", "mass_L", "mass_H")


def yomu_log(d):
    r = dict(head=None, lines=None, end=None, rec={}, died=None, tsuzuki=False)
    with open(os.path.join(d, "log")) as f:
        for s in f:
            q = json.loads(s)
            if "head" in q: r["head"] = q["head"]
            elif "lines" in q: r["lines"] = q
            elif "rec" in q: r["rec"][q["rec"]["k"]] = q["rec"]
            elif "died" in q: r["died"] = str(q.get("why"))
            elif "done" in q: r["end"] = q
            if "paused" in q or "resumed" in q: r["tsuzuki"] = True
    return r


def kesu(r):
    r = {k: v for k, v in r.items() if k not in NOZOKU}
    if isinstance(r.get("kn"), dict): r["kn"] = {k: v for k, v in r["kn"].items() if k not in NOZOKU_KN}
    return r


def ji(x):
    return json.dumps(x, sort_keys=True)


def sha(f):
    with open(f, "rb") as h:
        return hashlib.sha256(h.read()).hexdigest()


def joutai(d):
    return {f for f in os.listdir(d) if re.fullmatch(r"(s|st)_\d{3}\.npz", f)}


def kitai_mei(m):
    return {f"s_{k:03d}.npz" for k in range(m + 1)} | {f"st_{k:03d}.npz" for k in range(1, m + 1)}


def ichiran_au(moto, ichiran, m):
    """相手の 2m+3 ファイル（状態・env.json・log）が、commit した sha256sum の一覧と全部同じか"""
    moto = moto.rstrip("/"); na = os.path.basename(moto); oya = os.path.dirname(moto) or "."
    L = dict(reversed(s.rstrip("\n").split(None, 1)) for s in open(ichiran) if s.strip())
    mei = {f"{na}.run980.env.json", f"{na}/log"} | {f"{na}/{f}" for f in kitai_mei(m)}
    return set(L) == mei and all(sha(os.path.join(oya, k)) == v for k, v in L.items())


def sa(a, b):
    """max|新 − 元| ÷ max|元|（複素数は複素数のまま引く）。非有限が在ってバイトが違えば inf"""
    a, b = np.asarray(a), np.asarray(b)
    if a.tobytes() == b.tobytes(): return 0.0
    if not (np.isfinite(a).all() and np.isfinite(b).all()): return float("inf")
    d = np.abs(b - a).max(); o = np.abs(a).max()
    if d == 0: return 0.0
    return float(d / o) if o > 0 else float("inf")


def kurabe(moto, shin, m, log_sha, ichiran):
    out = dict(go=None, terashi=[], why=None, chigau_file={}, chigau_rec={}, sotai_max=None)
    def owari(go): out["go"] = go; return out
    ng = out["terashi"]
    try:
        if sha(os.path.join(moto, "log")) != log_sha: ng.append("1 元の log の SHA-256")
        if not ichiran_au(moto, ichiran, m): ng.append("1 相手の SHA-256 の一覧")
        env = [json.load(open(d.rstrip("/") + ".run980.env.json")) for d in (moto, shin)]
        if ji(env[0]) != ji(env[1]): ng.append("2 env.json")
        R0, R1 = yomu_log(moto), yomu_log(shin)
        nuki = lambda h: ji({k: v for k, v in h.items() if k != "start_sha256"})
        if R0["head"] is None or R1["head"] is None or nuki(R0["head"]) != nuki(R1["head"]): ng.append("4 head")
    except Exception as e:
        ng.append(f"読めないファイル（{type(e).__name__}）"); return owari("読めない")
    if not ng and not R1["tsuzuki"] and R1["died"] is not None: out["why"] = R1["died"]; return owari("線の外")   # 照らし 1・2・4（と 6）が通り、paused・resumed の行が無く、died の行
    r0, r1, e0, e1 = R0["rec"], R1["rec"], R0["end"], R1["end"]
    if e1 is None: ng.append("3 流し直しの done の行が無い")
    if R1["tsuzuki"]: ng.append("流し直しに paused・resumed の行が在る")
    kitai = kitai_mei(m)
    if not (joutai(moto) == joutai(shin) == kitai): ng.append("5 状態のファイルの名の組")
    if e0 is None or set(r0) != set(range(m + 1)): ng.append("元の log の歩がそろわない")
    if ng: return owari("読めない")

    bit = True; uchi = True; saidai = 0.0
    for f in sorted(kitai):
        try:
            with np.load(os.path.join(moto, f)) as a, np.load(os.path.join(shin, f)) as b:
                if set(a.files) != set(b.files):
                    out["chigau_file"]["配列の名"] = out["chigau_file"].get("配列の名", 0) + 1; bit = uchi = False; continue
                for k in a.files:
                    x, y = a[k], b[k]
                    if x.dtype == y.dtype and x.shape == y.shape and x.tobytes() == y.tobytes(): continue
                    bit = False; out["chigau_file"][k] = out["chigau_file"].get(k, 0) + 1
                    if x.dtype != y.dtype or x.shape != y.shape: uchi = False
                    elif k in ARR:
                        for p, q in ([(x[:-2], y[:-2]), (x[-2:], y[-2:])] if k in SUE else [(x, y)]):
                            v = sa(p, q); saidai = max(saidai, v); uchi &= v <= SEN
                    else:                                    # cells と、ほかの名の配列は、値が同じである事
                        uchi &= bool(np.array_equal(x, y))
        except Exception as e:
            ng.append(f"{f} が読めない（{type(e).__name__}）"); return owari("読めない")

    def chigau(na): out["chigau_rec"][na] = out["chigau_rec"].get(na, 0) + 1
    h0, h1 = R0["head"], R1["head"]
    if h0.get("start_sha256") != h1.get("start_sha256"): chigau("start_sha256"); bit = False
    if ji(R0["lines"]) != ji(R1["lines"]): chigau("lines・CQ"); bit = False
    if ji(e0.get("E_next")) != ji(e1.get("E_next")): chigau("E_next"); bit = False
    if set(r0) != set(r1): chigau("歩の組"); bit = uchi = False
    for k in sorted(set(r0) & set(r1)):
        a, b = kesu(r0[k]), kesu(r1[k])
        for q in sorted(set(a) | set(b)):
            if q in a and q in b and ji(a[q]) == ji(b[q]): continue
            bit = False; chigau(q)
        for q in REC:
            if q not in a or q not in b: uchi = False; continue
            if ji(a[q]) == ji(b[q]): continue
            u, v = float(a[q]), float(b[q])
            d = abs(v - u) / abs(u) if np.isfinite(u) and np.isfinite(v) and u != 0 else float("inf")
            saidai = max(saidai, d); uchi &= d <= SEN
    out["sotai_max"] = saidai
    return owari("ビットで同じ" if bit else "線の内" if uchi else "線の外")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("moto"); p.add_argument("shin")
    p.add_argument("--ichiran", required=True, help="流す前に commit した、相手の sha256sum の一覧")
    p.add_argument("--m", type=int, default=320, help="歩の数（試し以外は替えない）")
    p.add_argument("--log-sha", default="74a6e520ed3cd72a0576da6e6b81fdee378afcfef4b8af1da777f2e44c72468a", help="元の log の SHA-256（試し以外は替えない）")
    a = p.parse_args()
    print(json.dumps(kurabe(a.moto, a.shin, a.m, a.log_sha, a.ichiran), ensure_ascii=False, indent=1))
