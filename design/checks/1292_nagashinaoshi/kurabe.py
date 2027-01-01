"""#1292：流し直し 1 本と元の走りを、紙（README.md）の 4 節の線で比べる。値は出さない（出すのは語、違った欄とファイルの名と数、相対の差の最大だけ）。
python -I -B kurabe.py 元の走りの置き場 流し直しの置き場   （置き場と同じ階に 名.run980.env.json が在る形）"""
import argparse, hashlib, json, os, re
import numpy as np

SEN = 1e-10
NOZOKU = ("step_secs", "step_cpu", "rss_GB", "secs")          # rec の時間とメモリ
NOZOKU_KN = ("secs", "cpu", "rss_up_GB")
ARR = ("c1", "y1", "cm", "ym")                                # 相対の差の線を当てる配列
REC = ("E", "area", "mass_L", "mass_H")


def yomu_log(d):
    head = lines = end = None; rec = {}; died = False
    with open(os.path.join(d, "log")) as f:
        for s in f:
            q = json.loads(s)
            if "head" in q: head = q["head"]
            elif "lines" in q: lines = q
            elif "rec" in q: rec[q["rec"]["k"]] = q["rec"]
            elif "died" in q: died = True
            elif "done" in q: end = q
    return head, lines, rec, end, died


def kesu(r):
    r = {k: v for k, v in r.items() if k not in NOZOKU}
    if isinstance(r.get("kn"), dict): r["kn"] = {k: v for k, v in r["kn"].items() if k not in NOZOKU_KN}
    return r


def ji(x):
    return json.dumps(x, sort_keys=True)


def joutai(d):
    return {f for f in os.listdir(d) if re.fullmatch(r"(s|st)_\d{3}\.npz", f)}


def sa(a, b, moto_max):
    """|新 − 元| の最大を元の大きさで割る。非有限は同じ場所に同じ物が在る時だけ 0 と数える"""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    onaji = (a == b) | (np.isnan(a) & np.isnan(b))
    if onaji.all(): return 0.0
    d = np.abs(b - a)[~onaji].max()
    return float(d / moto_max) if moto_max > 0 and np.isfinite(d) and np.isfinite(moto_max) else float("inf")


def kurabe(moto, shin, m, log_sha):
    out = dict(go=None, terashi=[], chigau_file={}, chigau_rec={}, sotai_max=None)
    def owari(go): out["go"] = go; return out
    ng = out["terashi"]
    try:
        if hashlib.sha256(open(os.path.join(moto, "log"), "rb").read()).hexdigest() != log_sha: ng.append("1 元の log の SHA-256")
        env = [json.load(open(d.rstrip("/") + ".run980.env.json")) for d in (moto, shin)]
        if ji(env[0]) != ji(env[1]): ng.append("2 env.json")
        h0, l0, r0, e0, _ = yomu_log(moto); h1, l1, r1, e1, died = yomu_log(shin)
        nuki = lambda h: ji({k: v for k, v in h.items() if k != "start_sha256"})
        if h0 is None or h1 is None or nuki(h0) != nuki(h1): ng.append("4 head")
    except (OSError, ValueError, KeyError) as e:
        ng.append(f"読めないファイル（{type(e).__name__}）"); return owari("読めない")
    if not ng and died: return owari("線の外")          # 照らし 1・2・4 が通り、流し直しだけが歩の途中で died
    if e1 is None: ng.append("3 流し直しの done の行が無い")
    kitai = {f"s_{k:03d}.npz" for k in range(m + 1)} | {f"st_{k:03d}.npz" for k in range(1, m + 1)}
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
                        v = sa(x, y, float(np.abs(x).max()) if x.size else 0.0); saidai = max(saidai, v); uchi &= v <= SEN
                    else:                                    # cells と、ほかの名の配列は、値が同じである事
                        uchi &= bool(np.array_equal(x, y))
        except (OSError, ValueError) as e:
            ng.append(f"{f} が読めない（{type(e).__name__}）"); return owari("読めない")

    def chigau(na): out["chigau_rec"][na] = out["chigau_rec"].get(na, 0) + 1
    if h0.get("start_sha256") != h1.get("start_sha256"): chigau("start_sha256"); bit = False
    if ji(l0) != ji(l1): chigau("lines・CQ"); bit = False
    if ji(e0.get("E_next")) != ji(e1.get("E_next")): chigau("E_next"); bit = False
    if set(r0) != set(r1): chigau("歩の組"); bit = uchi = False
    for k in sorted(set(r0) & set(r1)):
        a, b = kesu(r0[k]), kesu(r1[k])
        for q in sorted(set(a) | set(b)):
            if q in a and q in b and ji(a[q]) == ji(b[q]): continue
            bit = False; chigau(q)
        for q in REC:
            if q not in a or q not in b: uchi = False; continue
            v = sa(a[q], b[q], abs(float(a[q]))); saidai = max(saidai, v); uchi &= v <= SEN
    out["sotai_max"] = saidai
    return owari("ビットで同じ" if bit else "線の内" if uchi else "線の外")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("moto"); p.add_argument("shin")
    p.add_argument("--m", type=int, default=320, help="歩の数（試し以外は替えない）")
    p.add_argument("--log-sha", default="74a6e520ed3cd72a0576da6e6b81fdee378afcfef4b8af1da777f2e44c72468a", help="元の log の SHA-256（試し以外は替えない）")
    a = p.parse_args()
    print(json.dumps(kurabe(a.moto, a.shin, a.m, a.log_sha), ensure_ascii=False, indent=1))
