"""#1084 の数え直し：V_1084_kazoe.py IN 。IN は記録の写し（N-kakuho と N-kakuho2 を含む置き場）。
出すのは SHA・秒・メモリ・歩の数・ファイルの数と時刻の順だけ。状態の配列は SHA に入れるだけで、値は出さない。"""
import glob, hashlib, json, os, statistics as st, sys
import numpy as np
IN = sys.argv[1]
SETS = dict(g7=("N-kakuho", "PS_l_24_1_320", 20), m4=("N-kakuho2", "MA_l_36_1_720", 10), m4_first=("N-kakuho", "MA_l_36_1_720", 10))
ORDER = ("1a", "2b", "3b", "4a")

def sha_of(d):      # kakuho.py の state_sha と同じ定義
    fs = sorted(glob.glob(d + "/s_*.npz") + glob.glob(d + "/st_*.npz")); h = hashlib.sha256()
    for f in fs:
        with np.load(f) as z:
            for k in sorted(z.files):
                a = z[k]; h.update(repr((os.path.basename(f), k, a.dtype.str, a.shape)).encode()); h.update(a.tobytes())
    return fs, h.hexdigest()

for key, (place, name, steps) in SETS.items():
    q = key.split("_")[0]; res, spans, envs = {}, [], []
    rec = None if key == "m4_first" else json.load(open(f"{IN}/{place}/kekka_{q}.json"))
    for o in ORDER:
        run = f"{IN}/{place}/{q}_{o}"; d = f"{run}/{name}"
        secs, peak, paused, ks = [], None, None, []
        for line in open(d + "/log"):
            j = json.loads(line)
            if "rec" in j and j["rec"]["k"] > 0:
                secs.append(j["rec"]["step_secs"]); ks.append(j["rec"]["k"])
            if "paused" in j:
                paused, peak = j["paused"], j["peak_GB"]
        fs, sha = sha_of(d)
        envf = f"{d}.run980.env.json"
        envs.append(open(envf, "rb").read())
        t0, t1 = os.path.getmtime(envf), os.path.getmtime(d + "/log"); spans.append((t0, t1))
        complete = paused == steps and ks == list(range(1, steps + 1)) and len(fs) == 2 * steps + 1
        med = st.median(secs) if secs else None
        r = dict(med=med, peak=peak, sha=sha, complete=complete)
        res[o] = r
        line = f"{key} {o}: complete={complete} nsteps={len(secs)} files={len(fs)} secs_med={med} peak_GiB={peak} sha={sha}"
        if rec:
            x = next(v for v in rec["runs"] if v["tag"] == f"{q}_{o}")
            line += f" | json一致 sha={x['sha'] == sha} secs={x['step_secs_med'] == med} peak={x['peak_GB'] == peak}"
        print(line)
    print(f"{key} 順（前の終わり < 次の始め）:", all(spans[i][1] < spans[i + 1][0] for i in range(3)), "| env.json 4 本同じ:", len(set(envs)) == 1)
    done = [o for o in ORDER if res[o]["complete"]]
    print(f"{key} 済んだ本={done} 済んだ本の SHA 同じ={len({res[o]['sha'] for o in done}) == 1}")
    if len(done) == 4:
        a, b = [res["1a"], res["4a"]], [res["2b"], res["3b"]]
        sr = st.mean(r["med"] for r in b) / st.mean(r["med"] for r in a)
        pk = max(r["peak"] for r in b); pr = pk / max(r["peak"] for r in a)
        print(f"{key} 秒の比={sr!r} 0.95以下={sr <= 0.95} | メモリ比={pr!r} 1.5以下={pr <= 1.5} | 足すの最大={pk!r} GiB 3GB以下={pk * 2**30 <= 3e9}")
        print(f"{key} 足す÷今のまま の組ごと:", {f"{i}/{j}": round(res[i]['med'] / res[j]['med'], 4) for i in ('2b', '3b') for j in ('1a', '4a')})
