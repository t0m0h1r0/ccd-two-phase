"""1 本の台本を全部の場合に流す。python nagasu.py a|b W。a：段 1 の台本 a（791bedce）で段 1 → その JSON を --mae に段 2。b：--dan 2。門は偽物、本物は呼べば落ちる。
速くするため、D と状態の cells は、同じ inode の物を 1 回だけ計る（台本の関数はそのまま呼ぶ）。"""
import importlib.util, json, os, sys, traceback
import numpy as np

which, W = sys.argv[1], os.path.abspath(sys.argv[2])
cases = json.load(open(W + "/cases.json"))
here = f"{W}/{which}/design/checks/980_g7d2_yomi_{which}"
sys.path.insert(0, here)
sys.path.insert(0, f"{W}/{which}")
import tools.ops.open_gate as OG


def real(*a, **k):
    raise AssertionError("本物の門か git の門が呼ばれた")


OG.require_open = OG._git = real
GATE = []


def fake(h, k):
    GATE.append(k)
    return "0" * 40


def ino(f):
    try:
        s = os.stat(f)
        return (s.st_ino, s.st_mtime_ns, s.st_size)
    except OSError:
        return None


def a_runner():
    import yomu_g7d2a as Y, d_g7a as DG
    s = importlib.util.spec_from_file_location("yomu_g7a", f"{W}/a/design/checks/980_g7_yomi_a/yomu_g7a.py")
    Z = importlib.util.module_from_spec(s); s.loader.exec_module(Z)
    cells0, cc, NA, DC = DG.cells, {}, {}, {}

    def cells(d, k):
        key = ino(f"{d}/s_{k:03d}.npz")
        if key not in cc:
            cc[key] = cells0(d, k)
        return cc[key]
    DG.cells = cells

    def retsu(d0, runs, N, M, rho, gamma, Rr, ks=None):
        o = {}
        for n, d in runs.items():
            v = []
            for k in range(M + 1):
                i0, i1 = ino(f"{d0}/s_{k:03d}.npz"), ino(f"{d}/s_{k:03d}.npz")
                key = (i0, i1, N, rho["L"])
                if key not in DC:
                    if (i0, N) not in NA:
                        try:
                            NA[i0, N] = DG.Nashi(*DG.jotai(d0, k), N)
                        except Exception as e:
                            NA[i0, N] = DG.Kake("無しの走り：" + str(e))
                    A = NA[i0, N]
                    if isinstance(A, Exception):
                        DC[key] = A
                    else:
                        try:
                            DC[key] = DG.D(A, *DG.jotai(d, k), rho, gamma, Rr)[0]
                        except (DG.Kake, DG.HiYuugen) as e:
                            DC[key] = e
                        except Exception as e:
                            DC[key] = DG.Kake(f"状態 {k}：{type(e).__name__}")
                if isinstance(DC[key], Exception):
                    v = DC[key]
                    break
                v.append(DC[key])
            o[n] = v
        return o

    cache1 = {}

    def one(c):
        hon = f"{W}/in/{c['dir']}/hon"
        ch1 = tuple(n for n in c["kae"] if n.endswith("_24_1"))
        if ch1 or () not in cache1:
            r1 = Z.yomu(hon, 1, None, fake, retsu, "nise_")
            cache1[ch1] = r1
        r1 = Y.kiyoi(cache1[ch1])
        f = W + "/mae.json"
        json.dump(r1, open(f, "w"), ensure_ascii=False, allow_nan=False)
        r = Y.kiyoi(Y.yomu(hon, 2, f, fake, retsu, "nise_"))
        json.dumps(r, allow_nan=False)
        runs = {}
        for q in (r1, r):
            for n, h in q["hashiri"].items():
                runs[n] = dict(fuda=h["fuda"], gyou=h["gyou"], sen={s: v.get("pass") for s, v in h["sen"].items() if v.get("ateru")}, wake=[str(x)[:160] for x in h["wake"]][:4])
        go = r["G7"]["go"]
        wk = " ".join(r["G7"]["wake"])
        return dict(runs=runs, G7=go or "付けない", riyuu=None if go else ("版" if r["han"]["chigai"] else "頭" if "頭の 1 行目が読めず" in wk else "設定"), juuyon=r["juuyon"]["go"] or "付けない", atama=sorted(r["atama_yomenai"]),
                    hajimenai=bool(r["hajimenai"] or r1["hajimenai"]), hajimenai_dan2=r["hajimenai"], tomeru=r["tomeru"], han=sorted(r["han"]["chigai"]), dan1_go=r1["dan_no_go"], dan2_go=r["dan_no_go"])
    return one


def b_runner():
    import yomi, dkyoku
    dk = dkyoku.Dkyoku(yomi.REPO)

    def one(c):
        r = yomi.clean(yomi.yomu(f"{W}/in/{c['dir']}", 2, fake, "nise_", dk))
        json.dumps(r, allow_nan=False)
        runs = {n: dict(fuda=h["fuda"], gyou=h["gyou"], sen={s: v.get("ok") for s, v in h["sen"].items() if s in ("12", "13", "15")}, wake=[str(x)[:160] for x in h["wake"]][:4]) for n, h in r["hashiri"].items()}
        k = r["kami_no_go"]
        g = k["G7"]
        riyuu = None
        if g.startswith("付けない"):
            riyuu, g = ("版" if "版" in g else "頭" if "頭が読めない" in g else "設定"), "付けない"
        f = [h["fuda"] for h in runs.values()]
        j = "付けない" if riyuu == "設定" or k["settei_no_chigai"] or riyuu else "未達" if "FAIL" in f else "判定不能" if any(x not in ("達成済み", "条件付き") for x in f) else "条件付き" if "条件付き" in f else "全部線の内"
        return dict(runs=runs, G7=g, riyuu=riyuu, juuyon=j, hajimenai=k["atarashiku_hajimenai"], tomeru=bool(k["FAIL"]), han=sorted(k["han_no_chigai"]), atama=sorted(k["atama_yomenai"]), atama2=k["atama2"])
    return one


one = a_runner() if which == "a" else b_runner()
out = {}
for i, c in enumerate(cases):
    try:
        out[c["dir"]] = one(c)
    except BaseException as e:
        out[c["dir"]] = dict(reigai=type(e).__name__ + ": " + str(e)[:200], tb=traceback.format_exc()[-600:])
    if i % 25 == 0:
        print(which, i, "/", len(cases), flush=True)
    if i == 2 and any("reigai" in v for v in out.values()):
        print([v for v in out.values() if "reigai" in v][0]); sys.exit(3)
json.dump(out, open(f"{W}/res_{which}.json", "w"), ensure_ascii=False, default=str)
print(which, "done", len(out), "例外", sum("reigai" in v for v in out.values()), "偽の門の呼び出し", len(GATE))
