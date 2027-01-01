"""kurabe.py の試し（作った小さい置き場だけ。本物の走りは開かない）。python -I -B tameshi_kurabe.py"""
import hashlib, importlib.util, json, os, shutil, tempfile
import numpy as np

spec = importlib.util.spec_from_file_location("kurabe", os.path.join(os.path.dirname(os.path.abspath(__file__)), "kurabe.py"))
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
M = 2


def tsukuru(d, secs=1.0, dE=0.0, dy=0.0, dy_sue=0.0, dc_im=0.0, nan=None, cells=0, died=False, resumed=False, env="a", head="h", nashi=None, E_next=2.0):
    os.makedirs(d)
    json.dump({"e": env}, open(d + ".run980.env.json", "w"))
    L = [{"head": {"name": head, "start_sha256": "s"}}, {"lines": {"curve": 1}, "CQ": 2}]
    if resumed: L.append({"resumed": 1})
    for k in range(M + 1):
        L.append({"rec": {"k": k, "E": 1.0 + dE, "area": 3.0, "mass_L": 1.0, "mass_H": 2.0, "sat": float("nan"), "secs": secs, "step_cpu": secs, "kn": {"secs": secs, "n": 1}}})
    L.append({"died": 2, "why": "w"} if died else {"done": True, "secs": secs, "cpu": secs, "peak_GB": secs, "E_next": E_next})
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in L))
    y1 = np.array([1.0 + dy, 0.5, 1000.0 + dy_sue, 0.0])
    if nan: y1[1] = np.frombuffer(bytes.fromhex(nan), dtype=float)[0]
    for k in range(M + 1):
        np.savez(f"{d}/s_{k:03d}.npz", c1=np.ones(3) + 1j * (1.0 + dc_im), y1=y1, cells=np.array([cells, 0]))
    for k in range(1, M + 1):
        np.savez(f"{d}/st_{k:03d}.npz", cm=np.ones(2) + 0j, ym=np.zeros(4))
    if nashi: os.remove(f"{d}/{nashi}")


def ichiran(t):
    mei = ["moto.run980.env.json", "moto/log"] + [f"moto/{f}" for f in sorted(K.kitai_mei(M))]
    open(t + "/sha.txt", "w").write("".join(f"{K.sha(t + '/' + n)}  {n}\n" for n in mei))


def hiku(kw, moto_kw=None, ato=None, mae=None, sha=None):
    t = tempfile.mkdtemp()
    try:
        tsukuru(t + "/moto", **(moto_kw or {})); tsukuru(t + "/shin", **kw); ichiran(t)
        if mae: mae(t)
        if ato: ato(t)
        s = sha or hashlib.sha256(open(t + "/moto/log", "rb").read()).hexdigest()
        return K.kurabe(t + "/moto", t + "/shin", M, s, t + "/sha.txt")
    finally:
        shutil.rmtree(t)


N1, N2 = "000000000000f87f", "010000000000f87f"          # ビットの違う 2 つの NaN
REI = [
    ("同じ", dict(kw={}), "ビットで同じ"),
    ("時間とメモリだけ違う", dict(kw={"secs": 9.0}), "ビットで同じ"),
    ("状態が 1e-12 違う", dict(kw={"dy": 1e-12}), "線の内"),
    ("状態が 1e-8 違う", dict(kw={"dy": 1e-8}), "線の外"),
    ("末の 2 成分が大きくても、残りは残りの max で見る（1e-8）", dict(kw={"dy": 1e-8}), "線の外"),
    ("末の 2 成分だけ 1e-12 の相対で違う", dict(kw={"dy_sue": 1e-9}), "線の内"),
    ("末の 2 成分だけ 1e-8 の相対で違う", dict(kw={"dy_sue": 1e-5}), "線の外"),
    ("c1 の虚部だけ 1e-8 違う", dict(kw={"dc_im": 1e-8}), "線の外"),
    ("c1 の虚部だけ 1e-12 違う", dict(kw={"dc_im": 1e-12}), "線の内"),
    ("同じ NaN が両方に在る", dict(kw={"nan": N1}, moto_kw={"nan": N1}), "ビットで同じ"),
    ("NaN のビットが違う", dict(kw={"nan": N2}, moto_kw={"nan": N1}), "線の外"),
    ("E が 1e-12 違う", dict(kw={"dE": 1e-12}), "線の内"),
    ("E が 1e-8 違う", dict(kw={"dE": 1e-8}), "線の外"),
    ("cells が違う", dict(kw={"cells": 1}), "線の外"),
    ("E_next だけ違う（線に入れない欄）", dict(kw={"E_next": 5.0}), "線の内"),
    ("状態のファイルが欠ける", dict(kw={"nashi": "st_002.npz"}), "読めない"),
    ("env が違う", dict(kw={"env": "b"}), "読めない"),
    ("head が違う", dict(kw={"head": "x"}), "読めない"),
    ("元の log の SHA-256 が違う", dict(kw={}, sha="0" * 64), "読めない"),
    ("相手の状態が一覧の後で替わった", dict(kw={}, ato=lambda t: np.savez(t + "/moto/s_001.npz", c1=np.zeros(3))), "読めない"),
    ("一覧の行が欠ける", dict(kw={}, mae=lambda t: open(t + "/sha.txt", "r+").truncate(70)), "読めない"),
    ("流し直しに resumed の行", dict(kw={"resumed": True}), "読めない"),
    ("流し直しだけが died", dict(kw={"died": True}), "線の外"),
    ("died でも env が違う", dict(kw={"died": True, "env": "b"}), "読めない"),
    ("died でも resumed の行が在る", dict(kw={"died": True, "resumed": True}), "読めない"),
    ("途中で切れた npz", dict(kw={}, ato=lambda t: os.truncate(t + "/shin/s_001.npz", 60)), "読めない"),
    ("流し直しの log が無い", dict(kw={}, ato=lambda t: os.remove(t + "/shin/log")), "読めない"),
    ("壊れた npz", dict(kw={}, ato=lambda t: open(t + "/shin/s_001.npz", "w").write("x")), "読めない"),
]
ng = 0
for na, a, kitai in REI:
    q = hiku(**a); ok = q["go"] == kitai; ng += not ok
    print("OK" if ok else "NG", na, "→", q["go"], "" if ok else q)
print(f"{len(REI)} rows, {ng} bad")
raise SystemExit(1 if ng else 0)
