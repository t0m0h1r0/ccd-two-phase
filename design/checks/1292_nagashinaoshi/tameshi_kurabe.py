"""kurabe.py の試し（作った小さい置き場だけ。本物の走りは開かない）。python -I -B tameshi_kurabe.py"""
import hashlib, importlib.util, json, os, shutil, tempfile
import numpy as np

spec = importlib.util.spec_from_file_location("kurabe", os.path.join(os.path.dirname(os.path.abspath(__file__)), "kurabe.py"))
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
M = 2


def tsukuru(d, secs=1.0, dE=0.0, dy=0.0, cells=0, died=False, env="a", head="h", nashi=None, E_next=2.0):
    os.makedirs(d)
    json.dump({"e": env}, open(d + ".run980.env.json", "w"))
    L = [{"head": {"name": head, "start_sha256": "s"}}, {"lines": {"curve": 1}, "CQ": 2}]
    for k in range(M + 1):
        L.append({"rec": {"k": k, "E": 1.0 + dE, "area": 3.0, "mass_L": 1.0, "mass_H": 2.0, "sat": float("nan"), "secs": secs, "step_cpu": secs, "kn": {"secs": secs, "n": 1}}})
    L.append({"died": 2} if died else {"done": True, "secs": secs, "cpu": secs, "peak_GB": secs, "E_next": E_next})
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in L))
    for k in range(M + 1):
        np.savez(f"{d}/s_{k:03d}.npz", c1=np.ones(3), y1=np.array([1.0 + dy, 0.0]), cells=np.array([cells, 0]))
    for k in range(1, M + 1):
        np.savez(f"{d}/st_{k:03d}.npz", cm=np.ones(2), ym=np.zeros(2))
    if nashi: os.remove(f"{d}/{nashi}")


def hiku(kw, ato=None, sha=None):
    t = tempfile.mkdtemp()
    try:
        tsukuru(t + "/moto"); tsukuru(t + "/shin", **kw)
        if ato: ato(t)
        s = sha or hashlib.sha256(open(t + "/moto/log", "rb").read()).hexdigest()
        return K.kurabe(t + "/moto", t + "/shin", M, s)
    finally:
        shutil.rmtree(t)


REI = [
    ("同じ", {}, None, None, "ビットで同じ"),
    ("時間とメモリだけ違う", {"secs": 9.0}, None, None, "ビットで同じ"),
    ("状態が 1e-12 違う", {"dy": 1e-12}, None, None, "線の内"),
    ("状態が 1e-8 違う", {"dy": 1e-8}, None, None, "線の外"),
    ("E が 1e-12 違う", {"dE": 1e-12}, None, None, "線の内"),
    ("E が 1e-8 違う", {"dE": 1e-8}, None, None, "線の外"),
    ("cells が違う", {"cells": 1}, None, None, "線の外"),
    ("E_next だけ違う（線に入れない欄）", {"E_next": 5.0}, None, None, "線の内"),
    ("状態のファイルが欠ける", {"nashi": "st_002.npz"}, None, None, "読めない"),
    ("env が違う", {"env": "b"}, None, None, "読めない"),
    ("head が違う", {"head": "x"}, None, None, "読めない"),
    ("元の log の SHA-256 が違う", {}, None, "0" * 64, "読めない"),
    ("流し直しだけが died", {"died": True}, None, None, "線の外"),
    ("died でも env が違う", {"died": True, "env": "b"}, None, None, "読めない"),
    ("流し直しの log が無い", {}, lambda t: os.remove(t + "/shin/log"), None, "読めない"),
    ("壊れた npz", {}, lambda t: open(t + "/shin/s_001.npz", "w").write("x"), None, "読めない"),
]
ng = 0
for na, kw, ato, sha, kitai in REI:
    q = hiku(kw, ato, sha); ok = q["go"] == kitai; ng += not ok
    print("OK" if ok else "NG", na, "→", q["go"], "" if ok else q)
print(f"{len(REI)} rows, {ng} bad")
raise SystemExit(1 if ng else 0)
