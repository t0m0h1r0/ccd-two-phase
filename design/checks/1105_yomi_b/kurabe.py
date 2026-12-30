"""yomi.py の直し（内側の座標を [i₀, i₁] で切る）の前と後の δ_T を、試しが読む状態で T ごとに比べる。
使い方：python3 -I kurabe.py --mae 直す前の yomi.py（3fb2ae6c の版を git show で出した物） --kazu kotei980.json [--mem-gb 4]
状態と入力は tameshi.py の試し 1〜9 の関数をそのまま呼んで作る（終わりに格子 48 の 1 状態を足す）。切れ目を落とした呼びは比べない。
比：|δ_後 − δ_前| ÷ (10⁻¹⁰·J_T·S_T^(ア))。J と S^(ア) は後の値。符号は、超えた T か例外が在れば 1。"""
import os, io, sys, json, math, argparse, contextlib, importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mae", required=True)
    ap.add_argument("--kazu", required=True)
    ap.add_argument("--mem-gb", type=float, default=4.0)
    a = ap.parse_args()
    with open(a.mae, "rb") as f, open(os.path.join(HERE, "yomi.py"), "rb") as g:
        if f.read() == g.read():
            print("--mae が今の yomi.py と同じ")
            return 2
    T = load("tameshi", os.path.join(HERE, "tameshi.py"))
    old = load("yomi_mae", os.path.abspath(a.mae))
    Y = T.Y
    Y.set_mem(a.mem_gb)
    with open(a.kazu) as f:
        kz = json.load(f)

    new_cell, new_state = Y.cell_read, Y.read_state
    out = sys.stdout
    cur = dict(test="", state=0, inside=False)
    total = dict(T=0, over=0, worst=0.0, err=0)
    direct = dict(T=0, over=0, worst=0.0)
    here = dict(T=0, over=0, worst=0.0)

    def cell_read(st, cell, rho, **kw):
        r = new_cell(st, cell, rho, **kw)
        if kw.get("otosu") is None:
            q = old.cell_read(st, cell, rho, **dict(kw, bounds=False, check_simple=False))
            diff, floor = abs(r["delta"] - q["delta"]), 1e-10*r["J"]*r["Sa"]
            ratio = diff/floor if floor > 0 else (0.0 if diff == 0 else math.inf)
            if not math.isfinite(diff):
                ratio = math.inf
            for box in (here if cur["inside"] else direct, total):
                box["T"] += 1
                box["over"] += ratio > 1
                box["worst"] = max(box["worst"], ratio)
        return r

    def line(name, box):
        print("%s T の数 %d 最大の比 %.3e 超えた T %d" % (name, box["T"], box["worst"], box["over"]), file=out, flush=True)

    def read_state(c, y, N, rho, **kw):
        here.update(T=0, over=0, worst=0.0)
        cur["inside"] = True
        cur["state"] += 1
        try:
            return new_state(c, y, N, rho, **kw)
        finally:
            cur["inside"] = False
            line("試 %s 状態 %d（N=%d）" % (cur["test"], cur["state"], N), here)

    Y.cell_read, Y.read_state = cell_read, read_state

    def last():
        c = T.shape980(48, kz)
        T.read(c, T.y_random(c, 48), 48)

    steps = [("1", T.t1), ("2", lambda: T.t2(kz)), ("345", lambda: T.t345(kz, ["3", "4", "5"])), ("6", T.t6), ("7", T.t7), ("8", T.t8), ("9", T.t9), ("48", last)]
    for key, fn in steps:
        cur.update(test=key, state=0)
        direct.update(T=0, over=0, worst=0.0)
        try:
            with contextlib.redirect_stdout(io.StringIO()):        # 試しの行は出さない
                fn()
        except Exception as e:
            total["err"] += 1
            print("試 %s 例外 %s: %s" % (key, type(e).__name__, str(e)[:300]), flush=True)
        if direct["T"]:
            line("試 %s 状態の外の直の呼び" % key, direct)
    line("全部", total)
    print("例外の数 %d" % total["err"])
    return 1 if total["over"] or total["err"] or not total["T"] else 0


if __name__ == "__main__":
    sys.exit(main())
