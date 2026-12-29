"""D の速い根と元の遅い根の照らし（作った状態だけ）と、1 歩の秒。python kurabe.py"""
import os, sys, tempfile, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yomi, dkyoku, tsukuru


def main():
    with tempfile.TemporaryDirectory(dir=os.environ.get("KURABE_OKIBA", HERE)) as d:
        fast, slow = dkyoku.Dkyoku(yomi.REPO), dkyoku.Dkyoku(yomi.REPO, hayai=False)
        m = tsukuru.Maker(d, "nise_", fast)
        for n in (24, 36):
            zero = m.state(n)
            # 先頭が D(0) の役。半径と速さを変えた状態（24 は 4 つ、36 は 2 つ）
            st = [m.state(n, r=0.2601, a=1e-3), m.state(n, r=0.262, a=5e-4)] + ([m.state(n, r=0.2585, a=2e-3), m.state(n, r=0.275, a=1e-3)] if n == 24 else [])
            v, sec = {}, {}
            for label, dk in (("hayai", fast), ("osoi", slow)):
                v[label], sec[label] = [], []
                for s in st:
                    dk.spaces.clear()
                    dk.cache.clear()
                    t = time.process_time()
                    v[label].append(dk.one(zero, s, n, "l")["D"])
                    sec[label].append(time.process_time() - t)
            diff = max(abs(a / v["hayai"][0] - b / v["osoi"][0]) for a, b in zip(v["hayai"], v["osoi"]))
            rel = max(abs(a / b - 1) for a, b in zip(v["hayai"], v["osoi"]))
            print(f"N={n}: 状態 {len(st)} 組、D/D(0) の差の最大 {diff:.3g}、D の相対の差の最大 {rel:.3g}、"
                  f"1 歩の秒 速い {sum(sec['hayai']) / len(st):.2f}・遅い {sum(sec['osoi']) / len(st):.2f}、D/D(0) = " + " ".join(f"{a / v['hayai'][0]:.4g}" for a in v["hayai"]), flush=True)


if __name__ == "__main__":
    main()
