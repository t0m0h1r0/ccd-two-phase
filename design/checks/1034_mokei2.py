"""#1034：1034_mokei.py の (1) の線が 1 か所外れた（n = 1600 → 3200 で 1/1.52。線は 1/1.6〜1/2.5）事の判別と、足し 2 つ。
模型・式・乱数の種は同じ（1034_mokei.py の定めの部分だけを読む）。
見込みと線（流す前に固定）：
  (5) n 〜 1.1 n の歩数を全部見て、|th_j - 1/2| < .05 をいつも同じ幅で外すと、
      n × 差 の中央値は n に依らず（隣どうし 10 % 以内）、n × 最大 は隣どうしの比が 1.15 以下。
      これが外れたら「余りは O(tau^2)」を模型は支えない、と書く。
  (6) Theta の代わりの物を 0（D = 0、B = 0）にしても (5) が成る（#1033 の命題 1 に頼らない式の照らし）。
  (7) kappa の位置の分（5 番目の成分）を落とした式は寄らない：差の中央値が n で減らない。
"""
import os
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "1034_mokei.py"), encoding="utf-8").read().split("\nprint(\"g'")[0]
exec(compile(src, "1034_mokei.py", "exec"))


def scan(label):
    print(label, "| n | 使った数／全部 | n×差：中央値 最大 | 位置の kappa を落とした差の中央値")
    for n in (400, 800, 1600, 3200):
        ms = range(n, int(1.1 * n) + 1, 1 if n < 3200 else 2)
        v, w = [], []
        for m in ms:
            E, th, _ = formula(1.0 / m)
            if np.abs(th - 0.5).min() < 0.05:
                continue
            r = run(m)
            v.append(m * np.linalg.norm(r - E))
            keep = [q.copy() for q in kap]
            for q in kap:
                q[4] = 0.0
            w.append(np.linalg.norm(r - formula(1.0 / m)[0]))
            for q, z in zip(kap, keep):
                q[:] = z
        print("  ", n, "|", len(v), len(ms), "|", f"{np.median(v):.3f} {max(v):.3f}", "|", f"{np.median(w):.2e}")


print("kappa の速度の分", np.round([np.linalg.norm(q[:4]) for q in kap], 3), "位置の分", np.round([q[4] for q in kap], 3))
scan("D・B 在り")
Dy, Dc, b = 0 * Dy, 0.0, 0 * b
Bj = [0 * q for q in Bj]
SG = [seg(j, s) for j, s in enumerate(np.diff(np.r_[0.0, ts, 1.0]))]
scan("D・B 無し")
