"""885_kazu2_r.py の、答えの分かる例（倍精度。式を使わず、190 の 4 節の字のとおりに数え上げる）。
 1 線（45°）の上の角の札を全部の組で替え、結びの表を直に作る。基の表（全部外）で縮めた余分な式が、
   g_b・g_c の平行移動の結合で尽きる事（と、g_b・g_c のどちらも実際に出る事）。
 2 包みをゆっくり変えた波 1 つを、格子の上で直に当てた値（下限・跡だけ・余弦）が、箱の表の中に在る。
 3 わざと狭い間隔 r=1.65 では、線に足りないと出る。
"""
import importlib.util, itertools, os, sys
import numpy as np
from math import sqrt, pi
H = os.path.dirname(os.path.abspath(__file__))


def load(f, m):
    s = importlib.util.spec_from_file_location(m, os.path.join(H, f)); x = importlib.util.module_from_spec(s); s.loader.exec_module(x); return x


R, KN = load('885_kazu2_r.py', 'r'), load('885_kazu2_known.py', 'kn')
herm, LAM, EXT = KN.herm, KN.LAM, KN.EXT
W = 5                                                      # 札を替える角 (q,-q)、|q|<W。外側は全部外


def table(lab, pref='y'):
    """札 lab(q) の表の結び：{外の節点: [(節点, 重み)]}。はみ出し用のセルだけの節点は数えない"""
    cor = lambda x, y: x + y > 0 or (x + y == 0 and lab(x))
    cell = lambda x, y: all(cor(x + i, y + k) for i in (0, 1) for k in (0, 1))
    memo = {}

    def inner(p):
        if p[0] + p[1] > 0:
            return True
        if p not in memo:
            memo[p] = any(cell(p[0] + i, p[1] + k) for i in range(-3, 3) for k in range(-3, 3))
        return memo[p]
    out = {}
    for k in range(-14, 15):
        for J in (-6, -5, -4):
            p = (J - k, k)
            if inner(p):
                continue
            if J == -6 and not cor(p[0] + 3, p[1] + 3):    # 台の先の角が外なら、相の点の在るセルを持たない
                continue
            best = None
            for lx in range(-5, 5):
                for ly in range(-5, 5):
                    dx, dy = max(lx, 0, -lx - 5), max(ly, 0, -ly - 5)
                    if max(dx, dy) > 3:
                        continue
                    key = (LAM[dx] * LAM[dy], dx + dy) + ((lx, ly) if pref == 'y' else (ly, lx))
                    if (best is None or key < best[0]) and all(inner((p[0] + lx + i, p[1] + ly + m)) for i in range(6) for m in range(6)):
                        best = (key, lx, ly, dx, dy)
            _, lx, ly, dx, dy = best
            ex = EXT[dx] if dx else np.eye(6)[-lx]; ey = EXT[dy] if dy else np.eye(6)[-ly]
            out[p] = [((p[0] + lx + i, p[1] + ly + m), ex[i] * ey[m]) for i in range(6) for m in range(6) if abs(ex[i] * ey[m]) > 1e-9]
    return out


def reduce_(vec, base):
    """J<=-4 の節点を基の表で消す"""
    r = {}
    for p, c in vec:
        if p[0] + p[1] >= -3:
            r[p] = r.get(p, 0) + c
        else:
            d = -3 - p[0] - p[1]                            # 基の表：列の d 歩の延ばし（base と照らす）
            for m in range(6):
                q = (p[0], p[1] + d + m); r[q] = r.get(q, 0) + c * EXT[d][m]
    return r


if __name__ == '__main__':
    bad = 0; base = table(lambda q: False)
    for p, v in base.items():                               # 基の表は列の延ばし
        d = -3 - p[0] - p[1]; bad += {q: round(c) for q, c in v} != {(p[0], p[1] + d + m): round(EXT[d][m]) for m in range(6)}
    print('基の表が列の延ばし：', 'OK' if not bad else 'NG')
    kk = range(-16, 17); free = {(J - k, k): i for i, (J, k) in enumerate((J, k) for J in range(-3, 6) for k in range(-24, 25))}

    def lauv(v, k0, J0):                                    # Laurent（行 J、冪 p）→ 格子：節点 = 足 + ずれ。s の差 = p/√2
        x = np.zeros(len(free))
        for J, q in v.items():
            for p, c in q.items():
                if c:                                       # s=(2k-J)/√2 なので 2(k-k0)-(J-J0)=p
                    x[free[(J - (k0 + (p + J - J0) // 2), k0 + (p + J - J0) // 2)]] += float(c)
        return x
    gb, gc = R.sub(R.ext_x(-5, 1), R.ext_y(-5, 2)), R.sub(R.ext_x(-6, 2), R.ext_y(-6, 3)); ga = R.sub(R.ext_x(-4, 1), R.ext_y(-4, 1))
    Gm = np.array([lauv(gb, k, -5) for k in kk] + [lauv(gc, k, -6) for k in kk]).T
    nt = 0; mx = 0; seen = set(); rows = {}
    for lab in itertools.product((0, 1), repeat=2 * W - 1):
        t = table(lambda q: abs(q) < W and lab[q + W - 1])
        for p, v in t.items():
            d = reduce_(v, base); b = reduce_([(p, 1.0)], base)
            for q, c in b.items():
                d[q] = d.get(q, 0) - c
            key = tuple(sorted((q, round(c)) for q, c in d.items() if abs(c) > 1e-6))
            if key:
                rows[key] = p[0] + p[1]
        nt += 1
    for key, J in rows.items():
        x = np.zeros(len(free))
        for q, c in key:
            x[free[q]] = c
        z = np.linalg.lstsq(Gm, x, rcond=None)[0]; mx = max(mx, abs(Gm @ z - x).max()); seen.add(J)
    ok = mx < 1e-6 and seen == {-5, -6}; bad += not ok
    print('1 札の組 %d 通り、違う余分な式 %d 本、出る行 J=%s、g_b・g_c で表せない残り %.1e %s' % (nt, len(rows), sorted(seen), mx, 'OK' if ok else 'NG'))
    # 2
    sg = np.arange(-60, 60, .04); t = np.array([-1, 1]) / sqrt(2)
    for types in ('bc', 'abc'):
        st = dict(bc=.02, abc=.01)[types]; tab, M = R.table(types, st, 3.115 if types == 'bc' else 2.05)
        if types == 'bc':
            tb = tab
        KK = range(-34, 35); fr = {(J - k, k): i for i, (J, k) in enumerate((J, k) for J in range(-3, 6) for k in KK)}
        Tr = []
        for k in range(-34, 35):
            for ty, J0 in (('a', -4), ('b', -5), ('c', -6)):
                if ty not in types:
                    continue
                x = np.zeros(len(fr)); okk = True
                p0 = (J0 - k, k); d = {'a': 1, 'b': 1, 'c': 2}[ty]
                r = reduce_([((p0[0] + d + m, p0[1]), EXT[d][m]) for m in range(6)] + [(p0, -1.0)], None)
                for q, c in r.items():
                    if q in fr:
                        x[fr[q]] += c
                    else:
                        okk = False
                if okk:
                    Tr.append(x)
        U, sv, _ = np.linalg.svd(np.array(Tr).T, full_matrices=False); U = U[:, sv > 1e-7 * sv[0]]
        for xi in (.5, .9, 1.2, 1.4):
            env = np.exp(-(sg / 14) ** 2); wave = env * np.exp(1j * xi * sg); A = np.zeros((len(fr), 2), complex)
            for J in range(-5, 6):
                for k in range(-45, 46):
                    p = np.array([J - k, k]); X = sg[:, None] * t - p; m = (abs(X) < 3).all(1)
                    if not m.any():
                        continue
                    f, g = herm(X[m, 0]), herm(X[m, 1])
                    v = np.array([(f[0] * g[0] * wave[m]).sum(), ((f[1] * g[0] + f[0] * g[1]) / sqrt(2) * wave[m]).sum()]) * .04
                    for q, c in reduce_([(tuple(p), 1.0)], None).items():
                        if q in fr:
                            A[fr[q]] += c * v
            nn = (env ** 2).sum() * .04; S0 = (A.conj().T @ A) / nn; P = U.T @ A; Hh = (P.conj().T @ P) / nn
            e = lambda Z: sqrt(max(0, np.linalg.eigvalsh(Z)[0]))
            row = tab[int(xi * sqrt(2) / st)]; lo = [sqrt(max(0, R.eig2(*row[a:a + 3]))) for a in (2, 5)]
            ok = lo[0] <= e(S0 - Hh) + 2e-3 and lo[1] <= e(S0) + 2e-3 and e(S0 - Hh) - lo[0] < .12 and e(S0) - lo[1] < .02; bad += not ok
            print('2 型 %s xi %.1f：直 下限 %.4f 跡 %.4f ／ 箱の下界 %.4f %.4f %s' % (types, xi, e(S0 - Hh), e(S0), *lo, 'OK' if ok else 'NG'), flush=True)
    res, _, _ = R.combine(tb, M, [1.65, 1.66]); ok = res['M'][0] < R.LINE_M and res['S0'][0] < R.LINE_S0; bad += not ok
    print('3 狭い間隔 r=1.65：下限 >= %.4f、s0 >= %.4f：%s' % (res['M'][0], res['S0'][0], '線に足りない、と出た（予定どおり）' if ok else 'NG'))
    print('ALL', 'OK' if not bad else 'NG %d' % bad)
