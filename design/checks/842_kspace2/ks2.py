"""粘性の跳びの組：相の中と界面の近くの空間の精度の、読みの台本（2 人目）。表 TABLE_KINK_SPACE.md（de93820887d3308230a92845230a8022220ab8a0）、固定は design/checks/842_kspace2.md の K1〜K22。
量の作り方は 685_e_space/sp.py（4a80f4fc）の字（interface・norms・measure・table）。厳密解は kink.uref。値の前に決めた事だけを書く。
使い方（Python は 1 コア・CPU 制限つきの入口で、-I をつけて流す）：
  ks2.py D24 D36 D48                      既定：値を出さない（3 本が終わったか・設定・NTH = 256 N_c・門・欠け・NaN）
  ks2.py --open 8107668736 D24 D36 D48 [--save OUT.json]   同じ答えの確かめの番号を引数で受け、門が全部通る時だけ値を計算して読む
  ks2.py --tools [synthetic|gates|dist|fit N|all]  道具の行
環境：KS2_PATH（コロンで区切った、走りの台本・基の方式の置き場）、KS2_RUNS（道具の行の元にする走りの置き場。--tools だけ）。"""
import os, sys, json, math, copy, subprocess, tempfile, shutil
import numpy as np

SAME_ID = '8107668736'
GRIDS = (24, 36, 48)
MSTEP = {24: 24, 36: 54, 48: 96}
NTH_PER_NC = 256
TE, R_, R2_, DELTA = .075, .26, .32, 1/16
X0 = (.5473, .5119)
LINE = {'M1': 3.8, 'M2': 1.8}
RATIO = (2.346, 3.066)
FIELDS = dict(M1=[('L', 'inner'), ('H', 'inner')], M2=[(p, r) for p in ('all', 'L', 'H') for r in ('near', 'whole')])
NORMS = ('l2', 'max')
WORDS = ['1 区間 256 点の設定で',
         '128 点では、格子 24（4 歩目）と格子 36（1 歩目）が停止の線に届かずに止まった（A 8098919783）',
         '置き方 1 つ（中心）',
         '次数の値は言えない（傾きの散りを並べる）',
         '粘性が違う時に収束の定理が当たるかは言わない',
         'G6 の成立ではない']
HEAD_EXPECT = dict(r=1000., mmu=100., CASE='tgs', WT='mass', SGM=.1, R=.26, shift=0., T=.075)
CALLS = []                                        # 誤差を計算する関数の呼び出しの数え（T7）


def steps(N): M = MSTEP[N]; return [M*j//3 for j in (1, 2, 3)]


# ---------------------------------------------------------------- 基の方式の読み込み（格子 1 つにつき 1 process）
_NS = {}
def lib(N, M):
    if _NS:
        assert _NS['N'] == N, 'one grid per process'; return _NS
    NC = 2*N//3
    os.environ.update(RHO='1000', RV='100', CASE='tgs', WT='mass', PAD='1', NGQ='12', NGCT='24', XCROSS='1', R2DROPN='1', FINALPROJ='ne', R2ETA='0',
                      N=str(N), NC=str(NC), M=str(M), SHIFT='0', THS_=str(NTH_PER_NC), NTH=str(NTH_PER_NC*NC))
    sys.path[:0] = [p for p in os.environ['KS2_PATH'].split(':') if p]
    import fastA, r3t as T, t4, stop, kink
    from scipy.spatial import cKDTree
    D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3
    kink.install(T)
    assert T3.R.Space.PAD == 1 and G.points.__defaults__[1] == 24 and D.N == N and D.NC == NC
    _NS.update(N=N, T=T, D=D, RM=RM, G=G, T3=T3, kink=kink, cKDTree=cKDTree)
    return _NS


# ---------------------------------------------------------------- sp.py の量の作り方
def interface(ns, t):
    """厳密な界面（時刻 t）を、周期の点群の KD 木にする（sp.py の interface）。"""
    kink = ns['kink']; ctr = X0[0] + 1j*X0[1]
    z = ctr + R_*np.exp(2j*np.pi*np.arange(1024)/1024); w = kink.trace(z, 0., t) if t else z
    F = np.fft.fft(w); G_ = np.zeros(32768, complex); G_[:512] = F[:512]; G_[-512:] = F[-512:]; v = np.fft.ifft(G_)*32
    pts = np.concatenate([np.c_[v.real + a, v.imag + b] for a in (-1, 0, 1) for b in (-1, 0, 1)])
    return ns['cKDTree'](pts)


def norms(e2, w, m):
    n = int(m.sum())
    if n == 0: return dict(l2=None, max=None, n=0, ws=0.)
    return dict(l2=math.sqrt(float(w[m] @ e2[m])/float(w[m].sum())), max=math.sqrt(float(e2[m].max())), n=n, ws=float(w[m].sum()))


def measure(ns, S, y, t, tree, field=None):
    """sp.py の measure。誤差 e = u_h − u（u は kink.uref）。field があればその場を誤差にする（道具の行）。K17 の分けを足す。"""
    N, kink, T3 = ns['N'], ns['kink'], ns['T3']
    cut = np.array([i*N + k for i, k in S.cut]); o = {}; part = {}; split = {}
    for p in 'LH':
        x, z, w = S.pts[p]
        if field is None: u, v, _ = T3.vel(S, p, y, x, z); a, b = kink.uref(x, z, t); e2 = (u - a)**2 + (v - b)**2
        else: e2 = field(x, z)**2
        d = tree.query(np.c_[x % 1, z % 1])[0]
        isc = np.isin((np.floor(x*N).astype(int) % N)*N + (np.floor(z*N).astype(int) % N), cut)
        inner, near = d > DELTA, (d <= DELTA) | isc
        part[p] = (e2, w, inner, near)
        if p == 'H':
            ra, rb = kink.rel(x, z, t); far = ra*ra + rb*rb >= R2_**2
            split = {reg: {nm: norms(e2, w, mk & sel) for nm, sel in (('lo', ~far), ('hi', far))} for reg, mk in (('inner', inner), ('whole', np.ones(len(w), bool)))}
    part['all'] = tuple(np.concatenate([part[p][i] for p in 'LH']) for i in range(4))
    for p, (e2, w, inner, near) in part.items():
        o[p] = dict(inner=norms(e2, w, inner), near=norms(e2, w, near), whole=norms(e2, w, np.ones(len(w), bool)))
    o['H_split'] = split
    return o


def one(N, M, d, ks, out, fit=False):
    """格子 N の走り d の、歩 ks の状態を読んで誤差を測る。自由度の一致（K2）を確かめる。"""
    CALLS.append(('one', N))
    ns = lib(N, M); RM = ns['RM']; res = {}
    for k in ks:
        t = k*TE/M; z = np.load('%s/s_%03d.npz' % (d, k)); S = RM.space(z['c1'])['S']
        if len(z['y1']) != S.ndof: raise RuntimeError('自由度が合わない %d %d' % (len(z['y1']), S.ndof))
        res[str(k)] = measure(ns, S, z['y1'], t, interface(ns, t)); res[str(k)]['ndof'] = int(S.ndof); res[str(k)]['pad'] = int(ns['T3'].R.Space.PAD)
        res[str(k)]['cut_points'] = int(ns['G'].points.__defaults__[1])
    json.dump(res, open(out, 'w'))
    return res


def measure_grid(N, d, tmp):
    """K21：格子ごとに別の process で読む。"""
    out = os.path.join(tmp, 'g%d.json' % N)
    r = subprocess.run([sys.executable, '-I', os.path.abspath(__file__), '--one', str(N), d, out], env=dict(os.environ), capture_output=True, text=True)
    if r.returncode: raise RuntimeError('格子 %d の読みが落ちた：%s' % (N, r.stderr[-400:]))
    res = json.load(open(out)); ks = steps(N)
    return {str(j): res[str(k)] for j, k in zip((1, 2, 3), ks)}


# ---------------------------------------------------------------- 表（sp.py の table）
def slope(ea, eb, Na, Nb): return math.log(ea/eb)/math.log(Nb/Na)


def table(V):
    """V[N][j][phase][region][norm]。(M1)・(M2) を別々に。返す：{name: dict(ok, n, bad, all)}。all は (傾き, 欄, 時刻, 傾きの番号)。"""
    out = {}
    for name, line in (('M1', LINE['M1']), ('M2', LINE['M2'])):
        allv = []; n = 0
        for p, reg in FIELDS[name]:
            for nm in NORMS:
                for j in ('1', '2', '3'):
                    e = [V[N][j][p][reg][nm] for N in GRIDS]
                    sl = [slope(e[0], e[1], 24, 36), slope(e[1], e[2], 36, 48)]; n += 1
                    for i, s in enumerate(sl): allv.append((s, '%s/%s/%s' % (p, reg, nm), 'T×%s/3' % j, i))
        bad = [x for x in allv if not x[0] >= line]
        out[name] = dict(ok=not bad, n=n, bad=bad, all=sorted(allv, key=lambda x: (x[0], x[1], x[2], x[3])))
    return out


def unreadable_V(V):
    """K12・K13：点の無い領域・誤差が 0 か有限でない。理由の一覧（空なら読める）。"""
    why = []
    for N in GRIDS:
        for j in ('1', '2', '3'):
            for p in ('L', 'H', 'all'):
                for reg in ('inner', 'near', 'whole'):
                    c = V[N][j][p][reg]
                    if c['n'] == 0: why.append('点の無い領域 N=%d T×%s/3 %s/%s' % (N, j, p, reg)); continue
                    for nm in NORMS:
                        x = c[nm]
                        if not (isinstance(x, (int, float)) and math.isfinite(x) and x > 0): why.append('誤差が 0 か有限でない N=%d T×%s/3 %s/%s/%s' % (N, j, p, reg, nm))
    return why


def read_V(V):
    """行 0（値の側）→ 行 1・2。返す：(語の行の一覧, (M1 の語, M2 の語))。"""
    why = unreadable_V(V)
    if why: return ['読めない（行 0）：' + '；'.join(why[:6]) + (' ほか %d 件' % (len(why) - 6) if len(why) > 6 else '')], ('読めない', '読めない')
    try: t = table(V)
    except (ValueError, ZeroDivisionError) as ex: return ['読めない（行 0）：傾きが作れない %s' % ex], ('読めない', '読めない')
    lines = []; res = []
    for name, ok_word, bad_word in (('M1', 'この問題（置き方 1 つ）で (M1) の線を超える', None), ('M2', '同、(M2) の線を超える', None)):
        r = t[name]; line = LINE[name]
        if not all(math.isfinite(x[0]) for x in r['all']): lines.append('(%s) 読めない（行 0）：傾きが有限でない' % name); res.append('読めない'); continue
        lows = '；'.join('%s %s 傾き%d %.3f' % (x[1], x[2], x[3] + 1, x[0]) for x in r['all'][:3])
        if r['ok']: lines.append('(%s) %s（%d 欄 × 2 傾きの全部 ≥ %.1f）。低い方から 3 つ：%s' % (name, ok_word, r['n'], line, lows)); res.append('超える')
        else:
            nm = '；'.join('%s %s 傾き%d %.3f' % (x[1], x[2], x[3] + 1, x[0]) for x in r['bad'][:12])
            lines.append('(%s) 超えない（線 %.1f 未満の傾き %d 個。名指し：%s）。低い方から 3 つ：%s' % (name, line, len(r['bad']), nm + (' ほか' if len(r['bad']) > 12 else ''), lows)); res.append('超えない')
    return lines, tuple(res)


# ---------------------------------------------------------------- 門（誤差を計算する前に決まる物）
def read_log(d):
    rows = []
    with open(os.path.join(d, 'log')) as f:
        for ln in f:
            ln = ln.strip()
            if ln: rows.append(json.loads(ln))
    return rows


def R_of(g, N, M):
    """K16：187 の 5.1 節の式。g は gate.jsonl の行の一覧（歩 1…M）。"""
    tau = TE/M; h = 1/N; s = sum(x['eta']**2 for x in g)/tau
    tot = 0.
    for x in g:
        kap = sum(x['kappa'])
        tot += x['m'] + x['qend'] + kap + tau*h**-1.5*kap + x['s'] + x['st'] + abs(x['area']) + sum(x['omega']) + sum(x['gap'])*tau*h**4
    return math.sqrt(s) + tot


def fin(*v): return all(isinstance(a, (int, float)) and math.isfinite(a) for a in v)


def check_run(d, N):
    """1 本の走りの、行 0 の条件のうち誤差を計算する前に決まる物（K11・K14）。返す：(理由の一覧, 記録の dict)。値は出さない。"""
    why = []; info = {}; M = MSTEP[N]; NC = 2*N//3
    if not os.path.isdir(d): return ['(j) 走りの置き場が無い'], info
    try: rows = read_log(d)
    except FileNotFoundError: return ['(j) log が無い'], info
    except ValueError: return ['(j) log の行が壊れている'], info
    heads = [r['head'] for r in rows if 'head' in r]; lines = [r for r in rows if 'lines' in r]
    recs = [r['rec'] for r in rows if 'rec' in r and r['rec'].get('k', 0) >= 1]
    done = [r for r in rows if 'done' in r]; stopped = [r for r in rows if 'stopped' in r]
    if len(heads) != 1: return ['(i) head が 1 行でない'], info
    h = heads[0]
    if h.get('NTH') != NTH_PER_NC*NC: why.append('(h) NTH = %s（256 N_c = %d でない）' % (h.get('NTH'), NTH_PER_NC*NC))
    bad = []
    if h.get('N') != N or h.get('Nc') != NC or h.get('M') != M: bad.append('N・Nc・M')
    for k, v in HEAD_EXPECT.items():
        a = h.get(k)
        if (isinstance(v, str) and a != v) or (not isinstance(v, str) and not (isinstance(a, (int, float)) and abs(a - v) < 1e-12)): bad.append(k)
    if h.get('center') is None or max(abs(h['center'][0] - X0[0]), abs(h['center'][1] - X0[1])) > 1e-12: bad.append('center')
    if bad: why.append('(i) 設定が違う：' + '・'.join(bad))
    if stopped or not done or done[-1].get('done') is not True: why.append('(a) 終わらない（done が真の行が無い／stopped の行が在る）')
    if len(recs) != M or sorted(r['k'] for r in recs) != list(range(1, M + 1)): why.append('(a) 歩が 1…%d の全部は無い（%d 個）' % (M, len(recs)))
    if len(lines) != 1 or lines[0].get('CQ') != .01: why.append('(b) lines の行が無い／CQ ≠ .01')
    else:
        ln = lines[0]['lines']; over = []
        for r in recs:
            st = r.get('stop')
            if not isinstance(st, dict): over.append((r['k'], 'stop が無い')); continue
            for key, lv in ln.items():
                if key not in st: over.append((r['k'], key + ' が無い'))
                elif not (fin(st[key]) and st[key] <= lv): over.append((r['k'], key))
        if over: why.append('(b) 停止の線を超える／未評価の歩 %d 個（先頭 %s）' % (len(over), over[:3]))
    if any(r.get('bad_w') != 0 for r in recs): why.append('(c) 外の点（bad_w ≠ 0）の歩が在る')
    lo, hi = RATIO
    if any(not (isinstance(r.get('ratio'), list) and len(r['ratio']) == 2 and fin(*r['ratio']) and lo <= r['ratio'][0] and r['ratio'][1] <= hi) for r in recs): why.append('(d) 局所の比が [2.346, 3.066] の外（log）')
    if any(not (fin(r.get('W_kappa')) and r['W_kappa'] < 1) for r in recs): why.append('(e) W·κ ≥ 1（log）')
    gp = os.path.join(d, 'gate.jsonl')
    if not os.path.exists(gp): why.append('(f) gate.jsonl が無い（未評価）'); g = None
    else:
        try: g = [json.loads(x) for x in open(gp) if x.strip()]
        except ValueError: g = None; why.append('(j) gate.jsonl の行が壊れている')
    if g is not None:
        need = ('k', 'grad', 'grad_y0', 'W_kappa', 'ratio', 'eta', 'm', 'qend', 'kappa', 's', 'st', 'area', 'omega', 'gap')
        if sorted(x.get('k', -1) for x in g) != list(range(1, M + 1)) or any(k not in x for x in g for k in need): why.append('(f) gate.jsonl に歩 1…%d の全部の鍵が無い（未評価）' % M)
        else:
            try:
                if not all(fin(x['grad'], x['grad_y0'], x['W_kappa'], *x['ratio'], x['eta'], x['m'], x['qend'], *x['kappa'], x['s'], x['st'], x['area'], *x['omega'], *x['gap']) for x in g): why.append('(j) gate.jsonl に NaN／無限')
                else:
                    if max(x['grad'] for x in g) >= 1: why.append('(f) (τ/2)max|∇P| ≥ 1（grad）')
                    if max(x['grad_y0'] for x in g) >= 1: why.append('(f) (τ/2)max|∇P| ≥ 1（grad_y0）')
                    if max(x['W_kappa'] for x in g) >= 1: why.append('(e) W·κ ≥ 1（gate）')
                    if any(not (lo <= x['ratio'][0] and x['ratio'][1] <= hi) for x in g): why.append('(d) 局所の比が [2.346, 3.066] の外（gate）')
                    Rv = R_of(g, N, M); info['R_over_h4'] = Rv/(1/N)**4
                    if not Rv/(1/N)**4 <= .1: why.append('(g) R > .1 h⁴')
            except (TypeError, ValueError, KeyError) as ex: why.append('(j) gate.jsonl の形が違う：%s' % type(ex).__name__)
    for k in steps(N):
        p = os.path.join(d, 's_%03d.npz' % k)
        if not os.path.exists(p): why.append('(j) s_%03d.npz が無い' % k); continue
        try:
            z = np.load(p)
            if not (np.isfinite(z['c1']).all() and np.isfinite(z['y1']).all()): why.append('(j) s_%03d.npz に NaN／無限' % k)
        except Exception as ex: why.append('(j) s_%03d.npz が読めない' % k)
    info.update(N=N, steps=len(recs), done=bool(done and done[-1].get('done') is True), NTH=h.get('NTH'))
    return why, info


def gate_all(dirs):
    out = {}
    for N, d in zip(GRIDS, dirs): out[N] = check_run(d, N)
    return out


def header(): return list(WORDS)


# ---------------------------------------------------------------- 口
def mode_default(dirs):
    g = gate_all(dirs); lines = []
    for N in GRIDS:
        why, info = g[N]
        lines.append('格子 %d：%s｜歩 %s/%d｜NTH %s（256 N_c = %d）' % (N, '門 全部通る' if not why else '門 外れ', info.get('steps', '?'), MSTEP[N], info.get('NTH', '?'), NTH_PER_NC*(2*N//3)))
        for w in why: lines.append('  外れ：' + w)
    ok = not any(g[N][0] for N in GRIDS)
    lines.append('門：%s。値は開いていない（既定の口）。' % ('3 本とも全部通る。--open 8107668736 で開ける' if ok else '外れが在る。読めない（行 0）。--open は開かない'))
    return ok, lines + header()


def mode_open(idarg, dirs, save=None):
    ok, lines = mode_default(dirs)
    if str(idarg) != SAME_ID: return ['開かない：同じ答えの確かめの番号が %s と違う。' % SAME_ID] + lines
    if not ok: return ['開かない：門が外れている。'] + lines
    tmp = tempfile.mkdtemp(prefix='ks2_')
    try:
        V = {}
        for N, d in zip(GRIDS, dirs):
            V[N] = measure_grid(N, d, tmp)
        if save: json.dump({str(N): V[N] for N in GRIDS}, open(save, 'w'))
    finally: shutil.rmtree(tmp, ignore_errors=True)
    out, res = read_V(V)
    return ['開いた：番号 %s・門 全部通る。' % idarg] + out + ['(M1) %s／(M2) %s' % res] + split_lines(V) + table_lines(V) + header()


def fmt(x): return '無し' if x is None else '%.4e' % x


def table_lines(V):
    out = ['傾きの散り（欄・時刻ごとの l2/max の値 と 傾き 24→36・36→48）']
    for name in ('M1', 'M2'):
        for p, reg in FIELDS[name]:
            for nm in NORMS:
                for j in ('1', '2', '3'):
                    try:
                        e = [V[N][j][p][reg][nm] for N in GRIDS]; sl = [slope(e[0], e[1], 24, 36), slope(e[1], e[2], 36, 48)]
                        out.append('%s %s/%s/%s T×%s/3：%s %s %s｜%.3f %.3f' % (name, p, reg, nm, j, fmt(e[0]), fmt(e[1]), fmt(e[2]), *sl))
                    except (TypeError, ValueError, ZeroDivisionError): out.append('%s %s/%s/%s T×%s/3：作れない' % (name, p, reg, nm, j))
    return out


def split_lines(V):
    out = ['記録（合否にしない・K17）：重い相を r < R₂ = .32（lo）と r ≥ R₂（hi）に分ける']
    for reg in ('inner', 'whole'):
        for part in ('lo', 'hi'):
            for nm in NORMS:
                for j in ('1', '2', '3'):
                    e = [V[N][j]['H_split'][reg][part][nm] for N in GRIDS]
                    if any(x is None for x in e): out.append('H/%s/%s/%s T×%s/3：点無し' % (reg, part, nm, j)); continue
                    try: sl = [slope(e[0], e[1], 24, 36), slope(e[1], e[2], 36, 48)]; sls = '%.3f %.3f' % tuple(sl)
                    except (ValueError, ZeroDivisionError): sls = '作れない'
                    out.append('H/%s/%s/%s T×%s/3：%s %s %s｜%s' % (reg, part, nm, j, fmt(e[0]), fmt(e[1]), fmt(e[2]), sls))
    return out


# ---------------------------------------------------------------- 道具の行
def syn(p_, grids=GRIDS):
    def c(N): return dict(l2=N**-p_, max=2*N**-p_, n=1, ws=1.)
    return {N: {j: dict({p: {r: c(N) for r in ('inner', 'near', 'whole')} for p in ('L', 'H', 'all')}, H_split={r: {q: c(N) for q in ('lo', 'hi')} for r in ('inner', 'whole')}) for j in ('1', '2', '3')} for N in grids}


def scale(V, N, j, p, reg, nm, f):
    V[N][j][p][reg][nm] *= f; return V


def tool_synthetic():
    rows = []
    def row(name, ok, msg): rows.append((name, bool(ok), msg)); print('%s %s %s' % ('OK  ' if ok else '外れ', name, msg))
    t = table(syn(4.0)); row('T2 欄の数', (t['M1']['n'], t['M2']['n']) == (12, 36), '(M1) %d・(M2) %d 欄' % (t['M1']['n'], t['M2']['n']))
    for p_, want in ((4.0, ('超える', '超える')), (3.7, ('超えない', '超える')), (2.0, ('超えない', '超える')), (1.7, ('超えない', '超えない'))):
        lines, res = read_V(syn(p_)); row('T2 合成 h^%.1f' % p_, res == want, '(M1) %s／(M2) %s（期待 %s／%s）' % (res + want))
    lines, res = read_V(syn(4.0)); row('T2 低い方から 3 つ', all('傾き' in l for l in lines) and lines[0].count('；') == 2, lines[0][:120])
    V = scale(syn(4.0), 36, '1', 'H', 'inner', 'max', 1.2); lines, res = read_V(V); t = table(V)
    row('T3 (M1) の 1 欄だけ悪い', res == ('超えない', '超える') and t['M1']['bad'] and t['M1']['bad'][0][1] == 'H/inner/max' and t['M1']['bad'][0][2] == 'T×1/3', '%s／%s 名指し %s' % (res + (t['M1']['bad'][:1],)))
    V = scale(syn(4.0), 36, '2', 'all', 'whole', 'l2', 1.2); lines, res = read_V(V); t = table(V)
    row('T3 (M2) の 1 欄だけ 1.2 倍（傾きは 1.8 以上のまま）', res == ('超える', '超える'), '%s／%s' % res)
    V = scale(syn(4.0), 36, '2', 'all', 'whole', 'l2', 4.0); lines, res = read_V(V); t = table(V)
    row('T3 (M2) の 1 欄だけ 4 倍', res == ('超える', '超えない') and t['M2']['bad'][0][1] == 'all/whole/l2' and t['M2']['bad'][0][2] == 'T×2/3', '%s／%s 名指し %s' % (res + (t['M2']['bad'][:1],)))
    V = scale(syn(4.0), 36, '1', 'L', 'inner', 'l2', 4.0); lines, res = read_V(V)
    row('T8 行 1 (M1) が落ち (M2) は通る（M1 の欄だけ 4 倍）', res == ('超えない', '超える'), '%s／%s' % res)
    V = syn(4.0); V[24]['1']['L']['inner'] = dict(l2=None, max=None, n=0, ws=0.); lines, res = read_V(V)
    row('点の無い領域は読めない', res == ('読めない', '読めない') and '点の無い領域' in lines[0], lines[0][:100])
    V = syn(4.0); V[36]['2']['H']['near']['max'] = 0.; lines, res = read_V(V)
    row('誤差 0 は読めない', res == ('読めない', '読めない'), lines[0][:100])
    V = syn(4.0); V[36]['2']['H']['near']['l2'] = float('nan'); lines, res = read_V(V)
    row('誤差 NaN は読めない', res == ('読めない', '読めない'), lines[0][:100])
    out = '\n'.join(header()); row('T9 6 つの字', all(w in out for w in WORDS), '6 つ')
    return rows


def tool_gates(e2e=False):
    global measure_grid
    runs = os.environ['KS2_RUNS']; rows = []
    def row(name, ok, msg): rows.append((name, bool(ok), msg)); print('%s %s %s' % ('OK  ' if ok else '外れ', name, msg))
    g1 = [dict(eta=.15, m=.01, qend=.02, kappa=[.1, .2], s=.03, st=.04, area=-.05, omega=[.06, .07], gap=[1., 2.])]
    want = math.sqrt(.15**2/.075) + .3 + .075*8*.3 + .01 + .02 + .03 + .04 + .05 + .13 + 3*.075/256
    row('T7 R_of の手計算（N = 4、M = 1）', abs(R_of(g1, 4, 1) - 1.3086014637) < 1e-9 and abs(R_of(g1, 4, 1) - want) < 1e-12, '%.10f（手計算 1.3086014637）' % R_of(g1, 4, 1))
    base = tempfile.mkdtemp(prefix='ks2_t_')
    try:
        src = {24: runs + '/kk24', 36: runs + '/kk36', 48: runs + '/kk48_96'}
        tpl = [json.loads(x) for x in open(src[48] + '/log') if x.strip()]; tg = [json.loads(x) for x in open(src[48] + '/gate.jsonl') if x.strip()]
        def build(root, mut=None):
            dirs = []
            for N in GRIDS:
                M = MSTEP[N]; d = '%s/n%d' % (root, N); os.makedirs(d); NC = 2*N//3
                head = copy.deepcopy(tpl[0]['head']); head.update(N=N, Nc=NC, M=M, NTH=NTH_PER_NC*NC, tau=TE/M)
                recs = copy.deepcopy([r for r in tpl if 'rec' in r and r['rec']['k'] >= 1][:M])
                for i, r in enumerate(recs): r['rec']['k'] = i + 1
                lines_row = copy.deepcopy([r for r in tpl if 'lines' in r][0])
                rows_ = [dict(head=head), dict(rec=dict(k=0)), lines_row] + recs + [dict(done=True)]
                g = copy.deepcopy(tg[:M])
                for i, x in enumerate(g): x['k'] = i + 1
                if mut: rows_, g = mut(N, rows_, g)
                if rows_ is not None: open(d + '/log', 'w').write('\n'.join(json.dumps(r) for r in rows_) + '\n')
                if g is not None: open(d + '/gate.jsonl', 'w').write('\n'.join(json.dumps(x) for x in g) + '\n')
                for k in steps(N):
                    if os.path.exists(src[N] + '/s_000.npz') and not (mut and getattr(mut, 'nostate', False) and N == 24): shutil.copy(src[N] + '/s_000.npz', d + '/s_%03d.npz' % k)
                dirs.append(d)
            return dirs
        dirs = build(base + '/ok'); ok, lines = mode_default(dirs)
        row('T7 元（全部通る組）', ok, '；'.join(l for l in lines if l.startswith('格子'))[:200])
        def case(name, want, mut, grid=24):
            root = base + '/c%d' % len(rows); dirs = build(root, mut); g = gate_all(dirs)
            hit = [w for w in g[grid][0] if w.startswith(want)]; others = [w for N in GRIDS for w in g[N][0] if not w.startswith(want)]
            row(name, hit and not others, '期待 %s｜出た %s' % (want, g[grid][0][:2]))
        def rec_set(f):
            def m(N, rows_, g):
                if N == 24: f(rows_, g)
                return rows_, g
            return m
        def lastrec(rows_): return [r['rec'] for r in rows_ if 'rec' in r and r['rec'].get('k', 0) >= 1]
        case('T7 (a) 終わらない', '(a)', rec_set(lambda r, g: r.__setitem__(slice(len(r) - 1, len(r)), [dict(stopped=5, bad_w=1)])))
        case('T7 (a) done が偽', '(a)', rec_set(lambda r, g: r.__setitem__(len(r) - 1, dict(done=False))))
        case('T7 (b) 停止の線の超え', '(b)', rec_set(lambda r, g: lastrec(r)[3]['stop'].__setitem__('solve', 1.0)))
        case('T7 (b) lines の行が無い', '(b)', rec_set(lambda r, g: r.remove([x for x in r if 'lines' in x][0])))
        case('T7 (b) CQ ≠ .01', '(b)', rec_set(lambda r, g: [x for x in r if 'lines' in x][0].__setitem__('CQ', .02)))
        case('T7 (c) bad_w ≠ 0', '(c)', rec_set(lambda r, g: lastrec(r)[2].__setitem__('bad_w', 1)))
        case('T7 (d) 局所の比の外（log）', '(d)', rec_set(lambda r, g: lastrec(r)[2].__setitem__('ratio', [2.3, 2.5])))
        case('T7 (d) 局所の比の外（gate）', '(d)', rec_set(lambda r, g: g[3].__setitem__('ratio', [2.4, 3.1])))
        case('T7 (e) W·κ ≥ 1（log）', '(e)', rec_set(lambda r, g: lastrec(r)[2].__setitem__('W_kappa', 1.0)))
        case('T7 (e) W·κ ≥ 1（gate）', '(e)', rec_set(lambda r, g: g[3].__setitem__('W_kappa', 1.0)))
        case('T7 (f) grad ≥ 1', '(f)', rec_set(lambda r, g: g[3].__setitem__('grad', 1.0)))
        case('T7 (f) grad_y0 ≥ 1（grad は < 1）', '(f)', rec_set(lambda r, g: g[3].__setitem__('grad_y0', 1.0)))
        case('T7 (f) gate.jsonl の歩が足りない', '(f)', rec_set(lambda r, g: g.pop()))
        case('T7 (f) grad の鍵が無い', '(f)', rec_set(lambda r, g: g[3].pop('grad')))
        def nogate(N, rows_, g): return rows_, (None if N == 24 else g)
        case('T7 (f) gate.jsonl が無い', '(f)', nogate)
        case('T7 (g) R > .1 h⁴', '(g)', rec_set(lambda r, g: g[3].__setitem__('eta', 1.0)))
        for nth in (128, 64, 512):
            case('T7 (h) NTH = %d N_c' % nth, '(h)', rec_set(lambda r, g, nth=nth: r[0]['head'].__setitem__('NTH', nth*16)))
        case('T7 (i) 設定 r = 100', '(i)', rec_set(lambda r, g: r[0]['head'].__setitem__('r', 100.)))
        case('T7 (i) M が違う', '(i)', rec_set(lambda r, g: r[0]['head'].__setitem__('M', 12)))
        def nostate(N, rows_, g): return rows_, g
        nostate.nostate = True
        case('T7 (j) s_kkk が無い', '(j)', nostate)
        # NaN の状態：作った後で 1 つ書き換える
        root = base + '/nan'; dirs = build(root); z = dict(np.load(dirs[0] + '/s_%03d.npz' % steps(24)[1])); z['y1'] = z['y1'].copy(); z['y1'][3] = np.nan; np.savez(dirs[0] + '/s_%03d.npz' % steps(24)[1], **z)
        g = gate_all(dirs); row('T7 (j) 状態に NaN', any(w.startswith('(j)') for w in g[24][0]) and not g[36][0], str(g[24][0][:1]))
        # 開かない事：誤差を計算する関数の呼び出しを数える
        real = measure_grid; cnt = []
        def stub(N, d, tmp):
            cnt.append(N); return syn(4.0)[N]
        measure_grid = stub
        try:
            def run(dirs, idarg): cnt.clear(); out = mode_open(idarg, dirs); return len(cnt), out
            okd = build(base + '/o1'); n, out = run(okd, SAME_ID); row('T7 開く：全部通る・合う番号', n == 3 and any('開いた' in l for l in out) and any(l.startswith('(M1) 超える／(M2) 超える') for l in out), '呼び出し %d 回（格子ごと）' % n)
            n, out = run(okd, '1'); row('T7 開かない：番号が違う', n == 0 and out[0].startswith('開かない'), '呼び出し %d 回' % n)
            n, out = run(okd, 'xx'); row('T7 開かない：番号が文字', n == 0, '呼び出し %d 回' % n)
            n, out = run(dirs, SAME_ID); row('T7 開かない：状態に NaN の組', n == 0 and out[0].startswith('開かない'), '呼び出し %d 回' % n)
            def m128(N, rows_, g):
                rows_[0]['head']['NTH'] = 128*(2*N//3); return rows_, g
            d128 = build(base + '/o128', m128); n, out = run(d128, SAME_ID); row('T7 開かない：128 点の組', n == 0 and any('(h)' in l for l in out) and all(w in '\n'.join(out) for w in WORDS), '呼び出し %d 回' % n)
            def mnd(N, rows_, g): return rows_[:-1], g
            dnd = build(base + '/ond', mnd); n, out = run(dnd, SAME_ID); row('T7 開かない：終わっていない組', n == 0 and any('(a)' in l for l in out), '呼び出し %d 回' % n)
            cnt.clear(); mode_default(okd); row('T7 既定の口は誤差を計算しない', len(cnt) == 0, '呼び出し %d 回' % len(cnt))
        finally: measure_grid = real
        if e2e:
            out = mode_open(SAME_ID, okd); good = any(l.startswith('(M1) ') and '／(M2) ' in l for l in out) and any('開いた' in l for l in out) and any(l.startswith('記録（合否にしない') for l in out)
            row('T7 端から端：本物の読み（作り物の組：状態は s_000 の写しで、値に意味は無い）', good, '出力 %d 行' % len(out))
    finally: shutil.rmtree(base, ignore_errors=True)
    return rows


def tool_dist():
    ns = lib(24, 24); rows = []; RM = ns['RM']; kink = ns['kink']; runs = os.environ['KS2_RUNS']
    z = np.load(runs + '/kk24/s_000.npz'); S = RM.space(z['c1'])['S']
    for t in (0., TE):
        tree = interface(ns, t); mx = 0.; mism = 0; mn = 9.
        for p in 'LH':
            x, zz, w = S.pts[p]; d = tree.query(np.c_[x % 1, zz % 1])[0]; a, b = kink.rel(x, zz, t); da = np.abs(np.hypot(a, b) - R_)
            mx = max(mx, float(np.abs(d - da).max())); mism += int(((d > DELTA) != (da > DELTA)).sum()); mn = min(mn, float(np.abs(da - DELTA).min()))
        ok = mx <= 5e-5 and mism == 0; rows.append(ok)
        print('%s T4 t = %.3f：距離の差の最大 %.2e（線 5e-5）、内部の分けの食い違い %d 点、1/16 に一番近い点の差 %.2e' % ('OK  ' if ok else '外れ', t, mx, mism, mn))
    return rows


def tool_fit(N, rundir):
    """T1・T5・T6：始めの状態 s_000（当てはめだけ）。自由度・PAD・切れたセルの点・厳密解に対する誤差。"""
    M = MSTEP[N]; ns = lib(N, M); out = tempfile.mktemp(suffix='.json', prefix='ks2f_')
    r = one(N, M, rundir, [0], out)['0']; os.remove(out)
    return r


def tool_fit_all():
    runs = os.environ['KS2_RUNS']; src = {24: runs + '/kk24', 36: runs + '/kk36', 48: runs + '/kk48_96'}; R = {}; rows = []
    for N in GRIDS:
        out = tempfile.mktemp(suffix='.json', prefix='ks2g_')
        r = subprocess.run([sys.executable, '-I', os.path.abspath(__file__), '--fit', str(N), src[N], out], env=dict(os.environ), capture_output=True, text=True)
        if r.returncode: print('外れ T1 格子 %d が落ちた：%s' % (N, r.stderr[-300:])); return [False]
        R[N] = json.load(open(out))['0']; os.remove(out)
    for N in GRIDS:
        c = R[N]; npts = {p: {r: c[p][r]['n'] for r in ('inner', 'near', 'whole')} for p in ('L', 'H', 'all')}
        ok = c['ndof'] > 0 and c['pad'] == 1 and c['cut_points'] == 24 and all(v > 0 for p in npts.values() for v in p.values())
        rows.append(ok); print('%s T1 格子 %d：自由度 %d（len(y) と一致は読みの中で確認）PAD %d 切れたセルの点 %d 点の数 %s' % ('OK  ' if ok else '外れ', N, c['ndof'], c['pad'], c['cut_points'], npts))
    V = {N: {j: R[N] for j in ('1', '2', '3')} for N in GRIDS}     # 時刻 0 だけ。3 時刻に同じ物を並べる（傾きの欄の形を使う）
    why = unreadable_V(V); ok = not why; rows.append(ok); print('%s T5 有限・正・点あり：%s' % ('OK  ' if ok else '外れ', why[:3]))
    t = table(V)
    mono = all(V[24]['1'][p][r][nm] > V[36]['1'][p][r][nm] > V[48]['1'][p][r][nm] for name in ('M1', 'M2') for p, r in FIELDS[name] for nm in NORMS)
    rows.append(mono); print('%s T5 全部の欄が格子を細かくすると単調に減る' % ('OK  ' if mono else '外れ'))
    for name, line in (('M1', 3.0), ('M2', 1.8)):
        s = [x for x in t[name]['all'] if x[2] == 'T×1/3']; mn = s[0]; ok = mn[0] >= line; rows.append(ok)
        print('%s T5 %s 時刻 0 の当てはめ誤差の傾き：最小 %.3f（%s 傾き%d）≥ %.1f' % ('OK  ' if ok else '外れ', name, mn[0], mn[1], mn[3] + 1, line))
        for x in s[:3]: print('      低い方 %s 傾き%d %.3f' % (x[1], x[3] + 1, x[0]))
    # T6
    for N in GRIDS:
        sp_ = R[N]['H_split']
        for reg in ('inner', 'whole'):
            c = R[N]['H'][reg]; a, b = sp_[reg]['lo'], sp_[reg]['hi']
            ok = a['n'] + b['n'] == c['n'] and abs(a['ws'] + b['ws'] - c['ws']) <= 1e-12*c['ws'] and abs((a['l2']**2*a['ws'] if a['n'] else 0) + (b['l2']**2*b['ws'] if b['n'] else 0) - c['l2']**2*c['ws']) <= 1e-12*c['l2']**2*c['ws']
            rows.append(ok); print('%s T6 格子 %d H/%s：lo %d 点・hi %d 点・合わせ %d 点、2 乗の重み付き和が合う' % ('OK  ' if ok else '外れ', N, reg, a['n'], b['n'], c['n']))
    return rows


def main(argv):
    if argv and argv[0] == '--one': one(int(argv[1]), MSTEP[int(argv[1])], argv[2], steps(int(argv[1])), argv[3]); return 0
    if argv and argv[0] == '--fit':
        N = int(argv[1]); M = MSTEP[N]; one(N, M, argv[2], [0], argv[3]); return 0
    if argv and argv[0] == '--tools':
        part = argv[1] if len(argv) > 1 else 'all'; rows = []
        if part in ('synthetic', 'all'): rows += [r[1] for r in tool_synthetic()]
        if part in ('gates', 'all', 'e2e'): rows += [r[1] for r in tool_gates(e2e=(part == 'e2e'))]
        if part in ('dist', 'all'): rows += tool_dist()
        if part in ('fit', 'all'): rows += tool_fit_all()
        print('道具の行：%d 行中 %d 行 通る' % (len(rows), sum(rows))); return 0 if all(rows) else 1
    if argv and argv[0] == '--open':
        save = None
        if '--save' in argv: i = argv.index('--save'); save = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
        print('\n'.join(mode_open(argv[1], argv[2:5], save))); return 0
    if len(argv) == 3: ok, lines = mode_default(argv); print('\n'.join(lines)); return 0
    print(__doc__); return 2


if __name__ == '__main__': sys.exit(main(sys.argv[1:]))
