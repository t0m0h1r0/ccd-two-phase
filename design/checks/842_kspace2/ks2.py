"""粘性の跳びの組：相の中と界面の近くの空間の精度の、読みの台本（2 人目）。表 TABLE_KINK_SPACE.md（de93820887d3308230a92845230a8022220ab8a0）、固定は design/checks/842_kspace2.md の K1〜K22。
量の作り方は 685_e_space/sp.py（4a80f4fc）の字（interface・norms・measure・table）。厳密解は kink.uref。値の前に決めた事だけを書く。
使い方（Python は 1 コア・CPU 制限つきの入口で、-I をつけて流す）：
  ks2.py D36 D48 D60 [--g24 D24]          既定：値を出さない（3 本が終わったか・設定・NTH = 256 N_c・門・欠け・NaN）。格子 24 は記録だけ
  ks2.py --open 8107668736 D36 D48 D60 [--g24 D24] [--save OUT.json]   番号を引数で受け、門が全部通り、main の許しの行（open_gate）が在る時だけ値を計算して読む
  ks2.py --tools [synthetic|gates|dist|fit N|all]  道具の行
環境：KS2_PATH（コロンで区切った、走りの台本・基の方式の置き場）、KS2_RUNS（道具の行の元にする走りの置き場。--tools だけ）。"""
import os, sys, json, math, copy, subprocess, tempfile, shutil
import numpy as np

SAME_ID = '8107668736'
GRIDS = (36, 48, 60)                              # 読む格子（足し書き 2：#145 8112336006。24・36・48 から替えた）
RECORD = 24                                       # 格子 24 は記録だけ（合否・語に入れない）
MSTEP = {24: 24, 36: 54, 48: 96, 60: 150}
TABLE_VERSION = '2eb567ff9a4e66ec4833cb9956eeb9b267429850'    # 足し書き 2 の入った表の版（qa/685-time-table）
OPEN_GROUP = '粘性の跳びの組での、相の中と界面の近くの空間の精度'     # docs/now.md「未開封の値」の許しの行の組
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
         'G6 の成立ではない',
         '読む格子は 36・48・60（値の前に 24・36・48 から替えた：#145 8112336006）']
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


def peak_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20


def one(N, M, d, ks, out, fit=False):
    """格子 N の走り d の、歩 ks の状態を読んで誤差を測る。自由度の一致（K2）を確かめる。"""
    CALLS.append(('one', N))
    ns = lib(N, M); RM = ns['RM']; res = {}
    for k in ks:
        t = k*TE/M; z = np.load('%s/s_%03d.npz' % (d, k)); S = RM.space(z['c1'])['S']
        if len(z['y1']) != S.ndof: raise RuntimeError('自由度が合わない %d %d' % (len(z['y1']), S.ndof))
        res[str(k)] = measure(ns, S, z['y1'], t, interface(ns, t)); res[str(k)]['ndof'] = int(S.ndof); res[str(k)]['pad'] = int(ns['T3'].R.Space.PAD)
        res[str(k)]['cut_points'] = int(ns['G'].points.__defaults__[1])
    res['_peak_gb'] = peak_gb()
    json.dump(res, open(out, 'w'))
    return res


def measure_grid(N, d, tmp):
    """K21：格子ごとに別の process で読む。"""
    out = os.path.join(tmp, 'g%d.json' % N)
    r = subprocess.run([sys.executable, '-I', os.path.abspath(__file__), '--one', str(N), d, out], env=dict(os.environ), capture_output=True, text=True)
    if r.returncode: raise RuntimeError('格子 %d の読みが落ちた：%s' % (N, r.stderr[-400:]))
    res = json.load(open(out)); ks = steps(N)
    o = {str(j): res[str(k)] for j, k in zip((1, 2, 3), ks)}; o['_peak_gb'] = res.get('_peak_gb'); return o


# ---------------------------------------------------------------- 対照（記録。合否にしない）：厳密解を当てはめた場
CTL_GRIDS = (RECORD,) + GRIDS
STOP_ON_CONTROL_FAIL = True


def ctl_one(N, out):
    """格子 N・時刻 T/3・2T/3・T の、厳密な円（中心 x₀ + U t）の上の曲線に、時刻 t の厳密解を当てはめた場の誤差（走りを使わない）。"""
    M = MSTEP[N]; ns = lib(N, M); T, D, RM, G, T3, kink = ns['T'], ns['D'], ns['RM'], ns['G'], ns['T3'], ns['kink']
    import t4
    D.a = D.a_ = T3.a = t4.R0 = R_; D.CTR = np.array(X0); D.T = TE; D.TAU = TE/M; D.setup()
    NC = 2*N//3; res = {}
    for j, k in zip((1, 2, 3), steps(N)):
        t = k*TE/M; ctr = np.array(X0) + t*np.asarray(kink.UV)
        c0 = np.asarray(RM.make_c(NC, (ctr - .5)*N, N)); P = RM.space(c0); S, Z = P['S'], P['Z']
        q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(D.uref(q.p[p][0], q.p[p][1], t)) for p in q.p}
        y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5)
        if len(y) != S.ndof: raise RuntimeError('自由度が合わない')
        res[str(j)] = measure(ns, S, y, t, interface(ns, t)); del q, B, P, S, Z, y
    res['_peak_gb'] = peak_gb()
    json.dump(res, open(out, 'w'))
    return res


def control_grid(N, tmp):
    out = os.path.join(tmp, 'c%d.json' % N)
    r = subprocess.run([sys.executable, '-I', os.path.abspath(__file__), '--ctl', str(N), out], env=dict(os.environ), capture_output=True, text=True)
    if r.returncode or not os.path.exists(out): raise RuntimeError('格子 %d の対照が落ちた（メモリか計算）：%s' % (N, r.stderr[-300:]))
    return json.load(open(out))


def control_lines(C):
    """48 欄（(M1) 12 + (M2) 36）× 2 ノルムでなく、欄 × 3 時刻の全部を、格子 24・36・48・60 の値と 3 つの傾きで並べる。"""
    out = ['対照（記録・合否にしない）：厳密解を当てはめた場（同じ格子・同じ時刻・厳密な円の上の曲線）。値 24・36・48・60｜p(24→36) p(36→48) p(48→60)｜*は読みの線に届かない傾き']
    n = 0; short = {'M1': [], 'M2': []}; allsl = {'M1': [[], []], 'M2': [[], []]}
    for name in ('M1', 'M2'):
        for p, reg in FIELDS[name]:
            for nm in NORMS:
                for j in ('1', '2', '3'):
                    e = [C[N][j][p][reg][nm] for N in CTL_GRIDS]; n += 1
                    try:
                        sl = [slope(e[i], e[i + 1], CTL_GRIDS[i], CTL_GRIDS[i + 1]) for i in range(3)]
                        mk = ['*' if (i > 0 and not sl[i] >= LINE[name]) else '' for i in range(3)]
                        for i in (1, 2): allsl[name][i - 1].append((sl[i], '%s/%s/%s T×%s/3' % (p, reg, nm, j)))
                        if mk[1] or mk[2]: short[name].append('%s/%s/%s T×%s/3' % (p, reg, nm, j))
                        out.append('対照 %s %s/%s/%s T×%s/3：%s｜%.3f%s %.3f%s %.3f%s' % (name, p, reg, nm, j, ' '.join(fmt(x) for x in e), sl[0], '', sl[1], mk[1], sl[2], mk[2]))
                    except (TypeError, ValueError, ZeroDivisionError): out.append('対照 %s %s/%s/%s T×%s/3：作れない' % (name, p, reg, nm, j)); short[name].append('作れない %s/%s/%s T×%s/3' % (p, reg, nm, j))
    out.append('対照の行数：%d（(M1) 12・(M2) 36 の全部。時刻 T/3・2T/3・T を行ごとに含む）' % n)
    for name in ('M1', 'M2'):
        for i, lab in ((0, 'p(36→48)'), (1, 'p(48→60)')):
            v = sorted(allsl[name][i]); out.append('対照 %s %s 低い方から 3 つ：%s｜線 %.1f に届かない欄 %d 個' % (name, lab, '；'.join('%s %.3f' % (b, a) for a, b in v[:3]), LINE[name], sum(1 for a, b in v if not a >= LINE[name])))
    return out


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
                    sl = [slope(e[0], e[1], GRIDS[0], GRIDS[1]), slope(e[1], e[2], GRIDS[1], GRIDS[2])]; n += 1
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
            nm = '；'.join('%s %s 傾き%d %.3f' % (x[1], x[2], x[3] + 1, x[0]) for x in r['bad'])
            lines.append('(%s) 超えない（線 %.1f 未満の傾き %d 個。名指し：%s）。低い方から 3 つ：%s' % (name, line, len(r['bad']), nm, lows)); res.append('超えない')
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
def mode_default(dirs, d24=None):
    g = gate_all(dirs); lines = []
    for N in GRIDS:
        why, info = g[N]
        lines.append('格子 %d：%s｜歩 %s/%d｜NTH %s（256 N_c = %d）' % (N, '門 全部通る' if not why else '門 外れ', info.get('steps', '?'), MSTEP[N], info.get('NTH', '?'), NTH_PER_NC*(2*N//3)))
        for w in why: lines.append('  外れ：' + w)
    ok = not any(g[N][0] for N in GRIDS)
    if d24:
        why24, info24 = check_run(d24, RECORD)
        lines.append('格子 24（記録だけ。合否・語に入れない）：%s' % ('門 全部通る' if not why24 else '行 0 に当たる：' + '；'.join(why24[:4]) + '。その訳を書いて並べない（語は替えない）'))
    else: lines.append('格子 24（記録だけ）：走りの指定が無い。記録は並べない')
    lines.append('256 点でも届かない走りが出たら、512 点へは替えない（読めないで終わる）。') if not ok else None
    lines.append('門：%s。値は開いていない（既定の口）。' % ('36・48・60 の 3 本とも全部通る。--open 8107668736 で開ける（許しの行も要る）' if ok else '外れが在る。読めない（行 0）。--open は開かない'))
    return ok, lines + header()


def open_gate_default():
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
    from tools.ops.open_gate import require_open
    return require_open(TABLE_VERSION, OPEN_GROUP)


def mode_open(idarg, dirs, save=None, d24=None, gatefn=None, controlfn=None):
    ok, lines = mode_default(dirs, d24)
    if str(idarg) != SAME_ID: return ['開かない：同じ答えの確かめの番号が %s と違う。' % SAME_ID] + lines
    if not ok: return ['開かない：門が外れている。'] + lines
    try: (gatefn or open_gate_default)()          # 値を 1 つも読む前に、main の許しの行を確かめる（#902）
    except SystemExit as ex: return ['%s' % (ex.code if isinstance(ex.code, str) else '開かない：許しの行が確かめられない')] + lines
    tmp = tempfile.mkdtemp(prefix='ks2_')
    try:
        C = {}; peaks = []
        try:                                          # 値を読む前に対照を済ませる。落ちたら対照が無いまま進まない
            for N in CTL_GRIDS: C[N] = (controlfn or control_grid)(N, tmp); peaks.append(('対照 格子 %d' % N, (C[N] or {}).get('_peak_gb')))
            if not all(C.values()): C = {}
        except Exception as ex:
            if STOP_ON_CONTROL_FAIL: shutil.rmtree(tmp, ignore_errors=True); return ['開かない：対照が済まない（値は読まない）：%s' % str(ex)[:200]] + lines
            C = {}
        V = {}
        for N, d in zip(GRIDS, dirs):
            V[N] = measure_grid(N, d, tmp); peaks.append(('読み 格子 %d' % N, V[N].get('_peak_gb')))
        V24 = None; note24 = []
        if d24:
            if check_run(d24, RECORD)[0]: note24 = ['格子 24：行 0 に当たるので並べない（語は替えない）']
            else:
                try: V24 = measure_grid(RECORD, d24, tmp)
                except Exception as ex: note24 = ['格子 24：読みが落ちた（記録だけ）：%s' % str(ex)[:100]]
        if save: json.dump({str(N): V[N] for N in GRIDS}, open(save, 'w'))
    finally: shutil.rmtree(tmp, ignore_errors=True)
    out, res = read_V(V)
    return ['開いた：番号 %s・門 全部通る・許しの行が在る。' % idarg] + [l for l in lines if l.startswith('格子 24')] + out + ['(M1) %s／(M2) %s' % res] + note24 + (control_lines(C) if C else ['対照：無し']) + ['各 process の最大メモリ（GB）：' + '、'.join('%s %s' % (a, ('%.2f' % b) if isinstance(b, (int, float)) else '?') for a, b in peaks)] + split_lines(V) + table_lines(V, V24) + header()


def fmt(x): return '無し' if x is None else '%.4e' % x


def table_lines(V, V24=None):
    out = ['傾きの散り（欄・時刻ごとの l2/max の値（格子 36・48・60）と 傾き 36→48・48→60）' + ('。格子 24 は記録：p(24→36) を最後に並べる' if V24 else '')]
    for name in ('M1', 'M2'):
        for p, reg in FIELDS[name]:
            for nm in NORMS:
                for j in ('1', '2', '3'):
                    try:
                        e = [V[N][j][p][reg][nm] for N in GRIDS]; sl = [slope(e[0], e[1], GRIDS[0], GRIDS[1]), slope(e[1], e[2], GRIDS[1], GRIDS[2])]
                        rec = ''
                        if V24:
                            try: rec = '｜記録 p(24→36) %.3f' % slope(V24[str(j)][p][reg][nm], e[0], 24, 36)
                            except (TypeError, ValueError, ZeroDivisionError, KeyError): rec = '｜記録 p(24→36) 作れない'
                        out.append('%s %s/%s/%s T×%s/3：%s %s %s｜%.3f %.3f%s' % (name, p, reg, nm, j, fmt(e[0]), fmt(e[1]), fmt(e[2]), *sl, rec))
                    except (TypeError, ValueError, ZeroDivisionError): out.append('%s %s/%s/%s T×%s/3：作れない' % (name, p, reg, nm, j))
    return out


def split_lines(V):
    out = ['記録（合否にしない・K17）：重い相を r < R₂ = .32（lo）と r ≥ R₂（hi）に分ける。幅 .13 の帯は格子 24 で約 3 セルなので、超えない時も、この表では訳を分けない（線は替えない）']
    for reg in ('inner', 'whole'):
        for part in ('lo', 'hi'):
            for nm in NORMS:
                for j in ('1', '2', '3'):
                    e = [V[N][j]['H_split'][reg][part][nm] for N in GRIDS]
                    if any(x is None for x in e): out.append('H/%s/%s/%s T×%s/3：点無し' % (reg, part, nm, j)); continue
                    try: sl = [slope(e[0], e[1], GRIDS[0], GRIDS[1]), slope(e[1], e[2], GRIDS[1], GRIDS[2])]; sls = '%.3f %.3f' % tuple(sl)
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
    V = scale(syn(4.0), 48, '1', 'H', 'inner', 'max', 1.2); lines, res = read_V(V); t = table(V)
    row('T3 (M1) の 1 欄だけ悪い', res == ('超えない', '超える') and t['M1']['bad'] and t['M1']['bad'][0][1] == 'H/inner/max' and t['M1']['bad'][0][2] == 'T×1/3', '%s／%s 名指し %s' % (res + (t['M1']['bad'][:1],)))
    V = scale(syn(4.0), 48, '2', 'all', 'whole', 'l2', 1.2); lines, res = read_V(V); t = table(V)
    row('T3 (M2) の 1 欄だけ 1.2 倍（傾きは 1.8 以上のまま）', res == ('超える', '超える'), '%s／%s' % res)
    V = scale(syn(4.0), 48, '2', 'all', 'whole', 'l2', 4.0); lines, res = read_V(V); t = table(V)
    row('T3 (M2) の 1 欄だけ 4 倍', res == ('超える', '超えない') and t['M2']['bad'][0][1] == 'all/whole/l2' and t['M2']['bad'][0][2] == 'T×2/3', '%s／%s 名指し %s' % (res + (t['M2']['bad'][:1],)))
    V = scale(syn(4.0), 48, '1', 'L', 'inner', 'l2', 4.0); lines, res = read_V(V)
    row('T8 行 1 (M1) が落ち (M2) は通る（M1 の欄だけ 4 倍）', res == ('超えない', '超える'), '%s／%s' % res)
    V = syn(4.0); V[36]['1']['L']['inner'] = dict(l2=None, max=None, n=0, ws=0.); lines, res = read_V(V)
    row('点の無い領域は読めない', res == ('読めない', '読めない') and '点の無い領域' in lines[0], lines[0][:100])
    V = syn(4.0); V[48]['2']['H']['near']['max'] = 0.; lines, res = read_V(V)
    row('誤差 0 は読めない', res == ('読めない', '読めない'), lines[0][:100])
    V = syn(4.0); V[48]['2']['H']['near']['l2'] = float('nan'); lines, res = read_V(V)
    row('誤差 NaN は読めない', res == ('読めない', '読めない'), lines[0][:100])
    out = '\n'.join(header()); row('T9 7 つの字', all(w in out for w in WORDS) and len(WORDS) == 7, '7 つ（読む格子 36・48・60 の字を含む）')
    # 足し書き 2：格子・歩・NTH・傾きの組
    row('T10 読む格子と歩（格子 60：M = 150、歩 50・100・150、N_c = 40、NTH = 10240）', GRIDS == (36, 48, 60) and steps(60) == [50, 100, 150] and 2*60//3 == 40 and NTH_PER_NC*40 == 10240 and steps(36) == [18, 36, 54] and steps(48) == [32, 64, 96], '%s %s' % (GRIDS, steps(60)))
    t = table(syn(4.0)); sl = sorted(set(round(x[0], 12) for x in t['M1']['all']))
    row('T10 傾きの組：h^4 の合成で p(36→48) = p(48→60) = 4（ln(4/3)・ln(5/4) の取り違えが無い）', sl == [4.0], str(sl))
    t = table(syn(1.7)); sl = sorted(set(round(x[0], 12) for x in t['M2']['all']))
    row('T10 同、h^1.7 で両方の傾きが 1.7', sl == [1.7], str(sl))
    V = syn(4.0); V[48]['1']['L']['inner']['l2'] *= 1.5; t = table(V); bad = {(x[3]) for x in t['M1']['bad']}
    row('T10 中の格子 48 の 1 欄だけ大きい：p(36→48) が下がり p(48→60) は上がる（名指しは傾き 1 つめ）', bad == {0}, '外れた傾きの番号 %s' % sorted(bad))
    old = slope
    try:
        globals()['slope'] = lambda ea, eb, Na, Nb: math.log(ea/eb)/math.log(1.5)       # 直しを外した形（24→36 の ln 1.5 のまま）
        t2 = table(syn(4.0)); sl2 = sorted(set(round(x[0], 6) for x in t2['M1']['all']))
    finally: globals()['slope'] = old
    row('T10 直しを外すと落ちる：傾きの分母を ln 1.5 に戻した形は、上の「傾きの組」の行（= 4）に当たらない', sl2 != [4.0], str(sl2))
    return rows


def tool_gates(e2e=False):
    global measure_grid, STOP_ON_CONTROL_FAIL
    runs = os.environ['KS2_RUNS']; rows = []
    def row(name, ok, msg): rows.append((name, bool(ok), msg)); print('%s %s %s' % ('OK  ' if ok else '外れ', name, msg))
    g1 = [dict(eta=.15, m=.01, qend=.02, kappa=[.1, .2], s=.03, st=.04, area=-.05, omega=[.06, .07], gap=[1., 2.])]
    want = math.sqrt(.15**2/.075) + .3 + .075*8*.3 + .01 + .02 + .03 + .04 + .05 + .13 + 3*.075/256
    row('T7 R_of の手計算（N = 4、M = 1）', abs(R_of(g1, 4, 1) - 1.3086014637) < 1e-9 and abs(R_of(g1, 4, 1) - want) < 1e-12, '%.10f（手計算 1.3086014637）' % R_of(g1, 4, 1))
    base = tempfile.mkdtemp(prefix='ks2_t_')
    G0 = GRIDS[0]; NC0 = 2*G0//3
    try:
        src = {24: runs + '/kk24', 36: runs + '/kk36', 48: runs + '/kk48_96', 60: os.environ.get('KS2_S60', runs + '/kk48_96')}
        tpl = [json.loads(x) for x in open(src[48] + '/log') if x.strip()]; tg = [json.loads(x) for x in open(src[48] + '/gate.jsonl') if x.strip()]
        trecs = [r for r in tpl if 'rec' in r and r['rec']['k'] >= 1]
        def build(root, mut=None, grids=GRIDS):
            dirs = []
            for N in grids:
                M = MSTEP[N]; d = '%s/n%d' % (root, N); os.makedirs(d); NC = 2*N//3
                head = copy.deepcopy(tpl[0]['head']); head.update(N=N, Nc=NC, M=M, NTH=NTH_PER_NC*NC, tau=TE/M)
                recs = [copy.deepcopy(trecs[i % len(trecs)]) for i in range(M)]          # 格子 60 は 150 歩：元の 96 歩を巡らせる
                for i, r in enumerate(recs): r['rec']['k'] = i + 1
                lines_row = copy.deepcopy([r for r in tpl if 'lines' in r][0])
                rows_ = [dict(head=head), dict(rec=dict(k=0)), lines_row] + recs + [dict(done=True)]
                g = [copy.deepcopy(tg[i % len(tg)]) for i in range(M)]
                for i, x in enumerate(g): x['k'] = i + 1
                if mut: rows_, g = mut(N, rows_, g)
                if rows_ is not None: open(d + '/log', 'w').write('\n'.join(json.dumps(r) for r in rows_) + '\n')
                if g is not None: open(d + '/gate.jsonl', 'w').write('\n'.join(json.dumps(x) for x in g) + '\n')
                for k in steps(N):
                    if os.path.exists(src[N] + '/s_000.npz') and not (mut and getattr(mut, 'nostate', False) and N == G0): shutil.copy(src[N] + '/s_000.npz', d + '/s_%03d.npz' % k)
                dirs.append(d)
            return dirs
        dirs = build(base + '/ok'); ok, lines = mode_default(dirs)
        row('T7 元（全部通る組。格子 36・48・60）', ok, '；'.join(l for l in lines if l.startswith('格子 ') and '：門' in l)[:240] + ' '.join(l for l in lines if l.startswith('  外れ'))[:300])
        def case(name, want, mut, grid=G0):
            root = base + '/c%d' % len(rows); dirs = build(root, mut); g = gate_all(dirs)
            hit = [w for w in g[grid][0] if w.startswith(want)]; others = [w for N in GRIDS for w in g[N][0] if not w.startswith(want) or N != grid]
            row(name, hit and not others, '期待 %s｜出た %s' % (want, g[grid][0][:2]))
        def rec_set(f, grid=G0):
            def m(N, rows_, g):
                if N == grid: f(rows_, g)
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
        def nogate(N, rows_, g): return rows_, (None if N == G0 else g)
        case('T7 (f) gate.jsonl が無い', '(f)', nogate)
        case('T7 (g) R > .1 h⁴', '(g)', rec_set(lambda r, g: g[3].__setitem__('eta', 1.0)))
        for nth in (128, 64, 512):
            case('T7 (h) NTH = %d N_c' % nth, '(h)', rec_set(lambda r, g, nth=nth: r[0]['head'].__setitem__('NTH', nth*NC0)))
        case('T7 (i) 設定 r = 100', '(i)', rec_set(lambda r, g: r[0]['head'].__setitem__('r', 100.)))
        case('T7 (i) M が違う', '(i)', rec_set(lambda r, g: r[0]['head'].__setitem__('M', 12)))
        # 格子 60 の字：M = 150・NTH = 10240。前の格子の字（M = 96・NTH = 8192）は外れる
        case('T7 格子 60：NTH = 8192（格子 48 の字）は (h)', '(h)', rec_set(lambda r, g: r[0]['head'].__setitem__('NTH', 8192), grid=60), grid=60)
        case('T7 格子 60：M = 96（格子 48 の字）は (i)', '(i)', rec_set(lambda r, g: r[0]['head'].__setitem__('M', 96), grid=60), grid=60)
        def nostate(N, rows_, g): return rows_, g
        nostate.nostate = True
        case('T7 (j) s_kkk が無い', '(j)', nostate)
        root = base + '/nan'; dirs = build(root); zp = dirs[0] + '/s_%03d.npz' % steps(G0)[1]; z = dict(np.load(zp)); z['y1'] = z['y1'].copy(); z['y1'][3] = np.nan; np.savez(zp, **z)
        g = gate_all(dirs); row('T7 (j) 状態に NaN', any(w.startswith('(j)') for w in g[G0][0]) and not g[48][0] and not g[60][0], str(g[G0][0][:1]))
        # 格子 24（記録だけ）
        d24 = build(base + '/r24', None, grids=(24,))[0]; okd = build(base + '/o1')
        w24, _ = check_run(d24, 24); row('T7 格子 24 の元の組は門を通る（記録の側）', not w24, str(w24[:2]))
        def m24(N, rows_, g): return rows_, g
        d24b = build(base + '/r24b', rec_set(lambda r, g: r[0]['head'].__setitem__('NTH', 128*16), grid=24), grids=(24,))[0]
        # 開かない事：誤差を計算する関数の呼び出しを数える
        real = measure_grid; cnt = []
        def stub(N, d, tmp): cnt.append(N); return syn(4.0, grids=(24,) + GRIDS)[N]
        measure_grid = stub
        yes = lambda: 'permit'
        try:
            cc = []
            def ctl_stub(N, tmp): cc.append(N); return syn(4.0, grids=(24,) + GRIDS)[N]
            def run(dirs, idarg, d24=None, gatefn=yes, controlfn=ctl_stub): cnt.clear(); cc.clear(); out = mode_open(idarg, dirs, d24=d24, gatefn=gatefn, controlfn=controlfn); return len(cnt), out
            n, out = run(okd, SAME_ID); row('T7 開く：全部通る・合う番号・許し有り', n == 3 and any('開いた' in l for l in out) and any(l.startswith('(M1) 超える／(M2) 超える') for l in out) and any('走りの指定が無い' in l for l in out), '呼び出し %d 回（格子ごと）' % n)
            n, out = run(okd, SAME_ID, d24); row('T7 開く：格子 24 を足す（記録）。36・48・60 の 3 回＋格子 24 の 1 回、記録の p(24→36) が並ぶ', n == 4 and any('記録 p(24→36)' in l for l in out), '呼び出し %d 回' % n)
            n, out = run(okd, SAME_ID, d24b); row('T7 格子 24 が行 0 に当たる：並べず語は同じ', n == 3 and any('行 0 に当たる' in l for l in out) and any(l.startswith('(M1) 超える／(M2) 超える') for l in out) and not any('記録 p(24→36)' in l for l in out), '呼び出し %d 回' % n)
            n, out = run(okd, '1'); row('T7 開かない：番号が違う', n == 0 and out[0].startswith('開かない'), '呼び出し %d 回' % n)
            n, out = run(okd, 'xx'); row('T7 開かない：番号が文字', n == 0, '呼び出し %d 回' % n)
            n, out = run(dirs, SAME_ID); row('T7 開かない：状態に NaN の組', n == 0 and out[0].startswith('開かない'), '呼び出し %d 回' % n)
            def m128(N, rows_, g):
                rows_[0]['head']['NTH'] = 128*(2*N//3); return rows_, g
            d128 = build(base + '/o128', m128); n, out = run(d128, SAME_ID); row('T7 開かない：128 点の組', n == 0 and any('(h)' in l for l in out) and all(w in '\n'.join(out) for w in WORDS), '呼び出し %d 回' % n)
            def mnd(N, rows_, g): return rows_[:-1], g
            dnd = build(base + '/ond', mnd); n, out = run(dnd, SAME_ID); row('T7 開かない：終わっていない組', n == 0 and any('(a)' in l for l in out), '呼び出し %d 回' % n)
            cnt.clear(); mode_default(okd); row('T7 既定の口は誤差を計算しない', len(cnt) == 0, '呼び出し %d 回' % len(cnt))
            # T12 対照（厳密解を当てはめた場）：48 行を、同じ格子・時刻で並べる。落ちたら対照が無いまま進まない
            def nctl(out): return sum(1 for l in out if l.startswith('対照 M') and 'T×' in l and '｜' in l and 'p(' not in l)
            n, out = run(okd, SAME_ID); row('T12 対照が 48 行（(M1) 12・(M2) 36）並び、格子 24・36・48・60 の 4 回計算する', nctl(out) == 48 and cc == [24, 36, 48, 60] and any('各 process の最大メモリ' in l for l in out), '対照の行 %d・計算 %s' % (nctl(out), cc))
            n, out = run(okd, SAME_ID, controlfn=lambda N, tmp: None); row('T12 直しを外すと落ちる：対照を並べない形は 48 行にならない', nctl(out) != 48, '対照の行 %d' % nctl(out))
            def bad_ctl(N, tmp): raise RuntimeError('メモリ不足（例）')
            n, out = run(okd, SAME_ID, controlfn=bad_ctl); row('T12 対照が落ちたら止まる：誤差の関数 0 回・「対照が済まない」', n == 0 and out[0].startswith('開かない：対照が済まない'), '呼び出し %d 回' % n)
            STOP_ON_CONTROL_FAIL = False
            try: n2, _ = run(okd, SAME_ID, controlfn=bad_ctl)
            finally: STOP_ON_CONTROL_FAIL = True
            row('T12 直しを外すと落ちる：止まらない形では、対照が落ちても誤差を計算する（上の行の n == 0 を満たさない）', n2 == 3, '呼び出し %d 回' % n2)
            # T11 open_gate（#902）：許しの行が無ければ開かない事を例で
            def refuse(): raise SystemExit('開かない：許しの行が無い（例）')
            n, out = run(okd, SAME_ID, gatefn=refuse); row('T11 許しが無い（拒否する門）：誤差の関数 0 回・対照も 0 回、理由の行が出て、7 つの字が付く', n == 0 and cc == [] and out[0].startswith('開かない：許しの行が無い') and all(w in '\n'.join(out) for w in WORDS), '呼び出し %d 回' % n)
            # 直しを外した形（門を呼ばない）なら、同じ拒否の例で誤差の関数が呼ばれる＝上の行が落ちる
            n, out = run(okd, SAME_ID, gatefn=lambda: None); row('T11 直しを外すと落ちる：門を呼ばない形では、許しが無い例でも誤差を計算する（上の行の条件 n == 0 を満たさない）', n == 3, '呼び出し %d 回' % n)
            # 実の open_gate：本物の main には許しの行が無い → 開かない
            real_ok = False
            try: open_gate_default()
            except SystemExit as ex: real_ok = isinstance(ex.code, str) and ex.code.startswith('開かない')
            row('T11 実の open_gate（この枝の origin/main）：許しの行が無ければ SystemExit（開かない）', real_ok, '本物の main の now.md を読んだ結果')
            cnt.clear(); out = mode_open(SAME_ID, okd); row('T11 実の open_gate を通る口：誤差の関数 0 回（許しが無い間は開かない）', len(cnt) == 0 and out[0].startswith('開かない'), out[0][:90])
            # 許しの行が在る例（一時のリポジトリ）：許可される。表の版・組が違えば拒否
            import subprocess as sp_
            sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
            from tools.ops.open_gate import require_open
            bare = base + '/bare.git'; wc = base + '/wc'
            sp_.run(['git', 'init', '-q', '--bare', '-b', 'main', bare], check=True); sp_.run(['git', 'clone', '-q', bare, wc], check=True, capture_output=True)
            def commit(txt):
                os.makedirs(wc + '/docs', exist_ok=True); open(wc + '/docs/now.md', 'w').write(txt)
                for c in (['add', '-A'], ['-c', 'user.name=t', '-c', 'user.email=none', 'commit', '-qm', 'x', '--allow-empty'], ['push', '-q', 'origin', 'HEAD:main']): sp_.run(['git', '-C', wc] + c, check=True, capture_output=True)
            commit('## 未開封の値\n許す：%s %s\n' % ('other', OPEN_GROUP)); refused = False
            try: require_open(TABLE_VERSION, OPEN_GROUP, repo=wc)
            except SystemExit: refused = True
            row('T11 例：許しの行が無い（別の版の行だけ）→ 拒否', refused, '')
            commit('## 未開封の値\n- 許す：%s %s\n' % (TABLE_VERSION, OPEN_GROUP)); permitted = False
            try: permitted = bool(require_open(TABLE_VERSION, OPEN_GROUP, repo=wc))
            except SystemExit: pass
            row('T11 例：許しの行が在る → 許可', permitted, '')
            n, out = run(okd, SAME_ID, gatefn=lambda: require_open(TABLE_VERSION, OPEN_GROUP, repo=wc)); row('T11 例：許しの行が在る一時のリポジトリを門にした口は開く（3 回）', n == 3, '呼び出し %d 回' % n)
            commit('## 別の節\n許す：%s %s\n' % (TABLE_VERSION, OPEN_GROUP)); refused = False
            try: require_open(TABLE_VERSION, OPEN_GROUP, repo=wc)
            except SystemExit: refused = True
            row('T11 例：「未開封の値」の節の外の行 → 拒否', refused, '')
        finally: measure_grid = real
        if e2e:
            cl = os.environ.get('KS2_CTL_LOAD'); cf = (lambda N, tmp, J=(json.load(open(cl)) if cl else None): J[str(N)]) if cl else None
            out = mode_open(SAME_ID, okd, d24=d24, gatefn=yes, controlfn=cf); good = any(l.startswith('(M1) ') and '／(M2) ' in l for l in out) and any('開いた' in l for l in out) and any(l.startswith('記録（合否にしない') for l in out) and any('記録 p(24→36)' in l for l in out) and sum(1 for l in out if l.startswith('対照 M') and 'T×' in l and '｜' in l and 'p(' not in l) == 48
            row('T7 端から端：本物の読み（作り物の組：状態は当てはめた s_000 の写しで、値に意味は無い。許しの門だけ差し替え）', good, '出力 %d 行' % len(out))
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


def fit_save(N, outdir):
    """走りを使わずに、時刻 0 の厳密解を空間に当てはめる（tk.py の始めの当てはめと同じ式）。outdir/s_000.npz に c1・y1。"""
    M = MSTEP[N]; ns = lib(N, M); T, D, RM, G, T3 = ns['T'], ns['D'], ns['RM'], ns['G'], ns['T3']
    import t4
    CTR = np.array(X0); D.a = D.a_ = T3.a = t4.R0 = R_; D.CTR = CTR; D.T = TE; D.TAU = TE/M; D.setup()
    NC = 2*N//3; c0 = np.asarray(RM.make_c(NC, (CTR - .5)*N, N)); P = RM.space(c0); S, Z = P['S'], P['Z']
    q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(D.uref(q.p[p][0], q.p[p][1], 0.)) for p in q.p}
    y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5)
    os.makedirs(outdir, exist_ok=True); np.savez(outdir + '/s_000.npz', c1=c0, y1=y)


def tool_ctl():
    """対照（時刻ごと・4 格子）。既知の答え：表の固定の時点の 4 欄（p(24→36)）。結果は KS2_CTL_SAVE に保存。"""
    tmp = tempfile.mkdtemp(prefix='ks2_ctl_'); C = {}; rows = []
    def row(name, ok, msg): rows.append(bool(ok)); print('%s %s %s' % ('OK  ' if ok else '外れ', name, msg))
    try:
        for N in CTL_GRIDS: C[N] = control_grid(N, tmp)
        print('各格子の最大メモリ（GB）：' + '、'.join('%d：%.2f' % (N, C[N]['_peak_gb']) for N in CTL_GRIDS))
        if os.environ.get('KS2_CTL_SAVE'): json.dump({str(N): C[N] for N in CTL_GRIDS}, open(os.environ['KS2_CTL_SAVE'], 'w'))
        known = {('H/inner/max', '1'): 3.750, ('H/inner/max', '2'): 3.669, ('H/inner/max', '3'): 3.462, ('L/inner/max', '3'): 3.758}
        got = {}; below = set()
        for name in ('M1', 'M2'):
            for p, reg in FIELDS[name]:
                for nm in NORMS:
                    for j in ('1', '2', '3'):
                        sl = slope(C[24][j][p][reg][nm], C[36][j][p][reg][nm], 24, 36)
                        if not sl >= LINE[name]: below.add((name, '%s/%s/%s' % (p, reg, nm), j))
                        got[('%s/%s/%s' % (p, reg, nm), j)] = sl
        ok = all(abs(got[k] - v) <= 6e-4 for k, v in known.items())
        row('T12 既知の答え：表の固定の時点の 4 欄の p(24→36)（3.750・3.669・3.462・3.758）に 6e-4 以内で合う', ok, '；'.join('%s T×%s/3 %.4f（表 %.3f）' % (k[0], k[1], got[k], v) for k, v in known.items()))
        want = {('M1',) + k for k in known}
        row('T12 p(24→36) が線に届かない欄は、その 4 欄だけ（(M2) は全部 1.8 以上）', below == want, str(sorted(below)))
        lines = control_lines(C); row('T12 対照の行 48', sum(1 for l in lines if l.startswith('対照 M') and '｜' in l and 'p(' not in l) == 48, '')
        for l in lines:
            if l.startswith('対照 M') and 'p(' in l: print('    ' + l)
    finally: shutil.rmtree(tmp, ignore_errors=True)
    return rows


def tool_fit_all(save60=None):
    """T1・T5・T6：当てはめた場（走りを使わない）。格子 24・36・48・60。"""
    runs = os.environ.get('KS2_RUNS'); R = {}; rows = []; tmp = tempfile.mkdtemp(prefix='ks2_fit_')
    def row(name, ok, msg): rows.append(bool(ok)); print('%s %s %s' % ('OK  ' if ok else '外れ', name, msg))
    try:
        for N in (24,) + GRIDS:
            out = tmp + '/f%d.json' % N
            r = subprocess.run([sys.executable, '-I', os.path.abspath(__file__), '--fit', str(N), tmp + '/s%d' % N, out], env=dict(os.environ), capture_output=True, text=True)
            if r.returncode: print('外れ T1 格子 %d が落ちた：%s' % (N, r.stderr[-400:])); return [False]
            R[N] = json.load(open(out))['0']
        if save60: shutil.copytree(tmp + '/s60', save60)
        if runs and os.path.exists(runs + '/kk24/s_000.npz'):
            a = np.load(runs + '/kk24/s_000.npz'); b = np.load(tmp + '/s24/s_000.npz'); d = float(np.abs(a['y1'] - b['y1']).max()); dc = float(np.abs(a['c1'] - b['c1']).max())
            row('T1 走りを使わない当てはめが、A の走りの始めの状態（格子 24）と合う', d <= 1e-8*max(1., float(np.abs(a['y1']).max())) and dc <= 1e-12, 'y1 の差の最大 %.1e、c1 の差の最大 %.1e' % (d, dc))
        for N in (24,) + GRIDS:
            c = R[N]; npts = {p: {r: c[p][r]['n'] for r in ('inner', 'near', 'whole')} for p in ('L', 'H', 'all')}
            ok = c['ndof'] > 0 and c['pad'] == 1 and c['cut_points'] == 24 and all(v > 0 for p in npts.values() for v in p.values())
            row('T1 格子 %d' % N, ok, '自由度 %d PAD %d 切れたセルの点 %d 合わせの点の数 %s' % (c['ndof'], c['pad'], c['cut_points'], npts['all']))
        V = {N: {j: R[N] for j in ('1', '2', '3')} for N in GRIDS}
        why = unreadable_V(V); row('T5 有限・正・点あり', not why, str(why[:3]))
        mono = all(R[24][p][r][nm] > R[36][p][r][nm] > R[48][p][r][nm] > R[60][p][r][nm] for name in ('M1', 'M2') for p, r in FIELDS[name] for nm in NORMS)
        row('T5 全部の欄が格子 24・36・48・60 で単調に減る', mono, '')
        t = table(V); rec24 = {}
        for name in ('M1', 'M2'):
            line = LINE[name]; allv = sorted(t[name]['all'], key=lambda x: (x[0], x[1], x[2], x[3]))
            print('--- %s 当てはめた場（時刻 0）の傾き：低い方から 3 つずつ' % name)
            for idx, lab in ((0, 'p(36→48)'), (1, 'p(48→60)')):
                sub = [x for x in allv if x[3] == idx and x[2] == 'T×1/3']      # 時刻 0 の 1 つ（3 時刻は同じ物）
                print('    %s：%s' % (lab, '；'.join('%s %.3f' % (x[1], x[0]) for x in sub[:3])))
                short = [x for x in sub if x[0] < line]
                print('    %s の線 %.1f に届かない欄 %d 個%s' % (lab, line, len(short), '：' + '；'.join('%s %.3f' % (x[1], x[0]) for x in short) if short else ''))
        # 記録：p(24→36)
        print('--- 記録 p(24→36)：低い方から 3 つずつ')
        for name in ('M1', 'M2'):
            v = sorted((slope(R[24][p][r][nm], R[36][p][r][nm], 24, 36), '%s/%s/%s' % (p, r, nm)) for p, r in FIELDS[name] for nm in NORMS)
            print('    %s：%s｜線 %.1f に届かない欄 %d 個' % (name, '；'.join('%s %.3f' % (b, a) for a, b in v[:3]), LINE[name], sum(1 for a, b in v if a < LINE[name])))
        for N in GRIDS:
            sp_ = R[N]['H_split']
            for reg in ('inner', 'whole'):
                c = R[N]['H'][reg]; a, b = sp_[reg]['lo'], sp_[reg]['hi']
                ok = a['n'] + b['n'] == c['n'] and abs(a['ws'] + b['ws'] - c['ws']) <= 1e-12*c['ws'] and abs((a['l2']**2*a['ws'] if a['n'] else 0) + (b['l2']**2*b['ws'] if b['n'] else 0) - c['l2']**2*c['ws']) <= 1e-12*c['l2']**2*c['ws']
                row('T6 格子 %d H/%s' % (N, reg), ok, 'lo %d 点・hi %d 点・合わせ %d 点' % (a['n'], b['n'], c['n']))
    finally: shutil.rmtree(tmp, ignore_errors=True)
    return rows


def main(argv):
    if argv and argv[0] == '--one': one(int(argv[1]), MSTEP[int(argv[1])], argv[2], steps(int(argv[1])), argv[3]); return 0
    if argv and argv[0] == '--ctl': ctl_one(int(argv[1]), argv[2]); return 0
    if argv and argv[0] == '--fit':
        N = int(argv[1]); M = MSTEP[N]; fit_save(N, argv[2]); one(N, M, argv[2], [0], argv[3]); return 0
    if argv and argv[0] == '--tools':
        part = argv[1] if len(argv) > 1 else 'all'; rows = []
        if part in ('synthetic', 'all'): rows += [r[1] for r in tool_synthetic()]
        if part in ('gates', 'all', 'e2e'): rows += [r[1] for r in tool_gates(e2e=(part == 'e2e'))]
        if part in ('dist', 'all'): rows += tool_dist()
        if part in ('fit', 'all'): rows += tool_fit_all()
        if part == 'ctl': rows += tool_ctl()
        print('道具の行：%d 行中 %d 行 通る' % (len(rows), sum(rows))); return 0 if all(rows) else 1
    d24 = None
    if '--g24' in argv: i = argv.index('--g24'); d24 = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    if argv and argv[0] == '--open':
        save = None
        if '--save' in argv: i = argv.index('--save'); save = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
        print('\n'.join(mode_open(argv[1], argv[2:5], save, d24))); return 0
    if len(argv) == 3: ok, lines = mode_default(argv, d24); print('\n'.join(lines)); return 0
    print(__doc__); return 2


if __name__ == '__main__': sys.exit(main(sys.argv[1:]))
