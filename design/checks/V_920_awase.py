"""V_920_awase: 粘性の跳びの組の空間の精度の読みの台本 2 本（kspace1 381b5e2a・kspace2 e50c963d）を、作り物と当てはめた場だけで突き合わせる。
実の走りの記録は読まない。使い方：python -I V_920_awase.py WORK PART [N] NAME（WORK は下の準備で作った場所、NAME は台帳の名）。
PART = judge | gate | open | real KINK256 | fit N | e2e | cmp"""
import sys, os, json, math, shutil, copy, subprocess, io, contextlib, importlib.util
W = sys.argv[1]; FAKE = W + '/fake'; PART = sys.argv[2]; OUT = W + '/out'; os.makedirs(OUT, exist_ok=True)
os.environ.update(HOME=W + '/home', GIT_CONFIG_NOSYSTEM='1', GIT_CONFIG_GLOBAL='/dev/null', GIT_ALLOW_PROTOCOL='file',
                  KS2_PATH=':'.join(FAKE + p for p in ('/crest/step', '/crest/step/setups', '/crest/step/setups/stop_tau_h4', '/kink')))
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
K1 = load('k1', FAKE + '/design/checks/842_kspace1.py'); K2 = load('k2', FAKE + '/design/checks/842_kspace2/ks2.py')
TE = .075; MS = {24: 24, 36: 54, 48: 96, 60: 150}; ALL = (24, 36, 48, 60); GR = (36, 48, 60)
def rundir(N): return W + '/runs/n%d' % N
REG = {'int': 'inner', 'near': 'near', 'all': 'whole'}; PH = {'L': 'L', 'H': 'H', 'LH': 'all'}; NM = {'l2': 'l2', 'linf': 'max'}
def jdump(o, f): json.dump(o, open(OUT + '/' + f, 'w'), default=float)
def jload(f): return json.load(open(OUT + '/' + f))

# ---------- 当てはめた場（走りでない）：t = jT/3、厳密な円の上の曲線 ----------
def fit(N):
    os.makedirs(rundir(N), exist_ok=True)
    for j in (1, 2, 3):
        c, y = K1.fit_state(N, j*TE/3); k = MS[N]*j//3
        K1.np.savez(rundir(N) + '/s_%03d.npz' % k, c1=c, y1=y)
        if j == 1: K1.np.savez(rundir(N) + '/s_000.npz', c1=c, y1=y)      # 門が在る事を見るだけの写し
    print('fit', N, 'ok')
def v1(N): return jload('e2e_1.json')['reads'][str(N)]
def v2(N): return jload('e2e_2.json')['reads'][str(N)]
def pair(cols, d, N, tag):
    worst = (0, ''); over = 0; cnt = 0; npd = 0
    for j in (1, 2, 3):
        for key, c in cols[j-1].items():
            r, p = key.split('|'); e = d[str(j)][PH[p]][REG[r]]; npd += c['n'] != e['n']
            for n1, n2 in NM.items():
                rel = abs(c[n1] - e[n2])/abs(c[n1]); cnt += 1; over += rel > 1e-9
                if rel > 1e-9: print('     超え %s N=%d T%d %s %s 相対差 %.2e 値 %.3e' % (tag, N, j, key, n1, rel, c[n1]))
                if rel > worst[0]: worst = (rel, 'T%d %s %s' % (j, key, n1))
    print('%s N=%d 値 %d 個、相対差の最大 %.2e（%s）、1e-9 超え %d、点の数の違う領域 %d' % (tag, N, cnt, worst[0], worst[1], over, npd))
def cmp():
    a = jload('e2e_1.json'); b = jload('e2e_2.json')
    for N in ALL:
        pair([t['cols'] for t in a['reads'][str(N)]['times']], b['reads'][str(N)], N, '読み（同じ状態）')
        pair(a['control_cols'][str(N)], b['control'][str(N)], N, '対照（各自の当てはめ）')

# ---------- 語の突き合わせ（同じ数を 2 本へ） ----------
def mk(p=4.0):
    c1 = {N: [{'%s|%s' % (r, ph): dict(l2=N**-p, linf=2*N**-p, n=1, sumw=1.) for r in REG for ph in PH} for _ in range(3)] for N in ALL}
    return c1
def to2(c1, Ns=GR):
    return {N: {str(j+1): dict({PH[ph]: {REG[r]: dict(l2=c1[N][j]['%s|%s' % (r, ph)]['l2'], max=c1[N][j]['%s|%s' % (r, ph)]['linf'], n=c1[N][j]['%s|%s' % (r, ph)]['n'], ws=1.) for r in REG} for ph in PH}, H_split={}) for j in range(3)} for N in Ns}
def both(c1):
    try:
        w = K1.words({N: c1[N] for N in GR}, c1[24]); a = (w['m1']['word'], w['m2']['word']); fa = {('M1' if m == 'm1' else 'M2'): len(w[m]['fail']) for m in ('m1', 'm2')}
    except ValueError as ex: a = ('読めない', '読めない'); fa = str(ex)
    lines, b = K2.read_V(to2(c1)); fb = None
    if b[0] != '読めない': t = K2.table(to2(c1)); fb = {m: len(t[m]['bad']) for m in t}
    return a, b, fa, fb, lines
def judge():
    cases = []
    def c(name, f, p=4.0):
        x = mk(p); f(x); cases.append((name, x))
    n = lambda x: None
    for p in (4.0, 3.7, 2.0, 1.7): c('h^%s' % p, n, p)
    def mul(N, j, key, nm, f): return lambda x: x[N][j][key].__setitem__(nm, x[N][j][key][nm]*f)
    def st(N, j, key, nm, v): return lambda x: x[N][j][key].__setitem__(nm, v)
    c('(M1) の 1 欄だけ悪い', mul(48, 0, 'int|H', 'linf', 1.2)); c('(M2) の 1 欄だけ悪い', mul(48, 1, 'all|LH', 'l2', 4.)); c('両方悪い', lambda x: (mul(48, 0, 'int|L', 'l2', 4.)(x), mul(48, 2, 'near|H', 'linf', 4.)(x)))
    c('(M1) の傾き 2 だけ悪い（60）', mul(60, 2, 'int|L', 'linf', 3.))
    for line, key in ((3.8, 'int|L'), (1.8, 'near|L')):
        for d in (1e-9, -1e-9):
            c('線 %.1f %+.0e' % (line, d), n, line + d)
    c('p = 3.8 ちょうど', n, 3.8); c('p = 1.8 ちょうど', n, 1.8)
    for nm, v in (('0', 0.), ('NaN', float('nan')), ('inf', float('inf')), ('負', -1.)):
        c('欄 int|H が %s（48）' % nm, st(48, 1, 'int|H', 'l2', v)); c('欄の外 int|LH が %s（48）' % nm, st(48, 1, 'int|LH', 'l2', v)); c('格子 60 の near|L が %s' % nm, st(60, 2, 'near|L', 'linf', v))
    c('格子 24 の欄が 0（記録だけ）', st(24, 0, 'int|H', 'l2', 0.)); c('格子 24 の傾きが線未満', mul(24, 0, 'int|H', 'linf', .2))
    diff = 0
    for name, x in cases:
        a, b, fa, fb, lines = both(x); same = a == tuple(b) and (fb is None or fa == fb)
        diff += not same; print(('合う ' if same else '違う ') + name, '| 1:', a, fa if isinstance(fa, dict) else '', '| 2:', tuple(b), fb or '')
    print('語の場合 %d、違い %d' % (len(cases), diff))
    # 点の無い領域（1 人目は norms で、2 人目は unreadable_V で）
    np = K1.np; e = np.zeros(3) + 1.
    try: K1.norms(e, e, np.zeros(3, bool), 'x'); a = '通る'
    except ValueError: a = '読めない'
    x = to2(mk()); x[48]['1']['L']['inner'] = K2.norms(e, e, np.zeros(3, bool)); b = K2.read_V(x)[1][0]; print('点の無い領域 | 1:', a, '| 2:', b)
    # 傾きが線未満の欄が 13 個以上の時の名指し
    x = mk(1.0); w = K1.words({N: x[N] for N in GR}); lines, _ = K2.read_V(to2(x))
    print('h^1.0：(M2) の線未満', len(w['m2']['fail']), '個。2 人目の名指しの数', lines[1].split('名指し：')[1].split('）。低い方')[0].count('傾き'))
    a = set(K1.FIXED_WORDS); b = set(K2.WORDS); print('必ず書く字 同じ:', a == b, len(a), len(b))
    print('表の版・組・番号 同じ:', K1.TABLE_VERSION == K2.TABLE_VERSION, K1.GROUP == K2.OPEN_GROUP, K1.SAME_ID == K2.SAME_ID)

# ---------- 門 ----------
X0 = [.5473, .5119]
def base(N):
    M = MS[N]; NC = 2*N//3
    head = dict(N=N, Nc=NC, M=M, r=1000., mmu=100., theta=1., NTH=256*NC, CASE='tgs', WT='mass', WL=None, SGM=.1, R=.26, center=X0, shift=0., T=TE, tau=TE/M)
    lines = dict(lines=dict(curve=1., solve=1., theta=1., map=1.), CQ=.01)
    recs = [dict(rec=dict(k=k, stop=dict(curve=.5, solve=.5, theta=.5, map=.5, solve_it=7), bad_w=0, ratio=[2.5, 3.0], W_kappa=.5)) for k in range(1, M+1)]
    log = [dict(head=head), dict(rec=dict(k=0)), lines] + recs + [dict(done=True)]
    g = [dict(k=k, grad=.5, grad_y0=.5, W_kappa=.5, ratio=[2.5, 3.0], eta=0., m=0., qend=0., kappa=[0., 0.], s=0., st=0., area=0., omega=[0., 0.], gap=[0., 0.]) for k in range(1, M+1)]
    return log, g
def write(d, log, g, N, states):
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    open(d + '/log', 'w').write(''.join(json.dumps(r) + '\n' for r in log))
    if g is not None: open(d + '/gate.jsonl', 'w').write(''.join(json.dumps(r) + '\n' for r in g))
    for k in sorted({0, MS[N]//3, 2*MS[N]//3, MS[N]}):
        src = rundir(N) + '/s_%03d.npz' % k
        if states and os.path.exists(src): shutil.copy(src, d)
        else: K1.np.savez(d + '/s_%03d.npz' % k, c1=K1.np.zeros(3), y1=K1.np.zeros(3))
def gate():
    N = 36; h4 = (1/N)**4; rec = lambda L, k: L[2+k]['rec']
    muts = [('元', None)]
    def m(name, f): muts.append((name, f))
    m('最後の行が done でない（後ろに別の行）', lambda L, g: L.append(dict(note=1)))
    m('done が偽', lambda L, g: L[-1].__setitem__('done', False)); m('stopped の行', lambda L, g: L.insert(-1, dict(stopped=3)))
    m('歩の欠け', lambda L, g: L.pop(5)); m('歩の重複', lambda L, g: L.insert(5, copy.deepcopy(L[5])))
    for v, nm in ((1.0, '線ちょうど'), (1+1e-12, '線の 1+1e-12 倍'), (float('nan'), 'NaN')): m('stop ' + nm, lambda L, g, v=v: rec(L, 3)['stop'].__setitem__('solve', v))
    m('stop の鍵が 1 歩だけ欠け（map）', lambda L, g: rec(L, 3)['stop'].pop('map')); m('stop に線の無い鍵', lambda L, g: rec(L, 3)['stop'].__setitem__('extra', .1))
    m('lines の行が無い', lambda L, g: L.pop(2)); m('CQ .02', lambda L, g: L[2].__setitem__('CQ', .02))
    m('bad_w 1', lambda L, g: rec(L, 3).__setitem__('bad_w', 1))
    for w in ('log', 'gate'):
        get = (lambda L, g: rec(L, 3)) if w == 'log' else (lambda L, g: g[2])
        m('比の外 ' + w, lambda L, g, get=get: get(L, g).__setitem__('ratio', [2.3, 3.0])); m('比 NaN ' + w, lambda L, g, get=get: get(L, g).__setitem__('ratio', [float('nan'), 3.0]))
        m('W_kappa 1 ' + w, lambda L, g, get=get: get(L, g).__setitem__('W_kappa', 1.0)); m('W_kappa NaN ' + w, lambda L, g, get=get: get(L, g).__setitem__('W_kappa', float('nan')))
    for k in ('grad', 'grad_y0'):
        m(k + ' = 1', lambda L, g, k=k: g[2].__setitem__(k, 1.0)); m(k + ' NaN（3 歩目）', lambda L, g, k=k: g[2].__setitem__(k, float('nan'))); m(k + ' の鍵が無い', lambda L, g, k=k: g[2].pop(k))
    m('R 超え（eta）', lambda L, g: g[2].__setitem__('eta', 1.0)); m('eta NaN', lambda L, g: g[2].__setitem__('eta', float('nan')))
    m('m が NaN', lambda L, g: g[2].__setitem__('m', float('nan')))
    m('area が負で大きさ R を超える', lambda L, g: g[2].__setitem__('area', -h4))
    m('gate.jsonl の歩が足りない', lambda L, g: g.pop()); m('gate.jsonl に同じ歩が 2 行', lambda L, g: g.append(copy.deepcopy(g[-1])))
    m('NTH 128 Nc', lambda L, g: L[0]['head'].__setitem__('NTH', 128*24))
    for k, v in (('N', 48), ('Nc', 32), ('M', 96), ('r', 100.), ('mmu', 10.), ('shift', .5), ('center', [.5, .5]), ('T', .1), ('tau', .001), ('CASE', 'x'), ('SGM', .2), ('WT', 'x'), ('R', .25)):
        m('head の %s' % k, lambda L, g, k=k, v=v: L[0]['head'].__setitem__(k, v))
    d = W + '/gatecase'
    def two(dd, N):
        a = K1.gate(dd, N)
        try: b = K2.check_run(dd, N)[0]
        except Exception as ex: b = ['例外 ' + type(ex).__name__]
        return a['ok'], not b, a['why'], b
    nd = 0
    for name, f in muts:
        L, g = base(N)
        if f: f(L, g)
        write(d, L, g, N, False); a, b, wa, wb = two(d, N); nd += a != b
        print(('合う ' if a == b else '違う ') + name, '| 1:', '通る' if a else '外れ', '| 2:', '通る' if b else '外れ', '' if a == b else '| %s / %s' % (wa[:2], wb[:2]))
    for name, f in (('gate.jsonl が無い', None), ('状態が無い', 's'), ('状態に NaN', 'n'), ('s_000 だけ無い', 's0'), ('log の行が壊れている', 'b')):
        L, g = base(N); write(d, L, None if f is None else g, N, False)
        if f == 's': os.remove(d + '/s_018.npz')
        if f == 's0': os.remove(d + '/s_000.npz')
        if f == 'n': K1.np.savez(d + '/s_018.npz', c1=K1.np.zeros(3)*float('nan'), y1=K1.np.zeros(3))
        if f == 'b': open(d + '/log', 'a').write('{broken\n')
        try: a, b, wa, wb = two(d, N)
        except Exception as ex: print('違う', name, '1 人目が例外', type(ex).__name__, '| 2:', K2.check_run(d, N)[0][:1]); nd += 1; continue
        nd += a != b; print(('合う ' if a == b else '違う ') + name, '| 1:', '通る' if a else '外れ', '| 2:', '通る' if b else '外れ')
    print('門の場合 %d、違い %d' % (len(muts) + 5, nd))

# ---------- 開く口（偽の main）。読みの子の処理は、read1/read2 で作った当てはめた場の値に差し替える ----------
def g(*a): return subprocess.run(['git', '-C', FAKE, *a], check=True, capture_output=True, text=True).stdout.strip()
def now(text):
    os.makedirs(FAKE + '/docs', exist_ok=True); open(FAKE + '/docs/now.md', 'w').write(text); g('add', 'docs/now.md')
    g('-c', 'user.name=t', '-c', 'user.email=t@invalid', 'commit', '-qm', 'x', '--allow-empty'); g('push', '-q', 'origin', 'HEAD:main')
def opening():
    url = g('remote', 'get-url', 'origin'); assert url == W + '/bare.git', url
    r = subprocess.run(['git', 'ls-remote', 'https://example.invalid/x.git'], capture_output=True, text=True); assert r.returncode and 'not allowed' in r.stderr, r.stderr
    print('偽の元:', 'WORK/bare.git ／ https は', r.stderr.strip().splitlines()[-1])
    runs = fake_runs()
    calls = []
    def spawn1(r, N): calls.append(N); raise RuntimeError('差し替え')
    def fit1(N): calls.append(('ctl', N)); raise RuntimeError('差し替え')
    def meas2(N, d, tmp): calls.append(N); raise RuntimeError('差し替え')
    def ctl2(N, tmp): calls.append(('ctl', N)); raise RuntimeError('差し替え')
    K2.measure_grid = meas2
    V = K2.TABLE_VERSION; G = K2.OPEN_GROUP
    cases = [('行が無い', '## 未開封の値\n| 組 |\n'), ('別の版', '## 未開封の値\n許す：%s %s\n' % ('0'*40, G)), ('短い版', '## 未開封の値\n許す：%s %s\n' % (V[:8], G)),
             ('別の組', '## 未開封の値\n許す：%s 粘性の跳び（256 点）\n' % V), ('節の外', '## 別\n許す：%s %s\n' % (V, G)), ('行の後ろに字', '## 未開封の値\n許す：%s %s（済）\n' % (V, G)),
             ('許しの行が在る', '## 未開封の値\n- 許す：%s %s\n' % (V, G))]
    def run2(idn, rr):
        try: return K2.mode_open(idn, [rr[N] for N in GR], d24=rr[24], controlfn=ctl2)
        except Exception as ex: return ['例外 ' + type(ex).__name__]
    for name, text in cases:
        now(text); calls.clear(); buf = []
        res = K1.run_all(dict(runs), K1.SAME_ID, out=buf.append, spawn_fn=spawn1, fit_fn=fit1); c1 = list(calls); calls.clear()
        out2 = run2(K2.SAME_ID, runs); c2 = list(calls)
        print('%s | 1: 呼び出し %s %s | 2: 呼び出し %s %s' % (name, c1[:2], str(res.get('word'))[:30], c2[:2], out2[0][:30]))
    # 本物の口（差し替え無し）でも、行が無ければ開かない
    now(cases[0][1])
    for label, cmd in cli(runs, ['--open', K1.SAME_ID]):
        r = subprocess.run(cmd, capture_output=True, text=True)
        hit = [l for l in r.stdout.splitlines() if l.startswith(('開かない', '開いた', '(M1)', '対照 ', '(M2)'))]
        print('本物の口 %s 行が無い：終了 %d、該当の行 %s %s' % (label, r.returncode, [h[:60] for h in hit[:3]], r.stderr[-300:]))
    now(cases[-1][1])
    for name, idn, rr in (('番号違い', '8089672120', dict(runs)), ('格子 60 が無い', K1.SAME_ID, {**runs, 60: W + '/nothing'})):
        calls.clear(); K1.run_all(rr, idn, out=lambda s: None, spawn_fn=spawn1, fit_fn=fit1); c1 = list(calls); calls.clear(); out2 = run2(idn, rr)
        print('%s（許しは在る） | 1: 呼び出し %s | 2: 呼び出し %s %s' % (name, c1, calls, out2[0][:30]))
    # 対照が落ちたら、走りの読みは 0 回か
    calls.clear(); res = K1.run_all(dict(runs), K1.SAME_ID, out=lambda s: None, spawn_fn=spawn1, fit_fn=fit1); c1 = list(calls); calls.clear(); out2 = run2(K2.SAME_ID, runs)
    print('対照が落ちる | 1: 呼び出し %s opened=%s | 2: 呼び出し %s %s' % (c1, res.get('opened'), calls, out2[0][:40]))

def fake_runs():
    runs = {}
    for N in ALL:
        L, gg = base(N); runs[N] = W + '/open%d' % N; write(runs[N], L, gg, N, True)
    return runs
def cli(runs, head):
    py = [sys.executable, '-I', '-B']
    return [('1', py + [FAKE + '/design/checks/842_kspace1.py', *head, runs[36], runs[48], runs[60], runs[24]]),
            ('2', py + [FAKE + '/design/checks/842_kspace2/ks2.py', *head, runs[36], runs[48], runs[60], '--g24', runs[24]])]

# ---------- 端から端：2 本の --open の本物の道（差し替え無し。状態は当てはめた場、許しは偽の main） ----------
def e2e():
    assert g('remote', 'get-url', 'origin') == W + '/bare.git'
    now('## 未開封の値\n- 許す：%s %s\n' % (K2.TABLE_VERSION, K2.OPEN_GROUP))
    runs = fake_runs(); buf = []
    res = K1.run_all(dict(runs), K1.SAME_ID, out=buf.append)
    open(OUT + '/open1.txt', 'w').write('\n'.join(buf))
    print('1: opened', res.get('opened'), '語', res.get('word'), {k: v['word'] for k, v in res.get('words', {}).items()})
    if res.get('words'): jdump(dict(reads=res['reads'], control_cols=res['control_cols']), 'e2e_1.json')
    else: print(buf[-5:])
    C = {}; R = {}; mg = K2.measure_grid
    def ctl(N, tmp): C[N] = K2.control_grid(N, tmp); return C[N]
    def meas(N, d, tmp): R[N] = mg(N, d, tmp); return R[N]
    K2.measure_grid = meas
    out2 = K2.mode_open(K2.SAME_ID, [runs[N] for N in GR], d24=runs[24], controlfn=ctl)
    open(OUT + '/open2.txt', 'w').write('\n'.join(out2)); print('2:', [l for l in out2 if l.startswith(('開', '(M1)', '各 process'))])
    if len(R) == 4: jdump(dict(reads=R, control=C), 'e2e_2.json')
    a = buf; b = out2
    print('出力の行 1: 対照の欄 %d／走りの欄 %d／重い相の分け %d' % (sum(l.startswith('   対照 ') for l in a), sum(l.startswith('      ') for l in a), sum(l.startswith('記録 N=') for l in a)))
    print('出力の行 2: 対照の欄 %d／記録 p(24→36) %d／重い相の分け %d' % (sum(l.startswith('対照 M') and '｜' in l and 'p(' not in l for l in b), sum('記録 p(24→36)' in l for l in b), sum(l.startswith('H/') for l in b)))
    for tag, t in (('1', a), ('2', b)):
        for pre in ('(M1)', '(M2)'):
            for l in [x for x in t if x.startswith(pre)][:1]: print(tag, l[:260])

# ---------- 実の記録：鍵の名と、値を出さない口（--open は使わない） ----------
def real(root):
    d = {24: root + '/kk24', 36: root + '/kk36', 48: root + '/kk48_96', 60: W + '/no-run-60'}
    for N in (24, 36, 48):
        names = {}
        def add(k, v): names.setdefault(k, set()).update(v)
        for ln in open(d[N] + '/log'):
            r = json.loads(ln); add('log の行', r)
            for k in ('head', 'lines', 'rec'):
                if isinstance(r.get(k), dict): add(k, r[k])
            if isinstance(r.get('rec'), dict) and isinstance(r['rec'].get('stop'), dict): add('stop', r['rec']['stop'])
        if os.path.isfile(d[N] + '/gate.jsonl'):
            for ln in open(d[N] + '/gate.jsonl'): add('gate.jsonl', json.loads(ln))
        print('格子', N, '鍵の名', {k: sorted(v) for k, v in names.items()})
        print('   1 人目が要る gate の鍵で無い物', sorted(set(K1.GATE_KEYS) - names.get('gate.jsonl', set())), '／rec の鍵で無い物', sorted(set(K1.REC_KEYS) - names.get('rec', set())))
    for label, cmd in cli(d, []):
        r = subprocess.run(cmd, capture_output=True, text=True)
        print('--- 実の記録・値を出さない口', label, '終了', r.returncode); print(r.stdout.replace(root, 'RUNS').replace(W, 'WORK')); print(r.stderr[-600:].replace(root, 'RUNS'))

if PART == 'fit': fit(int(sys.argv[3]))
elif PART == 'real': real(sys.argv[3])
else: dict(cmp=cmp, judge=judge, gate=gate, open=opening, e2e=e2e)[PART]()
