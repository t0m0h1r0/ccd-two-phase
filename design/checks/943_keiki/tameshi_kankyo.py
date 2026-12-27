"""小さい試しの環境：基の問題（theoremA）でも、ほかの走りでもない、試しだけの設定（格子 16・節点 12・密度比 10・刻み .01）。停止の線も試しだけの緩い値（CQ = 1。既定の .01 では、この粗い格子の Θ が 6 回で線に届かず、走りの台本が自分で止まった）。"""
import os
ENV = dict(N="16", NC="12", M="2", RHO="10", RV="1", CASE="tgs", WT="mass", PAD="1", NGQ="6", NGCT="12", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", NTH="768", SHIFT="0", CQ="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
CLEAN = "DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG CASE3 PLACE UPRIME CTRL CREST_STEP CREST_STOP DIAG BLK PYTHONPATH".split()
def environ(): return {**{k: v for k, v in os.environ.items() if k not in CLEAN}, **ENV}
def toy(steps_run=None):
    """試しの走りの台本の字：ts.py の設定の字だけを替えた物。steps_run を渡すと、その歩で終える"""
    import terashi; s = terashi.read(os.path.join(terashi.STOP, "ts.py")); q = [("R = .26; TE = .075; M = {24: 24, 36: 54, 48: 96, 60: 150}[N]; CTR = np.array([.5473, .5119]) + SH/N", "R = .3; TE = .02; M = D.M; CTR = np.array([.52, .49]) + SH/N"), ("T3.NTH == 64*NC and T3.NGQ == 12 and D.r == float(os.environ['RHO']) in (1., 100., 1000.)", "D.r == 10."), (" and abs(TAU*N*N - 1.8) < 1e-12", "")] + ([("for k in range(M):\n    stop.LOG.clear()", f"for k in range({steps_run}):\n    stop.LOG.clear()")] if steps_run else [])
    for a, b in q: assert s.count(a) == 1, a; s = s.replace(a, b)
    return s
FILES = ("keiki.py", "utsushi.py", "hat.py", "terashi.py", "run_keiki.py", "run_gate.py", "ts_gate_a.py", "hitotsu.py")
def nise(dst, changes):
    """この置き場の写しを dst に作り、changes = [(ファイル, 前, 後)] を入れる（1 所ずつ在る事を確かめる）"""
    import shutil, terashi; os.makedirs(dst); [shutil.copy(os.path.join(terashi.HERE, f), dst) for f in FILES]; root = os.path.relpath(terashi.STEP, dst).split(os.sep)
    for f, a, b in [(f, 'os.path.join(HERE, "..", "..", "..", "crest", "step")', f"os.path.join(HERE, *{root!r})") for f in ("terashi.py", "run_keiki.py", "run_gate.py")] + list(changes):
        s = open(f"{dst}/{f}").read(); assert s.count(a) == 1, (f, a, s.count(a)); open(f"{dst}/{f}", "w").write(s.replace(a, b))
