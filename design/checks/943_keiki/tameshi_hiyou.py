"""費用の測り（足しの紙 943_sen_z.md の道）。格子の始めの曲線（設定から make_c）の空間と作り物の列 y = E w だけ。保存した状態も記録も開かない。値は出さず、秒と最大メモリだけを出す。
  tameshi_hiyou.py 格子（24・36・48。子の process を起こす）"""
import json, os, resource, subprocess, sys, time
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
def child():
    import hitotsu; hitotsu.fix2()
    for p in (STEP, STOP): sys.path.insert(0, p)
    import fastA, r3t as T, t4, stop, numpy as np, yomi_z; from curve import evalz; D, RM = T.D, T.RM; M = D.M; R, TE, CTR = .26, .075, np.array([.5473, .5119]); tau = TE/M
    D.a = D.a_ = T.T3.a = t4.R0 = R; D.CTR = CTR; D.T = TE; D.TAU = tau; D.setup(); c = np.asarray(RM.make_c(D.NC, (CTR - .5)*D.N, D.N)); out = []
    for _ in range(2):
        q = {}; t = time.time()
        def lap(k):
            nonlocal t; u = time.time(); q[k] = u - t; t = u
        P = RM.space(c); T.SP.clear(); lap("space"); S = P["S"]; E = S.E.astype(np.int64)
        import hat; r = hat.kept(S); y = (E @ (np.arange(len(r)) % 7 - 3)).astype(float); t = time.time(); yomi_z.evaluate(S, y); lap("z")
        D.meas(P, y, tau, evalz(c, np.arange(0, len(c), 1/32))); lap("meas")
        D.STAGE["t"] = .5*tau; T.GR.clear(); T.gradm(P, y); lap("gradm"); D.leak(P, y, None, None, tau); lap("leak"); out.append(q)
    print(json.dumps(dict(N=D.N, M=M, ndof=int(S.ndof), threads_env=os.environ["OPENBLAS_NUM_THREADS"], rounds=out, cpu_secs=sum(os.times()[:2]), peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)))
if sys.argv[1] == "--child": child(); sys.exit()
import tameshi_kankyo as K
N = int(sys.argv[1]); env = {**K.environ(), **{k: "2" for k in ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")}, **dict(N=str(N), NC=str(2*N//3), M=str({24: 24, 36: 54, 48: 96}[N]), RHO="1e2", NGQ="12", NGCT="24", NTH=str(64*2*N//3), SHIFT="0")}; env.pop("CQ", None)
W = os.path.join(HERE, "_out", "hiyou"); os.makedirs(W, exist_ok=True)
p = subprocess.run([sys.executable, "-B", "-I", "-c", f"import sys, runpy; sys.dont_write_bytecode = True; sys.path[:0] = [{HERE!r}, {STEP!r}, {STOP!r}]; sys.argv = [{os.path.abspath(__file__)!r}, '--child']; runpy.run_path(sys.argv[0], run_name='__main__')"], cwd=W, env=env, capture_output=True, text=True, timeout=500, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (8*2**30,)*2))
print(p.stdout.strip() if p.returncode == 0 else p.stderr[-2000:].replace(HERE, ".")); sys.exit(p.returncode)
