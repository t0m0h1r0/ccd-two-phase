"""#685: listings for the label closure (B's closure.py, fe5373d0..., part 2): the boxes of 685_tie_box.py on theta in [0.015, pi/4] with the selection widened by HE
(every corner within HE of the line may count as inside or outside).  Same split rule as closure.run; written with the listing function of 685_tie_box.py, so the
checkers of the ordinary listings apply unchanged (cover and labels: with HE).   usage: python 685_closure_list.py <dir of 685_tie_box.py> r HR HE target out.txt.gz [procs]"""
import sys, math, json, importlib, hashlib, time
sys.path.insert(0, sys.argv[1]); M = importlib.import_module("685_tie_box"); r, HR, HE, tg = map(float, sys.argv[2:6]); out = sys.argv[6]; np_ = int(sys.argv[7]) if len(sys.argv) > 7 else 8
import multiprocessing as mp, resource
cap = int(4*2**30/np_) + 2**30; resource.setrlimit(resource.RLIMIT_AS, (cap, cap)); M.HR = HR; M.HE = HE; M.MEM = 4.
if __name__ == "__main__":
    a, b = .015, math.pi/4; n = max(math.ceil((b - a)/2/2e-4)//4, 1); h = (b - a)/2/n; J = [(a + (2*i + 1)*h, h, r, 5*h, 2*h) for i in range(n)]; done = []; lev = 0; t0 = time.time()
    with mp.Pool(np_) as p:
        while J and lev < 9:
            nx = []
            for x, o in p.imap(M.box, J, chunksize=1):
                v = math.inf if o is None else math.sqrt(o[1]*o[2])
                if v <= tg: done.append(("box",) + tuple(map(float, x)) + (v,) + tuple(map(float, o)))
                else: nx += [(x[0] + s*x[1]/2, x[1]/2, r, max(x[3]/2, min(x[3], 1.25e-3)), x[4]/2) for s in (-1, 1)]
            J = nx; lev += 1
    print("r %s +- %s HE %s target %s: boxes %d, left %d, cover %.12f of [0.015, pi/4], largest sqrt(AB) %.4f, %.0f s" % (r, HR, HE, tg, len(done), len(J), sum(2*x[2] for x in done)/(b - a), max(x[6] for x in done), time.time() - t0), flush=True); assert not J
    src = out + ".json"; json.dump(dict(r=r, HR=HR, HE=HE, target=tg, boxes=sorted(done, key=lambda x: x[1])), open(src, "w")); M.listing(src, out, np_); print("sha256", hashlib.sha256(open(out, "rb").read()).hexdigest(), flush=True)
