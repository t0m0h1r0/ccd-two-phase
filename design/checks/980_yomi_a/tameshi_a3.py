"""yomi_a2.py が、状態のファイルのどんな中身でも落ちないか（決め 43・44）。tameshi_a3.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES.md>
作った入力だけ。実の走りは読まない。門は呼ばない（read_run だけを呼ぶ）。走りを 4 つ作り、状態のファイルを 1 つだけ差し替えて読み、戻す。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import importlib.util, io, shutil, struct, zipfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def npy(v):
    b = io.BytesIO(); np.save(b, v, allow_pickle=True); return b.getvalue()


def zipped(members, how=zipfile.ZIP_STORED):
    b = io.BytesIO()
    with zipfile.ZipFile(b, "w", how) as z:
        for n, v in members: z.writestr(n, v)
    return b.getvalue()


def patch(raw, at_local, at_central, value):
    """zip の頭（局所と中央）の 2 字の欄を書き替える"""
    b = bytearray(raw)
    for mark, at in ((b"PK\x03\x04", at_local), (b"PK\x01\x02", at_central)):
        i = b.find(mark)
        while i >= 0: b[i + at:i + at + 2] = struct.pack("<H", value); i = b.find(mark, i + 4)
    return bytes(b)


def broken_deflate(key):
    raw = bytearray(zipped([(key + ".npy", npy(np.arange(64.0)))], zipfile.ZIP_DEFLATED)); i = 30 + len(key + ".npy"); raw[i:i + 8] = b"\xff" * 8
    return bytes(raw)


def huge(key):
    h = b"{'descr': '<c16', 'fortran_order': False, 'shape': (100000000000000,), }"; h += b" " * (117 - len(h)) + b"\n"
    return zipped([(key + ".npy", b"\x93NUMPY\x01\x00" + struct.pack("<H", len(h)) + h)])


def files(key):
    """状態のファイルの丸ごとの中身（名, 字）"""
    good = zipped([(key + ".npy", npy(np.zeros(16, complex)))])
    return [("空", b""), ("字の文", b"not a zip\n"), ("途中で切れた npz", good[:len(good) // 2]), ("裸の npy", npy(np.zeros(3))), ("pickle の先頭", b"\x80\x04K\x01."),
            ("npy でない中身", zipped([(key, b"abc")])), ("壊れた圧縮", broken_deflate(key)), ("知らない圧縮の番号", patch(good, 8, 10, 99)), ("暗号の印", patch(good, 6, 8, 1)),
            ("巨大な形の頭", huge(key)), ("壊れた npy の頭", zipped([(key + ".npy", b"\x93NUMPY\x01\x00\x04\x00{{{\n")])), ("配列の無い zip", zipped([]))]


def types(shape, real_ok):
    """型の違う配列（名, 値, 読みが通すはずか）"""
    n = shape
    return [("字", np.full(n, "x"), False), ("字の字の並び", np.full(n, b"x"), False), ("object", np.array([None] * int(np.prod(n)), dtype=object).reshape(n), False), ("真偽", np.zeros(n, bool), False),
            ("時刻", np.zeros(n, "datetime64[s]"), False), ("組の型", np.zeros(n, [("a", "f8")]), False), ("実数", np.zeros(n), real_ok)]


def main(tmp, kotei, table):
    os.makedirs(tmp)
    T = load_mod(f"{HERE}/tameshi_a2.py", "t2"); Y = load_mod(f"{HERE}/yomi_a2.py", "y2"); mk = T.Make(Y, kotei, table); ksha = T.sha(kotei)
    a, b3 = "MA_h_36_2", "S3_h_36_1"; base = {n: mk.base(n) for n in (a, b3)}
    roots = {k: f"{tmp}/{k}" for k in ("m", "lognan", "jotai", "s")}; mk.write(roots["m"], a, base[a]); mk.write(roots["s"], b3, base[b3])
    sp = dict(base[a], rows=lambda q: (q[9]["rec"]["E_step"].update(after=float("nan")), q)[1]); mk.write(roots["lognan"], a, sp); mk.write(roots["jotai"], a, base[a])

    def put(path, raw):
        os.remove(path)          # 先に消す（hard link の相手を替えない）
        with open(path, "wb") as h: h.write(raw)

    def get(path):
        with open(path, "rb") as h: return h.read()
    p = f"{roots['jotai']}/{a}/s_100.npz"
    with np.load(p) as z: q = {i: np.array(z[i]) for i in z.files}
    q["y1"] = q["y1"] * np.nan; buf = io.BytesIO(); np.savez(buf, **q); put(p, buf.getvalue())
    want = {("m", False): "INVALID", ("s", False): "INVALID", ("lognan", False): "FAIL", ("jotai", False): "INVALID",
            ("m", True): "OK", ("s", True): "OK", ("lognan", True): "FAIL", ("jotai", True): "FAIL"}
    results = []

    def case(label, fname, raw_of, passes, where=("m", "lognan", "jotai", "s")):
        for k in where:
            name = b3 if k == "s" else a; path = f"{roots[k]}/{name}/{fname}"; keep = get(path); put(path, raw_of(path)); err = ""
            ok_ = passes if not isinstance(passes, dict) else passes[k]
            try: r = Y.read_run(f"{roots[k]}/{name}", name, ksha)
            except BaseException as e: r, err = None, type(e).__name__
            put(path, keep)
            cond = r is not None and (ok_ is None or r["status"] == want[(k, ok_)]); results.append(cond)          # None：落ちない事だけを見る
            print(("OK " if cond else "NG ") + f"{label}（{k}）" + ("" if cond else " : " + (("例外 " + err) if err else str((r["status"], r["why"]))[:300])), flush=True)

    def member(key, value):
        def make(path):
            with np.load(path) as z: q = {i: np.array(z[i]) for i in z.files}
            q[key] = value; b = io.BytesIO(); np.savez(b, **q); return b.getvalue()
        return make
    nc = 24
    for fname, key, shape, real_ok in (("s_400.npz", "c1", nc, False), ("st_400.npz", "cm", nc, False), ("s_000.npz", "c1", nc, False), ("s_400.npz", "y1", 1, True), ("st_400.npz", "ym", 1, True)):
        for label, v, passes in types(shape, real_ok): case(f"{fname} の {key} が{label}", fname, member(key, v), passes)
    for label, v, passes in types(2, False)[:-1]: case(f"s_400.npz の cells が{label}", "s_400.npz", member("cells", v), passes)
    # 整数でない型の cells は、値に依らず型の違い（決め 46）。符号の在る・無い整数は通す
    for label, v in (("実数の合う値", np.zeros(2)), ("実数 32 の合う値", np.zeros(2, np.float32)), ("実数の半端", np.array([.5, 0])), ("実数の NaN", np.full(2, np.nan))):
        case(f"s_400.npz の cells が{label}", "s_400.npz", member("cells", v), False)
    case("s_000.npz の cells が実数の合う値", "s_000.npz", member("cells", np.zeros(2)), False)
    for label, v in (("整数 32 の合う値", np.zeros(2, np.int32)), ("符号の無い整数の合う値", np.zeros(2, np.uint8))):
        case(f"s_400.npz の cells が{label}", "s_400.npz", member("cells", v), {"m": True, "lognan": True, "jotai": True, "s": True})
    # NaN の実数の cells は、状態の NaN の行 2 より型の違いが先（決め 46）。note に両方を書く
    for k in ("m", "s"):
        path = f"{roots[k]}/{b3 if k == 's' else a}/s_400.npz"; keep = get(path); put(path, member("cells", np.full(2, np.nan))(path))
        r = Y.read_run(os.path.dirname(path), b3 if k == "s" else a, ksha); put(path, keep)
        cond = r["status"] == "INVALID" and "s_400.npz の cells" in r["why"] and "NaN" in r["why"]; results.append(cond)
        print(("OK " if cond else "NG ") + f"cells が実数の NaN の note（{k}）" + ("" if cond else " : " + r["why"][:300]), flush=True)
    # 複素の cells は型の違い（決め 45）
    for label, v in (("複素の 0", np.zeros(2, complex)), ("複素 64 の 0", np.zeros(2, np.complex64)), ("虚部の在る複素", np.array([1j, 0])), ("複素の NaN", np.full(2, complex(np.nan, 0)))):
        case(f"s_400.npz の cells が{label}", "s_400.npz", member("cells", v), False)
    case("s_000.npz の cells が複素の 0", "s_000.npz", member("cells", np.zeros(2, complex)), False)
    for fname, key in (("s_400.npz", "c1"), ("st_400.npz", "cm")):
        for label, raw in files(key): case(f"{fname} が{label}", fname, lambda path, raw=raw: raw, False)
    # 数の型で形も合うが、書き手と違いうる中身：語は決めないで、落ちない事だけを見る
    for fname, key, v in (("st_400.npz", "cm", np.zeros(nc, np.clongdouble)), ("s_400.npz", "c1", np.zeros(nc, np.complex64)), 
("s_400.npz", "y1", np.zeros(())), ("s_400.npz", "y1", np.zeros((2, 2, 2))), ("st_400.npz", "ym", np.full(3, 1e308))):
        case(f"{fname} の {key} が {v.dtype} {v.shape}（落ちない）", fname, member(key, v), None, ("m", "s"))
    print(f"{sum(results)}/{len(results)} 期待どおり")
    shutil.rmtree(tmp)
    return 0 if all(results) else 1


if __name__ == "__main__":
    if len(sys.argv) != 4: raise SystemExit("使い方：tameshi_a3.py <一時の場所> <kotei980.json> <表>")
    sys.exit(main(*[os.path.abspath(v) for v in sys.argv[1:]]))
