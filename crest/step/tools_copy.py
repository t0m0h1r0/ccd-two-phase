"""Make the published copies from the working scripts, or compare them: tools_copy.py SRC [SRC ...] [--check]. SRC = a directory, or one file.
Only the lines that name a local directory are replaced (a flat directory needs none of them); every other line is copied as it is. MANIFEST.json keeps, per file, the SHA-256 of the script the runs use, of the copy, and the numbers of the replaced lines."""
import sys, os, re, json, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); sha = lambda s: hashlib.sha256(s.encode()).hexdigest()
FILES = "a14 a4 ba curve cut dsolve fastA fastB fastpy patch_sparse r2move r2space r2step r3fast r3g r3o2 r3r_d r3t ref_c saddle_lu t4 theta".split(); SETUPS = "flow a03 a03r ta".split()
INS = re.compile(r'sys\.path\.insert\(0, ?"/[^"]*"\)'); RUN = re.compile(r'"/[^"]*/r3t\.py"'); LOCAL = re.compile(r'["\']/[a-z]+/'); PKL = re.compile(r'"/[^"]*/G\.pkl"'); PRE = re.compile(r'sys\.path\[:0\] = \[[^\]]*"/[^\]]*\]')
def publish(s):
    """-> text without local directories, numbers of the changed lines."""
    out, n = [], []
    for i, l in enumerate(s.split("\n"), 1):
        q = PRE.sub("pass", RUN.sub('os.path.join(os.path.dirname(os.path.abspath(__file__)), "r3t.py")', INS.sub("pass", PKL.sub('"G.pkl"', l))))
        if "os.path.join(os.path.dirname" in q and q != l: q = q.replace("import runpy;", "import runpy, os;")
        out.append(q); q != l and n.append(i)
    return "\n".join(out), n
def main(a):
    chk = "--check" in a; dirs = [d for d in a if d != "--check"]; man, bad = {}, []
    for name in FILES + SETUPS:
        p = [d for d in dirs if os.path.basename(d) == name + ".py"] or [os.path.join(d, name + ".py") for d in dirs if os.path.exists(os.path.join(d, name + ".py"))]; assert len(p) == 1, (name, len(p)); s = open(p[0]).read(); t, n = publish(s); dst = os.path.join(HERE, "setups" if name in SETUPS else "", name + ".py"); man[os.path.relpath(dst, HERE)] = dict(sha256_used=sha(s), sha256_copy=sha(t), changed_lines=n); assert not LOCAL.search(t), name
        if chk: open(dst).read() == t or bad.append(name)
        else: open(dst, "w").write(t)
    m = os.path.join(HERE, "MANIFEST.json")
    if chk: json.load(open(m)) == man or bad.append("MANIFEST.json")
    else: json.dump(man, open(m, "w"), indent=1, sort_keys=True); open(m, "a").write("\n")
    print("different:" if bad else "all the same", bad or len(man)); return bool(bad)
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
