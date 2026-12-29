"""yomi.han_sha256（名と SHA-256）が、Y の run980.py が頭に書く物と同じかを照らす。走りは流さず、import だけ。
  bash han_terasu.sh 空の置き場"""
import hashlib, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
tree = os.path.abspath(sys.argv[1])
sys.path.insert(0, HERE)
import yomi

sys.path.insert(0, tree + "/design/checks/980_dai")
import run980

src = open(run980.__file__).read()
expr = re.search(r"\n +files = (\{.*\})\n", src).group(1)      # Y の式そのまま
ns = dict(vars(run980), sha=lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest())
got = eval(expr, ns)
want = yomi.han_sha256(yomi.REPO)
diff = {k: (got.get(k), want.get(k)) for k in set(got) | set(want) if got.get(k) != want.get(k)}
print("run980 の files", len(got), "yomi", len(want), "違い", len(diff), diff or "")
sys.exit(1 if diff else 0)
