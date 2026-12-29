"""突き合わせの全部を順に流す：python3 -I <この file の絶対の道> [段 …]。段は junbi tsukuru a b kuraberu（書かなければ全部）。台帳の run に包んで呼ぶ。numpy が要る。
作った入力と偽の門だけ。通信はしない。書く場所は、この worktree の results/980_g7d2_awase2（git は無視する）だけ。全部を流す時に、そこがもう在れば止まる（消さない）。子は 1 つずつ、上限 4 GB、数値計算は 1 スレッド。"""
import os, resource, subprocess, sys, time

ME = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(ME + "/../../..")
W = REPO + "/results/980_g7d2_awase2"
A, B, A1 = "b4f7e1e65b65ec5ca7ab9bf6a924d822538df306", "da29840ceb2846487a37934b4fe5b717e00ccadc", "791bedceef2a6ce7de33dc721487521ea79ec13e"
DAN = ("junbi", "tsukuru", "a", "b", "kuraberu")
git = lambda *a: subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, check=True).stdout.strip()


def kagiri():
    kata = resource.getrlimit(resource.RLIMIT_AS)[1]
    g = 4 * 2 ** 30 if kata == resource.RLIM_INFINITY else min(4 * 2 ** 30, kata)      # 外（台帳）の上限のほうが小さければ、それに従う
    resource.setrlimit(resource.RLIMIT_AS, (g, g))


def junbi():
    """2 本の台本を commit から取り出す（ほかの worktree は読まない）"""
    for d, c, p in (("a", A, ["design/checks/980_g7d2_yomi_a", "tools/ops", "crest/step"]), ("a", A1, ["design/checks/980_g7_yomi_a"]), ("b", B, ["design/checks/980_g7d2_yomi_b", "tools/ops", "crest/step"])):
        os.makedirs(f"{W}/{d}", exist_ok=True)
        subprocess.run(["git", "-C", REPO, "archive", "-o", W + "/x.tar", c, *p], check=True)
        subprocess.run(["tar", "-xf", W + "/x.tar", "-C", f"{W}/{d}"], check=True)
        os.remove(W + "/x.tar")


def main():
    dan = sys.argv[1:] or list(DAN)
    if set(dan) - set(DAN):
        raise SystemExit("段は " + " ".join(DAN))
    if "junbi" in dan and os.path.exists(W):
        raise SystemExit("書く場所がもう在る（消さない）：" + W)
    if git("status", "--porcelain", "--", "design/checks/980_g7d2_awase2"):
        raise SystemExit("この突き合わせの台本に、commit していない差が在る")
    os.makedirs(W + "/tmp", exist_ok=True)
    print("突き合わせの版", git("rev-parse", "HEAD"), "／a", A[:8], "／b", B[:8], "／段 1 の a", A1[:8], flush=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", TMPDIR=W + "/tmp", GIT_DIR=git("rev-parse", "--absolute-git-dir"))
    py = [sys.executable, "-I", "-B"]
    mei = dict(tsukuru=[ME + "/tsukuru_awase.py", W], a=[ME + "/nagasu.py", "a", W], b=[ME + "/nagasu.py", "b", W], kuraberu=[ME + "/kuraberu.py", W, W + "/awase.json"])
    r = 0
    for d in dan:
        t = time.time()
        if d == "junbi":
            junbi()
        else:
            r = subprocess.run(py + mei[d], env=env, preexec_fn=kagiri).returncode
        print(f"== {d}：{time.time() - t:.0f} 秒、終わりの数 {r}、子の最大のメモリ {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 2 ** 20:.2f} GB", flush=True)
        if r:
            break
    sys.exit(r)


main()
