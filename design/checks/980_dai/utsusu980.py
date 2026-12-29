"""試し専用：まだ空の欄（ten.V・hyou・hyou_han）を作り物で埋めた写しの木で、試しを流し直す。元の木の紙は替えない。
nagasu(FILE, T)：FILE の木に印が無ければ、T/ki に写し（980_dai と crest/step。別の git で、元の git の物は読むだけの置き場として見る）を作り、欄を埋めて commit し、同じ試しを写しの木から T/t へ流して、その符号で終わる。写しの木の中では何もしない。
埋める物：ten.V はその写しの始めの commit。hyou・hyou_han は、写しの木に置いた作り物の紙 980_NISE_<組>.md の SHA-256 と、その版と道（前の 64 点の表 hyou_64 では始まらないため。256 点の表ではない）。HAN は、前の 64 点の表の版（外れる例に使う）。"""
import os, sys, json, shutil, hashlib, subprocess
HAN = dict(G7="1d153bfaca16070163fccf5bc6de7ee43ab3f1e1:design/checks/980_LINES_G7.md", W="7ecab9630ec7ca112d382f6013d31371e576154a:design/checks/980_LINES_W.md", Wh="8ac8341019bfb706747d916b5d6772e36c19daa9:design/checks/980_LINES_WH.md", B="2032a2a4d65e9ddea9ab43a7c0ca9e031ec6ff39:design/checks/980_LINES_B.md")
def nagasu(f, T):
    H = os.path.dirname(os.path.abspath(f)); R = os.path.normpath(H + "/../../..")
    if os.path.exists(R + "/UTSUSHI"): return
    T = os.path.abspath(T); assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
    K = T + "/ki"; D = K + "/design/checks/980_dai"; os.makedirs(D); [shutil.copy(f"{H}/{x}", D) for x in os.listdir(H) if os.path.isfile(f"{H}/{x}")]; shutil.copytree(R + "/crest/step", K + "/crest/step", ignore=shutil.ignore_patterns("__pycache__")); os.makedirs(K + "/tools/ops"); shutil.copy(R + "/tools/ops/run_names.py", K + "/tools/ops"); open(K + "/UTSUSHI", "w").close(); NISE = {k: f"design/checks/980_NISE_{k}.md" for k in HAN}; [open(f"{K}/{v}", "w").write(f"nise {k}\n") for k, v in NISE.items()]
    q = lambda d, *a: subprocess.run(["git", "-C", d, "-c", "user.name=tameshi", "-c", "user.email=tameshi", *a], capture_output=True, text=True, check=True).stdout.strip()
    q(K, "init", "-q"); c = q(R, "rev-parse", "--path-format=absolute", "--git-common-dir"); open(K + "/.git/objects/info/alternates", "w").write(c + "/objects\n"); q(K, "add", "-A"); q(K, "commit", "-qm", "a"); p = D + "/kotei980.json"; j = json.load(open(p)); j["ten"]["V"]["v"] = c = q(K, "rev-parse", "HEAD"); pw = D + "/kotei_wb980.json"; jw = json.load(open(pw))
    for k, v in NISE.items(): j["hyou_han"][k]["v"] = f"{c}:{v}"; (j if k in j["hyou"] else jw)["hyou"][k]["v"] = hashlib.sha256(open(f"{K}/{v}", "rb").read()).hexdigest()
    json.dump(j, open(p, "w"), ensure_ascii=False, indent=1); json.dump(jw, open(pw, "w"), ensure_ascii=False, indent=1); k = D + "/tameshi_kazu.json"; z = json.load(open(k)); [z.pop(x, 0) for x in ("ten", "hyou_han")]; json.dump(z, open(k, "w"), ensure_ascii=False); q(K, "add", "-A"); q(K, "commit", "-qm", "b")
    sys.exit(subprocess.run([sys.executable, "-B", D + "/" + os.path.basename(f), T + "/t", *sys.argv[2:]]).returncode)
