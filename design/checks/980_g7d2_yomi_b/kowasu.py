"""版の照らしを 3 か所壊し、試しが外れる事を見る。python kowasu.py 空の置き場（design/checks の下に写しを作って消す）"""
import os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
out = os.path.abspath(sys.argv[1])
os.makedirs(out, exist_ok=True)
KOWASU = {
    "違いを見ない": ("    have = head.get(\"sha256\")\n", "    return {}\n    have = head.get(\"sha256\")\n"),
    "頭の読めない走りを並べない": ("    word[\"han_fumei\"] = fumei\n", "    word[\"han_fumei\"] = []\n"),
    "組の語を替えない": ("        o[\"G7\"] = HAN_GO\n", "        pass\n"),
}
bad = 0
for i, (name, (old, new)) in enumerate(KOWASU.items()):
    d = tempfile.mkdtemp(prefix="_kowasu_", dir=HERE + "/..")
    try:
        for f in ("yomi.py", "dkyoku.py", "tsukuru.py", "tameshi.py"):
            shutil.copy(f"{HERE}/{f}", d)
        s = open(d + "/yomi.py").read()
        assert s.count(old) == 1, name
        open(d + "/yomi.py", "w").write(s.replace(old, new))
        r = subprocess.run([sys.executable, "-B", d + "/tameshi.py", f"{out}/{i}"], capture_output=True, text=True)
        hazure = [q.split()[1] for q in r.stdout.splitlines() if q.startswith("BAD")]
        print(name, "→ 符号", r.returncode, "外れ", len(hazure), "行", hazure)
        bad += not (r.returncode == 1 and hazure)
    finally:
        shutil.rmtree(d)
    shutil.rmtree(f"{out}/{i}", ignore_errors=True)
print("壊し", len(KOWASU), "か所、試しが気づかない所", bad)
sys.exit(1 if bad else 0)
