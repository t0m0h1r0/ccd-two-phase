#!/bin/bash
# 字の照らし（#1040）。手で python を書かずに、台帳を通して呼ぶ。することは次の 2 つだけで、渡された命令や python は流さない。
#   moji.sh same  A B    A と B の字が一字ずつ同じか（同じ：符号 0。違う：符号 3 と、最初に違う行の番号）
#   moji.sh count A B    A の字（終わりの改行 1 つは除く）が B に何回在るか
# 台帳の入口は、環境の変数 MOJI_LEDGER で必ず渡す（値は HOST.md の台帳の入口）。空か、無いか、ファイルでなければ、何もせず止まる（符号 2）。
# この道具は、自分のクローンの main と同じ版を流す。名が leak で始まる .toml は断る。
# 中で台帳の run（名と見積もりは固定）を通す。台帳が断ったら流さず、台帳の字と符号をそのまま返す。
# 読むのは引数の 2 つのファイルだけで、中身は出さない。字の文書（.md .txt .py .sh .toml .lean）の外と、走りの出力の置き場らしい所は断る（符号 2）。
set -u
[ "$#" -eq 3 ] && { [ "$1" = same ] || [ "$1" = count ]; } || { echo "usage: moji.sh same|count A B" >&2; exit 2; }
[ -n "${MOJI_LEDGER:-}" ] && [ -f "$MOJI_LEDGER" ] || { echo "moji: 台帳の入口が無い（MOJI_LEDGER に HOST.md の台帳の入口を渡す）" >&2; exit 2; }
code=$(cat <<'PY'
import os, stat, sys

mode, a, b = sys.argv[1:4]


def no(why):
    print(f"moji: 読まない：{why}")
    sys.exit(2)


def read(p):
    real = os.path.realpath(p)
    for q in (os.path.abspath(p), real):
        parts = q.split(os.sep)
        if os.path.splitext(q)[1] not in (".md", ".txt", ".py", ".sh", ".toml", ".lean"):
            no("字の文書でない形のファイル")
        if parts[-1].lower().startswith("leak") and parts[-1].lower().endswith(".toml"):
            no("名が leak で始まる .toml")
        if any(x in ("_out", "runs", "dan1", "dan2", "dougu") or x.endswith(("_deta", "_dan1", "_dan2")) for x in parts[:-1]):
            no("走りの出力の置き場の名")
        d = os.path.dirname(q)
        for _ in range(3):
            try:
                names = os.listdir(d)
            except OSError:
                no("置き場が読めない")
            if any(n.endswith((".npz", ".npy")) or n.startswith("deguchi.") or n == "namae.jsonl" for n in names):
                no("走りの出力の在る置き場")
            d = os.path.dirname(d)
    try:
        fd = os.open(real, os.O_RDONLY | os.O_NONBLOCK)
        with os.fdopen(fd, "rb") as f:
            st = os.fstat(f.fileno())
            if not stat.S_ISREG(st.st_mode) or st.st_size > 4 << 20:
                no("普通のファイルでないか、4 MB を超える")
            return f.read()
    except OSError:
        no("ファイルが開けない")


x, y = read(a), read(b)
if mode == "same":
    if x == y:
        print("同じ（一字ずつ）")
        sys.exit(0)
    i = next((i for i, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
    print(f"違う（最初に違う所は {x[:i].count(10) + 1} 行め）")
    sys.exit(3)
if x.endswith(b"\n"):
    x = x[:-1]
if not x:
    no("探す字が空")
print(f"{y.count(x)} 回")
PY
)
exec bash "$MOJI_LEDGER" run "moji-$$" 0.001 1 -- python3 -I -B -c "$code" "$1" "$2" "$3"
