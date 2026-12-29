副：V-1123-hantei（1 人）
枝：v/1125-hantei
先に見た物：PR #1123 の本文・題・head（コメントは読んでいない）、差（origin/main...head）、head の版の `test_matsu.py`・`test_run_names.py`・`tools/ops/run_names.py`、`origin/v/1049-hantei` の `design/checks/V_1049_hantei2.md`、差が当たる `b6c9030a` の `design/checks/980_dai/` の `dan980.py`・`tameshi_dan980.py`

# PR #1123（試し 2 本の隔離の直し）の判定

読んだ版：head `e2cdf74db1b8f242fcd2f75c2ade24c04f21069f`。当てる先 `b6c9030a779a43096226c3f1c82f37efcc4002e8`。

## 判定：要修正（字の上。流していない）

- 木を渡さない形（`test_matsu.py`、`test_run_names.py` の 15 行）は、本文の言う事を満たし、守りを緩める物は見つけていない。
- 木を渡した形（`test_run_names.py` の 16〜25 行）は、この差で壊れる。前は通る形だった物（前の紙の期待は 25 行・不一致 0）。

## 指摘 1（要修正）：偽の `git` が、当てる先の台本の `git` に当たる

- `dan980.py` は `git` を名で呼ぶ：`def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True)`。
- 足した後の PATH は偽の置き場が先で、その環境が `tameshi_dan980.py` の `ba` の `env=dict(os.environ, …)` で `dan980.py` に渡る。
- `mae()` は `git show` の出力の SHA-256 を固定の表の物と比べる。偽の `git` は何も出さず 97 なので、毎回「`hyou.SM` が、固定の表の SHA-256 と違う」で止まる。
- 字で追った結果：15 行の ok の後、`BAD 16`（偽の段 1 が全部済む）。次の段 2 は `yosou()` が道具の走りの `kekka.json` を読めずに落ち、`deguchi.json` が出ないので、試験は `FileNotFoundError` で終わる（符号は 0 でない。成功には見えない。`dan980.py` は `finally` で戻る）。

直し（元の字 → 新しい字）。要る `git` は読むだけの 4 つなので、その 4 つだけ本物へ通し、ほかは今のまま 97。`test_run_names.py` の `kakuri` の偽物を書く所：

元の字

    f.write(f"#!/bin/sh\necho nise-{c} >&2\nexit 97\n")

新しい字（`ato` が在る時の `git` だけ形を替える）

    toosu = 'if [ "$1" = -C ]; then case "$3" in status|rev-parse|show|diff) exec /usr/bin/git "$@";; esac; fi\n' if c == "git" and ato else ""
    f.write(f"#!/bin/sh\n{toosu}echo nise-{c} >&2\nexit 97\n")

あわせて `env = {…}` に、認証と通信と索引の書き込みを塞ぐ物を足す：

    "GIT_CONFIG_NOSYSTEM": "1", "GIT_CONFIG_GLOBAL": "/dev/null", "GIT_TERMINAL_PROMPT": "0", "GIT_ALLOW_PROTOCOL": "", "GIT_OPTIONAL_LOCKS": "0"

`--version` の確かめは 97 のまま通る形。この直しの形は、流して確かめていない。README の「隔離」の段にも足す：

- `絶対の道で呼ぶ命令は、この形では差し替わらない。` → `木を渡した部分の偽の \`git\` は、\`-C <木>\` の \`status\`・\`rev-parse\`・\`show\`・\`diff\` だけを本物へ通す（設定は読まず、通信の型は全部断る）。絶対の道で呼ぶ命令は、この形では差し替わらない。`

直さずに「木を渡した形は使えない」とするなら、本文と README にそう書く必要がある（今の字は「流していない」だけ）。

## 見た事（指摘 1 の外）

- `kakuri`：子の環境を一から組み、自分の `os.environ` も替える。子の環境・HOME が空・6 つの命令の場所を確かめた後で、名で呼んで 97 と字を見る。外れ、子の失敗、出力が読めない、のどれも先へ進まず、符号は 0 でない。
- 子を起こす所：`test_run_names.py` の `show` と 2 か所の `-c` に `env=ENV` が足された。`test_matsu.py` は `Run` と `aida` が `env=ENV`。`run_names.py` が名で呼ぶ外の命令は無い（`python3` の字は出すだけで、試験は `sys.executable` に差し替える）。
- `test_matsu.py`：偽の走りと偽の台帳は、書いて読み戻してから使う。1 行めが外れたら残りを流さない。止まる時も `finally` が自分の子を PID で片づける。
- 行の数：字で数えて 29 と 15（本文と合う）。木を渡した形は 25。
- 限り：絶対の道で呼ぶ命令（`/usr/bin/ssh` は HOME でなく利用者の登録の家を見る、など）は差し替わらない。本文と README に限りの行が在る。読んだ試しの字に、その形の呼びは無い（`/bin/true` を渡す行は `head` の外で、流れない）。

## 主が流す 1 行

head の版の自分の木の根で。木を渡さない形（直しの前でも通ると読んだ）：

    <台帳の入口> run V-1123a 0.05 1 -- python3 -I -B design/checks/1046_run_names/test_run_names.py <空の置き場>

期待：`V-1123a: yes, …`、`隔離の確かめ：…偽物：gh・git・ssh・scp・curl・wget`、`ok` が 1〜15、`15 rows, 0 bad`、`{"day": …}`、符号 0。

    <台帳の入口> run V-1123b 0.1 1 -- python3 -I -B design/checks/1046_run_names/test_matsu.py

期待：`隔離の確かめ：…` の後、`ok` が 1〜29、`29 rows, 0 bad`、符号 0。

木を渡した形（指摘 1 を直した後。`b6c9030a` を出した自分の写しだけを渡す）：

    <台帳の入口> run V-1123c 0.05 1 -- <共有の仮想環境>/bin/python -I -B design/checks/1046_run_names/test_run_names.py <空の置き場> <b6c9030a の自分の写し>

期待：`隔離の確かめ：…` が 2 回、`ok` が 1〜25、`25 rows, 0 bad`、符号 0。直す前の head で流すと `BAD 16` の後に `FileNotFoundError` と読んだ。段 2 の枠の終わり（`2027-01-05T15:00:00Z`）に近いと、直しと関係なく落ちる（前の紙のとおり）。

## 照らした所・照らしていない所

- 照らした：上の字。当てる先は、`dan980.py`・`tameshi_dan980.py` の全部と、同じ場所の `dougu980.py`・`kumu980.py`・`kotei980.py` を `git`・`subprocess`・`PATH`・`HOME` などの語で引いた（当たりは無し）。本文が「読んでいない」とする 2 本を、差が当たる道具として読んだ。
- 照らしていない：どの試験も流していない（29 行・15 行の不一致 0 は本文の字）。仮想環境の部品が、空にした環境で読み込めるか。`go980.sh`・`dougu980.sh`（偽物に差し替わる）。`kotei980.json`。手元に版が無い部分クローンでの `git show`。
