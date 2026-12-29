副：V 検証の副（V-1086。重さ「中」）
枝：v/1086-hantei
先に見た物：主の指示の字、#978 の 8186786818・8186807969、PR 1086 の本文と差分（PR 1085 を照らした同じ副）

# PR t0m0h1r0/ccd-two-phase#1086 の照らし

## 読んだ版
- PR の head `f5c8216c2e049d32b1f6d32bf4bc44a0a8409860`。main（merge-base も同じ）`a249bef264d3920d96c229b87244e0e680d90892`。
- #978 の 8186786818（2 人目の結果）と 8186807969（P 統括の決め）。

## 結論
**成る（要修正 0 件）**。

- **差**：`docs/now.md` だけ。組の行 1 本と許しの行 1 本を消し、G3 の行の「置き方 1 つ、1 人」を「置き方 1 つ、2 人」にした。PR 1085 の前の版 `2aeb6536` と比べると、残る差は G3 の行の 1 行。
- **人数と語**：2 つの投稿の内。語「線を超えた」と「未成立」は前のまま。値の表と面積の保存の数は、now.md にも PR の本文にも入っていない。「値を知らない読み手」とも書いていない。
- **外し残し**：head の now.md に、行頭から始まる許しの行は 0 本。`docs`・`tools` に `842-G3`・`971335f5`・`r1000-ichi` は無い（`git grep`）。偽の origin で head の門を流すと、`842-G3-r1000-ichi` は拒まれた（終了 1）。
- **本文**：差と合う。消した行は `a249bef2` で引ける。
- **main**：merge-base が今の main。GitHub の表示は MERGEABLE / CLEAN。

## 記録だけ（直しは求めない）
- 読み終えたほかの組は「読み終えた（番号）。許しの行は外した。もう 1 度は開かない」の行が残っている物が在る。この PR は行ごと消すので、「1 度だけ」で読み終えた事は now.md の表に残らない。許しの行が無いので、門は開かない。
- 2 人目の限り（値の前に空間の次数の行などを見た）は、決め 8186807969 では行 4（#978）に書いたとある。now.md の G3 の行には添えていない。G2 の行は、同じ種類の限りを添えている所が在る。

## 自分で確かめた所と、読んだだけの所
- 確かめた：差、許しの行の本数、`git grep` の探し、門の拒み、`992b4b1d` が `origin/v/842-ichi` に在り `design/checks/V_842_ichi.md` を足す commit である事。
- 読んだだけ：2 つの投稿、PR の本文。

## 言えない事
- `V_842_ichi.md` の中身、`g3.json`、走りの記録は開いていない。傾きの数・丸めの内・門が先に通った事・開いたのが 1 回である事は、確かめていない。
- #978 の行 4・14 の字は開いていない。
- 2 人目の独立は、投稿の字による。

## 台本と命令
`ledger.sh run V-1086-mon 0.02 1 -- bash mon.sh <この PR の版を持つクローン>`。`mon.sh`：

```bash
#!/usr/bin/env bash
# V-1086: open_gate.py on a fake origin holding the PR head's now.md. usage: mon.sh <repo holding the objects>
set -eu
SRC=$1; H=f5c8216c2e049d32b1f6d32bf4bc44a0a8409860
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
export HOME="$W" GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_NOSYSTEM=1 GIT_ALLOW_PROTOCOL=file
export GIT_AUTHOR_NAME=t GIT_AUTHOR_EMAIL=t@invalid GIT_COMMITTER_NAME=t GIT_COMMITTER_EMAIL=t@invalid
git init -q -b main "$W/o"; mkdir -p "$W/o/docs" "$W/o/tools/ops"
git -C "$SRC" show $H:docs/now.md > "$W/o/docs/now.md"
git -C "$SRC" show $H:tools/ops/open_gate.py > "$W/o/tools/ops/open_gate.py"
git -C "$W/o" add -A; git -C "$W/o" commit -qm h; git clone -q "$W/o" "$W/c"
test "$(git -C "$W/c" remote get-url origin)" = "$W/o"; echo "origin=fake ok"
rc=0; python3 -I -B "$W/c/tools/ops/open_gate.py" 971335f5472662601b177830a5971cfc9bd845de 842-G3-r1000-ichi 2>&1 || rc=$?; echo "rc=$rc"
```
