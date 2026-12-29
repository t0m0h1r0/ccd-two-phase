副：V 検証の副（V-1085。重さ「中」）
枝：v/1085-hantei
先に見た物：主の指示の字、PR 1085 の題・本文・差分（走りの記録・状態・値は開いていない）

# PR t0m0h1r0/ccd-two-phase#1085 の照らし

## 読んだ版
- PR の head `7b6c6acfc857568bde679ade235686753231119e`。main（merge-base も同じ）`2aeb6536239842e1d9bb855b8bb08172605eaf97`。
- 表 `971335f5472662601b177830a5971cfc9bd845de` の `design/checks/685_e_space/TABLE_G3.md`。台本 `9db5d7ed4adc90ecc57fa01810393a7df468918d` の `g3.py`・`run_g3.sh`、同じ版の `crest/step/setups/ta.py`（`def check()` より前）。
- head の `docs/now.md`・`docs/decisions.md`・`tools/ops/open_gate.py`。#145 の 8098871809。#685 の 8077342620（該当の行だけ、数字を伏せて）。

## 結論
**要修正（1 件）**。差・許しの行の字・門の通し方・ユーザーの許しの範囲・main とのぶつかりには、欠けを見つけていない。

### 要修正 1：台本は「値の前に固定した」版ではない
`g3.py` が初めて commit されたのは `9db5d7ed`（2026-12-25T21:57:42Z、題は「… before rereading」）。その前の 21:55:44Z の #685 の 8077342620（E）は、距離を点と点で取る初版の値を使えないとし、点と曲線に直して流し直す、値は見た、と書いている。表の線は替えないとも書いている。表の commit `971335f5` は 21:55:11Z。
今の行と PR の本文は、台本も値の前に固定した物と読める。行を読む人に、事後の直しが在った事が隠れる。あわせて、2 人目の読み手が見てはいけない物に 8077342620 が入っていない。

替える字（`docs/now.md` の足した表の行）：
1. 「台本は値の前に固定した `9db5d7ed4adc90ecc57fa01810393a7df468918d` の `g3.py` を 1 字も替えずに。」→「台本は `9db5d7ed4adc90ecc57fa01810393a7df468918d` の `g3.py` を 1 字も替えずに（距離を点と点で取る初版の値を 1 度見て使えないとし、点と曲線に直して、読み直しの前に固定した版。表の線は替えていない：#685 の 8077342620）。」
2. 「#978・#1030 の数を見ていない副」→「#685 の 8077342620・#978・#1030 の数を見ていない副」

替える字（PR の本文）：「表 `971335f5` と台本 `9db5d7ed` は値の前に固定済み。」→「表 `971335f5` は固定済み。台本 `9db5d7ed` は、初版の値を見て使えないとした後、読み直しの前に固定した版（#685 の 8077342620）。」

## 照らしの中身
### 差
`docs/now.md` に 2 行を足すだけ（組の表の 1 行と、許しの 1 行）。ほかのファイルの差は無い。

### 表の字と、行の「開く物・条件」
- 表の量は、位置の L² と最大、面積の外れ、記録として面積の保存。(b2) の門は「走りが (b2) の門（…）を外す → 読めない」。行の「位置・面積の外れ・面積の保存・(b2) の門の欄」は、この内。位置の傾きは位置の欄から出る。表に無い量を開く字は無い。
- 組 `r1000_36・48・60`（中心の 1 つ）は、表の「走り」の密度比 1000 の行と合う。
- (b2) の門の欄は、`g3.py` は読まない。走りの記録から、台本の外で読むことになる。読む命令は、行にも固定の台本にも無い。
- `ta.py`・`curve.py` は、`9db5d7ed` から head まで commit の差が無い。行は、この 2 つの版と、環境の値（`run_g3.sh`）を名指していない。
- 表と台本の commit は、head の先祖でない（`origin/qa/685-space` に在る）。

### 元の許し
8098871809 のユーザーの字の 10 は「線と読み方が固定済みの値を読む：密度比1000の空間と界面の位置の2人目、擾乱の密度比1e6。「未開封を開かない」は、固定済みのこの組に限って外す。」。`docs/decisions.md` は「固定の表のとおりに開いて読んでよい」。行（界面の位置の 2 人目、表のとおり、1 度だけ、新しい走り無し）は、この内。面積は同じ表 G3 の欄。再開封を P 統括が承認できる事は、now.md の同じ節の 8136998168 の字（元の投稿は開いていない）。
項 10 は、担当する副の種類を指定する見出しの下に在る。行はそれに触れていない（範囲の超えには数えない）。

### `g3.py` がその行の下で開くもの（字を読んだだけ。流していない）
- 走りの道は台本に 12 組が書いてある。在る組（`s_{M}.npz` が在る）は全部開く。開くのは各組の `s_000.npz` と 3 時刻の `s_*.npz` の `c1` だけ。
- したがって「密度比 100 を渡さない」は、`CSRUNS` が `r1000_36・48・60` の 3 本だけの見える場所で、`N60RUN`（必ず要る環境の値）が無い道を指す時にだけ成る。実の走りの置き場をそのまま渡すと、行の外の 9 組も開き、`g3.json` と印字に出る。門はこれを止めない。
- 3 本だけ渡した時は、`missing` の行、密度比 100 の空の 3 行、密度比 1000 の 3 行が出て、`g3.json` を書いた後、`out['100_36_0_3']` の KeyError で止まる。「面積の保存の最大」の行は出ないので、面積の保存は `g3.json` の `cons` で読む。行と本文の「先に `r=1000` の行と `g3.json` が出る」は、字の上で合う。
- `g3.py` は `open_gate` を呼ばない。行のとおり、別の命令を先に流す（`&&` でつなぐ）。

### 門
隔離した偽の origin（下の台本）で、head の `open_gate.py` と head の `now.md` を使った。
- 通る：`971335f5…`（40 桁）と `842-G3-r1000-ichi`。
- 拒む（終了 1）：組 `842-G3-r100-ichi`・`842-G3-r1000`・`…-ichi2`・`…-ni`・末尾の空白・`980-M4d-256`、版の 8 桁、版 `9db5d7ed…`、行を節の外へ動かした main、行の無い main（作業の木にだけ行が在る）。
- head の `now.md` の許しの行は、この 1 行（「許す：」を含むほかの 2 行は説明の文）。

### main とのぶつかり
merge-base が今の main。GitHub の表示は MERGEABLE / CLEAN。

### 本文と中身
要修正 1 の文のほかは、差と `g3.py` の字に合う。

## 自分で確かめた所と、読んだだけの所
- 確かめた：差、commit の版と時刻、先祖の関係、`ta.py`・`curve.py` の差の有無、門の通し方（作った入力）。
- 読んだだけ：表、`g3.py`、`ta.py` の頭、decisions と #145・#685 の字。

## 言えない事
- 8099155629 と `35e09ebe` の紙が、界面の位置の「1 人目の結果」かは未確認（開いていない）。now.md の別の行は 8099155629 を「密度比 1000 の空間の次数（2 人）」の結果としていて、番号はユーザーの指示より後。行の「1 人目の結果（8099155629・`35e09ebe` の紙）」は、主が元を確かめる所。紙の台本に位置の組が在るかを語の数だけで調べる命令は、自動の門に拒まれたので、やめた。
- 初版を最初に流した時刻は分からない。表の commit と E の投稿の間は 33 秒で、流したのが表の commit の後だとは確かめていない。
- 読み直しの結果がどこに在るかは、探していない範囲が在る（#685 の 12-26 06:00Z までを語で当てただけ）。
- 走りが済んでいる事、#978 の行 4・14、「語は替わらない見込み」は未確認。
- `fastA`・`r3t`・`t4` の読み込みが何を開くかは見ていない。
- 私は 8077342620 の伏せ字の行を読んだので、この組の読み手にはならない方がよい。

## 台本と命令
`ledger.sh run V-1085-mon 0.02 1 -- bash mon.sh <この PR の版を持つクローン>`（終了 0）。`mon.sh`：

```bash
#!/usr/bin/env bash
# V-1085: open_gate.py on a fake origin. usage: mon.sh <repo holding the objects>
set -eu
SRC=$1; H=7b6c6acfc857568bde679ade235686753231119e
R=971335f5472662601b177830a5971cfc9bd845de; S=9db5d7ed4adc90ecc57fa01810393a7df468918d; G=842-G3-r1000-ichi
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
git -C "$SRC" show $H:docs/now.md > "$W/now_h.md"
git -C "$SRC" show $H^:docs/now.md > "$W/now_base.md"
git -C "$SRC" show $H:tools/ops/open_gate.py > "$W/open_gate.py"
export HOME="$W" GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_NOSYSTEM=1 GIT_ALLOW_PROTOCOL=file
export GIT_AUTHOR_NAME=t GIT_AUTHOR_EMAIL=t@invalid GIT_COMMITTER_NAME=t GIT_COMMITTER_EMAIL=t@invalid
git init -q -b main "$W/o"; mkdir -p "$W/o/docs" "$W/o/tools/ops"
cp "$W/now_h.md" "$W/o/docs/now.md"; cp "$W/open_gate.py" "$W/o/tools/ops/"
git -C "$W/o" add -A; git -C "$W/o" commit -qm h
git clone -q "$W/o" "$W/c"
test "$(git -C "$W/c" remote get-url origin)" = "$W/o"; echo "origin=fake ok, fake main=$(git -C "$W/o" rev-parse --short=8 main)"
grep -c '許す：' "$W/now_h.md" | sed 's/^/lines containing the permit word in head now.md: /'
run() { rc=0; out=$(python3 -I -B "$W/c/tools/ops/open_gate.py" "$2" "$3" 2>&1) || rc=$?; echo "$1 rc=$rc [$2 | $3] $out"; }
run head-ok $R $G
for g in 842-G3-r100-ichi 842-G3-r1000 842-G3-r1000-ichi2 '842-G3-r1000-ichi ' 842-G3-r1000-ni 980-M4d-256; do run head-other $R "$g"; done
run head-shortver ${R:0:8} $G
run head-scriptver $S $G
# permit line moved outside the section
{ grep -v '^- 許す：' "$W/now_h.md"; grep '^- 許す：' "$W/now_h.md"; } > "$W/o/docs/now.md"
git -C "$W/o" commit -qam outside; run outside-section $R $G
# main without the line, working tree of the clone with it
cp "$W/now_base.md" "$W/o/docs/now.md"; git -C "$W/o" commit -qam base
cp "$W/now_h.md" "$W/c/docs/now.md"; run base-main-only-worktree-has-line $R $G
```
