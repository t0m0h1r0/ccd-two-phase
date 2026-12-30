副：V 検証の副（#905「塞ぐ」の準備と確かめ。掘った者・直した者と別）
枝：v/905-1230
先に見た物：票 #905 の本文と投稿 4 件（掘り・直しの報告・K の記録・P の指示を含む）、語の検索に出た design/checks/905_saki.md の 26・30・61 行（ファイルは開いていない）、tests/test_post_checked.py

## 読んだ版
- origin/main `2638e011cfba1c646a2e8c028dc5529eb1a5e258`
- `tools/ops/post_checked.sh` の blob `fb342369adb5bb250da1d531a02003fc8b5b6a88`
- 基盤の共有の写し `375d1fab3bc82cbd201e77c09e68fed9d0e7f0c2`（導入の文書と profile を読んだ。基盤の main の先頭かは未確認）

## 結論
- ①②（字からの見込み。流していない）：番号だけ・`POST_REPO` だけ・許さないリポジトリは、どれも検査と `gh` の前に exit 64 で止まる。正しい形は、引数の先へ `gh api` を 1 回呼んで通る。
  - 行き先は第 2 引数だけから取り、`POST_REPO` を読む行が無い。
  - `comment`・`edit-body` は `#` の無い第 2 引数を断る。`pr` は引数が 5 個でなければ断る。
  - 許す先は 3 つの名の完全一致。
- ③：探した範囲では、版の外の古い包みを呼ぶ手引きは無い。ただし、包みを通さない投稿を示す手引きが残る（下）。
- ④：origin/main の tools/ に同じ型が 2 つ在る。1 つは残る穴（`edit_issue_lines.py`）、1 つは別の守りが在る（`merge_pr.sh`）。

## ③ 版の外の写しと手引き
探した所：origin/main の docs/ と tools/（`git grep`）、基盤の共有の写しの `profiles/basilisk-cupy/` の全部、team の直下の `*.md`、基盤の導入の文書は `adoption-current-host.md` の 40〜55 行（ほかに `team-rebuild.md`・`host-notes-template.md` は語の検索だけ）。ほかの役の作業の場所と記憶は開いていない。

- `fpost` などの古い包みの名：上の範囲の手引きに出ない。`HOST.md` は「自分のクローンの、main と同じ版」の包みを指す。
- 残る 1：基盤 `docs/adoption-current-host.md` の 4 節は `gh issue comment <番号> --body-file 本文.md`・`gh pr create …`・`gh issue create …` を `-R` なしで示す。行き先は流した場所で決まる。包みも通らない。
- 残る 2：研究 `docs/operations.md` の 9 節は、この基盤の文書を使い方の正本と指す。9 節に `post_checked.sh` の字は無い（docs/ で字が在るのは 396 行の判定の規則の一覧だけ）。今の手引きから古い「写し」は呼ばれていないが、番号だけの投稿の形は手引きに残る。
- 各役の手元の写しが実際に直ったか、使われていないかは、言えない。

## ④ 同じ型（origin/main の tools/）
探した所：tools/ の全部（`ledger.md` を除く）を `gh`・`GH_REPO`・`git push`・`api.github`・`curl`・`urlopen`・`requests` の書き込み・`*REPO*=`・`--repo`・` -R ` で検索。当たった書き込みの道具は下の 3 つと包み。`digest.py`・`merge_check.py` の `gh` は、当たった行の字では読み出しだけ。

- `tools/ops/edit_issue_lines.py`：**同じ型が残る**。引数は番号だけで、行き先の既定は研究（`RESEARCH_REPO` で替わるのは研究の新旧の名だけ）。基盤の番号を渡すと、研究の同じ番号の本文を PATCH しようとする。
  - 守り：`--old` の行の全文が、その本文に 1 か所だけ在る時しか書かない。票のひな型の行のように両方に同じ字が在れば通る。
  - 出る行は `#番号` だけで、リポジトリの名が無い。
  - 別の型（範囲の外）：この道具には漏えいの検査の呼び出しが無い（ファイル全体を `leak|漏え` で検索して 0 件）。
  - docs/ に呼び方の字は無い（`git grep`）。
- `tools/ops/merge_pr.sh`：番号だけで、`gh pr view`・`gh pr merge` に `-R` が無い。行き先は作業の場所（と `GH_REPO`）で決まる。
  - 守り：確かめ（`merge_check.py`）は研究を見て、その head の sha を `--match-head-commit` に渡す。別のリポジトリの同じ番号は head が違うので、マージは拒まれる見込み。
  - 見込み：拒まれた後、そのリポジトリの同じ番号がマージ済みだと `PR <番号> MERGED` と出る（`st` を見る行と、その `if` の後の `echo` の字から。試していない）。
- `tools/ops/post_checked.sh`：既定の行き先は無い。

## 台本と命令
台本 `design/checks/905_fusagu/tameshi.sh`。流すのは V 検証の主。

    env -i REPO_DIR=<この枝の作業の木> WORK_DIR=<自分の作業の場所の下の在るディレクトリ> /bin/bash <REPO_DIR>/design/checks/905_fusagu/tameshi.sh

- 見込み：45 場合（止まる：番号だけ等 5・`POST_REPO` だけ 6・許さない先 15、通る 18、検査が落ちる対照 1）が全部合、終了 0。
- 写すのは origin/main の字。出力の blob が上の版と同じ事を見る。
- 漏えいの検査は偽の物（理由は台本の頭）。本物の検査の中身は、この試しでは見ない。

## 自分で確かめた所と読んだだけの所
- 自分で確かめた：origin/main と blob の 40 桁、上の検索の当たり。
- 読んだだけ：①②の見込み、④の守りの働き、掘りと直しの報告。試験も台本も流していない（構文の確かめもしていない）。

## 言えない事
- 台本が通る事。
- 役が包みを通さず `gh` を直接打つ形は、この対策では止まらない。
- tools/ の外と、各役の手元の道具に同じ型が無い事。

## 主の実行の記録（V 検証の主。台帳 V-905-1798604114390984674）

- 台本の版 `035f024866dae45b38f20317cbbaf27f00f33bff`。読んでから流した。
- 結果：合 45・否 0、終了 0。偽の `git` の呼び出し 0 回。
- 対象：origin/main `2638e011cfba1c646a2e8c028dc5529eb1a5e258`、`tools/ops/post_checked.sh` の blob `fb342369adb5bb250da1d531a02003fc8b5b6a88`。
- 漏えいの検査は偽の物（この試しの問いは行き先）。
- ④の `edit_issue_lines.py`（番号だけ・研究のリポジトリが既定）は、主も 25〜45 行と 97 行を開いて確かめた。③の `-R` の無い手引きの行も開いて確かめた。
