副：K-905-saki
枝：k/905-saki
先に見た物：#905 の本文とコメント 3 件、main の `tools/ops/post_checked.sh`・`tests/test_post_checked.py`、commit `53424ed3`

# #905 の案 A の道具と試験：main に在るので作らない

## 読んだ版
研究 main `418d0c85`。#905 は 2026-12-30 に `gh issue view` で読んだ（OPEN、status:ready）。

## 結論
案 A は `53424ed3`（PR #908、マージ `380df1c1`。`418d0c85` の祖先）で入っている。道具と試験は足さない。

決めの字（#905 の本文）：
> A（P 統括の決め）：引数を「リポジトリ#番号」だけにし、番号だけの形・POST_REPO・既定を消す。版の外の写し（各役の手元の古い包み）は同じ形に寄せるか使わない。残る場所：研究の `tools/ops/post_checked.sh` と試験。

前後の字（`tools/ops/post_checked.sh`）：

| | 前（`53424ed3` の親） | 後（今） |
| --- | --- | --- |
| comment・edit-body | `<Issue・PR の番号> <本文のファイル>` | `<owner>/<repo>#<番号> <本文のファイル>` |
| pr | `<head の枝> <題> <本文のファイル>` | `<owner>/<repo> <head の枝> <題> <本文のファイル>` |
| 行き先 | `${POST_REPO:-t0m0h1r0/ccd-two-phase}` | 引数だけ。`case "$dest" in` の 3 つ以外は exit 64 |
| 出力 | `--jq .id`・`.number` | `--jq .html_url` |

## 残る穴
1. 包みを通さない `gh`。`docs/operations.md:275` の `gh issue edit <番号> --remove-label …` は `-R` が無く、行き先は流した場所で決まる。`docs/notes/193_measurement_and_tool_practice.md:183` の `gh issue edit <番号> --body-file` も同じ（本文の書き換え）。包みを使えという字はこの 2 行に無い。
2. 生の `gh` を機械で止める物は、探した範囲では見ていない（hook と許可の設定は読んでいない）。
3. 包みは、書いたリポジトリが意図と違っても通す（許す 3 つの中で番号が重なる）。案 C（本文の 1 行目と照らす）は選ばれていない。
4. 版の外の写し。F は「寄せた」「各役に知らせた」と書いている（8110137826）。写しは読んでいないので、今の状態は未確認。
5. 掘りのコメント（8108852407）は、基盤の導入の文書 `adoption-current-host.md` 4 節の `gh issue comment <番号>` に `-R` が無いと書く。開いていないので未確認。
6. #905 の「塞ぐ」（直した者と別の者）と「追う」の欄は、本文では空。

## 自分で確かめた所と読んだだけの所
- 自分で確かめた：今の包みと試験の字、`53424ed3` の差分、`380df1c1` が HEAD の祖先である事。
- 読んだだけ：2 回の事故と原因（#905 のコメント）、F の手元の包みの状態。
- 試験は流していない。下の件数は、試験の字の組を手で数えた。

## 主が流す行（「塞ぐ」で今の試験を流し直す場合。台帳の入口は主が付ける）
作業の木の根で流す。`<共有の仮想環境>` は HOST.md の道。最初の 1 本（偽の `gh` が呼ばれる事）が落ちれば、`&&` で残りは流れない。

```
env -i HOME="$(mktemp -d)" PATH=/usr/bin:/bin PYTHONDONTWRITEBYTECODE=1 <共有の仮想環境>/bin/python -m pytest --noconftest -p no:cacheprovider -q tests/test_post_checked.py -k test_the_fake_gh_is_the_one_called && env -i HOME="$(mktemp -d)" PATH=/usr/bin:/bin PYTHONDONTWRITEBYTECODE=1 <共有の仮想環境>/bin/python -m pytest --noconftest -p no:cacheprovider -q tests/test_post_checked.py
```

期待する出力：`1 passed, 58 deselected`、続けて `59 passed`。どちらも終了 0。

- 空の `HOME` に本物の `gh` の認証は無く、試験は `GH_CONFIG_DIR` を空の場所、`GH_TOKEN` を無効の字にする。偽の `gh` は `PATH` の頭に置かれる。
- `--noconftest` は、`tests/conftest.py` が GPU の有無を調べる部品を読み込むため。この試験はそこの物を使わない。
- 実際の失敗の形（番号だけ、`POST_REPO` の有り無し）は `test_a_number_alone_is_refused`、正しい仕事は `test_the_argument_alone_selects_the_repository` が見る。

## 台本と命令
台本は無い。`gh issue view`、`git log`・`git show`・`git grep`・`git merge-base`・`git ls-files`、`cat`・`sed`。`git grep` の 1 回は、追跡される木の全体（`design/checks/`・`tests/` を除く）を対象にした。指された読む範囲より広く、当たりは `docs/` と `tools/` だけだった。

## 言えない事
- 共有の仮想環境に `pytest` が在るか、`pyproject.toml` の試験の設定（読んでいない）が出力の形を変えないか。
- 基盤のリポジトリと版の外の写しに、同じ型が残るか。
- 12-27 の後に行き先の誤りが無かったか（「追う」。投稿は調べていない）。

## 主が流した結果と足した直し（2026-12-30）
- 台帳を通し、空の HOME と偽の `gh` の下で 1 回：`tests/test_post_checked.py` は 59 件が通った。
- 上の残る穴の 1（`-R` の無い `gh issue edit` が 2 か所）を直した：`docs/operations.md` と `docs/notes/193_measurement_and_tool_practice.md` に `-R <owner>/<repo>` を足した。ほかの穴は直していない。
