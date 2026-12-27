#!/usr/bin/env bash
# 検査を通してから GitHub に投稿する包み（F の指示その 36、全ての担当が使える）。
# 漏えいの検査（leakcheck）の終了コードが 0 でなければ、何も投稿せずに止まる（exit 2）。検査の道具が無い時も止まる。
#   tools/ops/post_checked.sh comment   <owner>/<repo>#<番号> <本文のファイル>            # コメントを足す
#   tools/ops/post_checked.sh edit-body <owner>/<repo>#<番号> <本文のファイル>            # 本文を置き換える（PR も可）
#   tools/ops/post_checked.sh pr        <owner>/<repo> <head の枝> <題> <本文のファイル>  # PR を作る（base は main）
# 例：tools/ops/post_checked.sh comment t0m0h1r0/ccd-two-phase#905 body.md
# 行き先は引数だけで決まる（#905）：既定の行き先は無く、番号だけの形は受けず、環境の変数 POST_REPO は読まない
# （番号はリポジトリの間で重なるので、指定が漏れると別のリポジトリの同じ番号に出た）。
# 出したら、出た先の html_url を 1 行出す。引数の誤り（形・番号・数・許さないリポジトリ）は、1 行の訳を出して exit 64。
# 検査の道具は環境変数で渡す（公開のリポジトリに場所を書かない）：
#   LEAKCHECK       leakcheck.py の場所（必須）     LEAKCHECK_LOCAL  ローカルの禁止の値の設定（必須）
# 投稿先のリポジトリ（E on #512 7451991614）：許すのは下の 3 つだけ
# （研究のリポジトリの旧い名と新しい名〔#145 7692740596 の 3：名称の変更の段 0 (c)〕、基盤のリポジトリ）。
set -u
usage() { echo "post_checked: $1" >&2; exit 64; }
mode=${1:-}
case "$mode" in
  comment|edit-body)
    [ $# -eq 3 ] || usage "使い方：$mode <owner>/<repo>#<番号> <本文のファイル>"
    case "$2" in *'#'*) ;; *) usage "行き先は <owner>/<repo>#<番号> で書く（番号だけは不可）：$2" ;; esac
    dest=${2%%#*}; n=${2#*#}; f=$3
    case "$n" in ''|0*|*[!0-9]*) usage "番号が正しくない：$2" ;; esac ;;
  pr)
    [ $# -eq 5 ] || usage "使い方：pr <owner>/<repo> <head の枝> <題> <本文のファイル>"
    dest=$2; head=$3; title=$4; f=$5 ;;
  *) usage "不明な形 '$mode'（comment | edit-body | pr）" ;;
esac
case "$dest" in
  t0m0h1r0/basilisk-cupy|t0m0h1r0/ccd-two-phase|t0m0h1r0/ai-research-harness) repo="repos/$dest" ;;
  *) usage "投稿先のリポジトリが許す物でない：'$dest'" ;;
esac
[ -s "$f" ] || { echo "post_checked: 本文のファイルが無いか空：$f" >&2; exit 2; }
if [ -z "${LEAKCHECK:-}" ] || [ -z "${LEAKCHECK_LOCAL:-}" ] || [ ! -f "$LEAKCHECK" ] || [ ! -f "$LEAKCHECK_LOCAL" ]; then
  echo "post_checked: 検査の道具（LEAKCHECK・LEAKCHECK_LOCAL）が無い。投稿しない" >&2; exit 2
fi
chk="$f"
if [ "$mode" = pr ]; then                     # E on #512: the title and the branch name are published too
  chk=$(mktemp); trap 'rm -f "$chk"' EXIT
  { printf '%s\n%s\n\n' "$title" "$head"; cat "$f"; } > "$chk"
fi
if ! python3 -I "$LEAKCHECK" --local "$LEAKCHECK_LOCAL" text "$chk" >/dev/null; then
  echo "post_checked: 漏えいの検査が通らない。投稿しない（$f）" >&2; exit 2
fi
case "$mode" in
  comment)   gh api "$repo/issues/$n/comments" -F body=@"$f" --jq .html_url ;;
  edit-body) gh api -X PATCH "$repo/issues/$n" -F body=@"$f" --jq .html_url ;;
  pr)        gh api "$repo/pulls" -f title="$title" -f head="$head" -f base=main -F body=@"$f" --jq .html_url ;;
esac
