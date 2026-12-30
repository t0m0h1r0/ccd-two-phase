#!/bin/bash
# PR #1204 の tools/ops/yomanai.sh の抜け道の再現（V 検証の「中」）。名は全部偽の物。
# 使い方：REPO_DIR=（origin/k/1178-yomanai を fetch した作業の木） WORK_DIR=（/tmp でない作業の場所） bash tameshi.sh
# 「望む」は de364ea1 の字と紙で認めた振る舞い。区分が「残る穴」「拒みすぎ」の ok は、その穴が在るという確認。NG は字の読みと違う場合。
# 何も消さない。書くのは WORK_DIR の下に作る 1 つの置き場だけ。
set -u
LC_ALL=C
sha=de364ea1158c6faf99e7c13168e03790840e11b1

[ -n "${REPO_DIR:-}" ] && [ -n "${WORK_DIR:-}" ] || { echo "REPO_DIR と WORK_DIR が要る" >&2; exit 2; }
[ -d "$REPO_DIR" ] && [ -d "$WORK_DIR" ] || { echo "置き場が無い" >&2; exit 2; }
work=$(cd "$WORK_DIR" && pwd -P) || exit 2
case $work in
  /|/tmp|/tmp/*) echo "WORK_DIR は /tmp の外にする" >&2; exit 2 ;;
esac
head=$(git -C "$REPO_DIR" rev-parse origin/k/1178-yomanai) || exit 2
[ "$head" = "$sha" ] || { echo "head が確かめた版と違う：$head" >&2; exit 2; }
d=$(mktemp -d "$work/y1204.XXXXXX") || exit 2
[ -n "$d" ] && [ -d "$d" ] || exit 2
mkdir "$d/home" "$d/bin" "$d/dirlist" || exit 2
git -C "$REPO_DIR" show "$head:tools/ops/yomanai.sh" > "$d/yomanai.sh" || exit 2
printf '%s\n' '#!/bin/bash' 'echo "偽の gh" >&2' 'exit 97' > "$d/bin/gh" || exit 2
chmod +x "$d/bin/gh" || exit 2
got_gh=$(env -i HOME="$d/home" PATH="$d/bin:/usr/bin:/bin" bash -c 'command -v gh')
[ "$got_gh" = "$d/bin/gh" ] || { echo "偽の gh が先頭でない" >&2; exit 2; }
echo "道具の版：$head"

n=0 bad=0
tool() {   # 引数はそのまま道具へ
  env -i HOME="$d/home" PATH="$d/bin:/usr/bin:/bin" bash "$d/yomanai.sh" "$@" > "$d/out" 2>&1
}
report() {   # $1=区分、$2=名、$3=望む値、$4=出た値
  n=$((n + 1))
  if [ "$3" -eq "$4" ]; then
    echo "ok [$1] $2（望む $3、出た $4）"
  else
    echo "NG [$1] $2（望む $3、出た $4）"
    bad=$((bad + 1))
  fi
}
list() { printf '%s\n' "$@" > "$d/list.txt"; }
t() {   # $1=区分、$2=名、$3=望む値、$4=役ID、残り=渡しの行
  local kubun=$1 name=$2 want=$3 role=$4
  shift 4
  printf '%s\n' "$@" > "$d/w.txt"
  tool check "$d/w.txt" "$d/list.txt" "$role"
  report "$kubun" "$name" "$want" "$?"
}

a='- 読まない物｜nise.sh｜決め 1｜全役'
b='- 読まない物｜fake-b.txt｜決め 2｜全役'
y='読む物：tool.sh の 1 版'
x='読まない物：nise.sh、fake-b.txt'
head_line='読むのは、ここに名と版で書いた物だけ。足りなければ主に聞く。'

echo "== 今回の失敗の渡しの形（#1178 の塞ぐ） =="
list "$a" "$b"
t 今回 欄が無い_版だけの名指し 1 K "$head_line" '読む物：版 aaaa111 の走りの台本の写し（版ごと）'
t 今回 欄が無い_見出しも無い 1 K "$head_line" '- 版 aaaa111 の走りの台本の写し（版ごと）'
t 残る穴 今回の形_欄を書いた後の版だけの名指し 0 K "$head_line" '読む物：版 aaaa111 の走りの台本の写し（版ごと）' "$x"

echo "== 抜け道（通ってはいけない） =="
t 渡し 中黒の箇条 1 K "$y" '・nise.sh' "$x"
t 渡し 印の後に空白の無い箇条 1 K "$y" '-nise.sh' "$x"
t 渡し 印の後がタブ 1 K "$y" $'-\tnise.sh' "$x"
t 渡し 印の後が全角の空白 1 K "$y" '-　nise.sh' "$x"
t 紙の穴 番号の箇条 1 K "$y" '1. nise.sh' "$x"
t 紙の穴 印の無い行 1 K "$y" 'nise.sh' "$x"
t 紙の穴 小見出しの後の箇条 1 K "$y" '版：' '- nise.sh' "$x"
t 渡し 二つ目の見出しが半角のコロン 1 K "$y" '読む物:nise.sh' "$x"
t 渡し 空行の後の指図が読まない物に入る 1 K "$y" '読まない物：無し' '' '- nise.sh を開いて答える' '- fake-b.txt も読む'
t 渡し 別のファイルの道で名が在る扱い 1 K "$y" '読まない物：nise.sh/README、fake-b.txt'
t 紙の穴 大文字小文字の違い 1 K '読む物：Nise.sh' "$x"

list '- 読まない物｜**nise.sh**｜決め 1｜全役' "$b"
t 紙の穴 一覧の名が太字 1 K '読む物：nise.sh' '読まない物：**nise.sh**、fake-b.txt'
list '- 読まない物｜nise.sh、hoka.sh｜決め 1｜全役' "$b"
t 一覧 一行に名が2つ 2 K '読む物：hoka.sh' '読まない物：nise.sh、hoka.sh、fake-b.txt'
list '- 読まない物｜記録｜決め 1｜全役'
t 一覧 日本語の名は長い名で足りる 1 K "$y" '読まない物：別の記録'

for row in '-  読まない物｜hoka.sh｜決め 7｜全役' '- 読まない物 ｜hoka.sh｜決め 7｜全役' \
  '* 読まない物｜hoka.sh｜決め 7｜全役' '-　読まない物｜hoka.sh｜決め 7｜全役'; do
  list "$a" "$b" "$row"
  t 紙の穴 "一覧の行を黙って飛ばす_$row" 2 K '読む物：hoka.sh' "$x"
done

echo "== 守り（元の試験が見ていない形） =="
list "$a" "$b"
printf '%s\n' "$y" "$x" > "$d/w.txt"
tool check "$d/nai.txt" "$d/list.txt" K
report 守り 渡しのファイルが無い_引数は4つ 2 "$?"
tool check "$d/w.txt" "$d/list.txt" K yobun
report 守り 引数が多い 2 "$?"
tool check "$d/w.txt" "$d/dirlist" K
report 守り 一覧が置き場 2 "$?"
: > "$d/list.txt"
tool check "$d/w.txt" "$d/list.txt" K
report 守り 一覧が空のファイル 2 "$?"

printf '\xef\xbb\xbf%s\n%s\n' "$a" "$b" > "$d/list.txt"
printf '\xef\xbb\xbf%s\n%s\n' "$y" "$x" > "$d/w.txt"
tool check "$d/w.txt" "$d/list.txt" K
report 守り 渡しと一覧にBOM 0 "$?"
printf '%s\r\n' "$a" "$b" > "$d/list.txt"
printf '%s\n' "$y" "$x" > "$d/w.txt"
tool check "$d/w.txt" "$d/list.txt" K
report 守り 一覧がCRLF 0 "$?"
list "$a" "$b"
printf '%s\r%s\r' "$y" "$x" > "$d/w.txt"
tool check "$d/w.txt" "$d/list.txt" K
report 守り 渡しがCRだけ 1 "$?"

t 守り タブの字下げの続き 1 K "$y" $'\t- nise.sh' "$x"
t 守り 役IDが小文字 2 k "$y" "$x"
t 守り 名の直後の点 1 K "$y" '読まない物：nise.sh.、fake-b.txt'
list "$a" '- 読まない物｜nv.sh｜決め 3｜Ｖ'
t 守り 誰に効くが全角 2 K "$y" "$x"
list '- 読まない物｜[x].sh｜決め 4｜全役'
t 守り 名の角括弧は固定の字 1 K "$y" '読まない物：x.sh'
list '- 読まない物｜`nise.sh`｜決め 5｜全役'
t 守り 一覧の名の逆引用符 0 K "$y" '読まない物：nise.sh'

echo "== 直し（ff7a644e）の守り =="
for names in 'nise.sh，hoka.sh' 'nise.sh,hoka.sh' 'nise.sh　hoka.sh'; do
  list "$a" "- 読まない物｜$names｜決め 6｜全役"
  t 直し "一覧の名の区切り_$names" 2 K "$y" "$x"
done
for row in '- **読まない物**｜hoka.sh｜決め 7｜全役' '+ 読まない物｜hoka.sh｜決め 7｜全役' '・読まない物｜hoka.sh｜決め 7｜全役'; do
  list "$a" "$b" "$row"
  t 直し "一覧の行の揺れ_$row" 2 K "$y" "$x"
done
list "$a" "$b"
t 直し 空行の後の井桁つき見出し 1 K "$y" "$x" '' '## 読む物：nise.sh'
t 直し 字下げした見出し 1 K "$y" "$x" '' '  読まない物：hoka.sh'
t 直し 空行の後の字下げ 1 K "$y" '' '  - nise.sh' "$x"
t 直し 空行2つの後の箇条 1 K "$y" '' '' '- nise.sh' "$x"
t 直し 全角の空白だけの行は空行 1 K "$y" '　' '- nise.sh' "$x"
t 直し 項の飾りが二重 0 K "$y" '読まない物：**`nise.sh`**、fake-b.txt'
t 直し 全角と半角のコンマで分ける 0 K "$y" '読まない物：nise.sh，hoka.sh, fake-b.txt'
t 直し 欄の後が井桁の見出し 0 K "$y" "$x" '' '## 問い' '- 1 つめ'
printf '%s\r\n' "$y" "$x" '' '問い：2 つ' > "$d/w.txt"
tool check "$d/w.txt" "$d/list.txt" K
report 直し CRLFの空行と地の文 0 "$?"
list '- 読まない物｜NISE.sh｜決め 1｜全役' "$b"
t 直し 一覧が大文字で読む物が小文字 1 K '読む物：nise.sh' '読まない物：NISE.sh、fake-b.txt'

echo "== 残る穴（通る） =="
list "$a" "$b"
for row in '● nise.sh' '１．nise.sh' '－ nise.sh' '（1）nise.sh'; do
  t 残り "空行の後の別の印_$row" 0 K "$y" '' "$row" "$x"
done
list '- 読まない物｜nise.sh・hoka.sh｜決め 1｜全役' "$b"
t 残り 一行に名が2つ_中黒 0 K '読む物：hoka.sh' '読まない物：nise.sh・hoka.sh、fake-b.txt'
for row in '- `読まない物`｜hoka.sh｜決め 7｜全役' '－ 読まない物｜hoka.sh｜決め 7｜全役' '1. 読まない物｜hoka.sh｜決め 7｜全役'; do
  list "$a" "$b" "$row"
  t 残り "一覧の行を黙って飛ばす_$row" 0 K '読む物：hoka.sh' "$x"
done

echo "== 拒みすぎ（安全な側として残す） =="
list "$a" "$b"
t 拒みすぎ 空行の後の太字の行 1 K "$y" "$x" '' '**問い**：1 つ'
t 拒みすぎ 空行の後の数字で始まる地の文 1 K "$y" "$x" '' '2 つの問いに答える。'
t 拒みすぎ 空行の後の区切り線 1 K "$y" "$x" '' '---' '問い：1 つ'
t 拒みすぎ 空行なしの次の項目 1 K "$y" "$x" '問い：1 つ'
t 拒みすぎ 空行なしの流す条件の行 1 K "$y" "$x" '流してよい：まだ'
t 拒みすぎ 見出しと箇条の間の空行 1 K "$y" '読まない物：' '' '- nise.sh' '- fake-b.txt'
t 拒みすぎ 項の終わりの句点 1 K "$y" '読まない物：nise.sh、fake-b.txt。'

echo "== 版の行（de364ea1 は版を見ない） =="
list "$a" "$b"
t 残る穴 版2つを逆引用符で並べる 0 K '読む物：M4 `242c7efd`・S 段 1 `7b53d457` の走りの台本の写し' "$x"
t 残る穴 版が箇条の行 0 K '読む物：' '- 版 aaaa111 の走りの台本の写し' "$x"
t 版の行 版とファイルの道 0 K '読む物：版 abc1234 の design/a.md' "$x"
t 残る穴 投稿の番号が版より先 0 K '読む物：投稿 8205773814 と版 aaaa111 の走りの台本の写し' "$x"
t 残る穴 数字だけの版が先 0 K '読む物：版 1234567 と aaaa111 の走りの台本の写し' "$x"
t 残る穴 枝の名を添える 0 K '読む物：origin/main の版 aaaa111 の走りの台本の写し' "$x"
t 残る穴 版に置き場の道を添える 0 K '読む物：版 aaaa111 の tools/ops の下の全部' "$x"
t 版の行 版と道が別の行 0 K '読む物：版 abc1234 の次の 1 つ' '- tools/ops/tool.sh' "$x"
t 版の行 拡張子の無いファイル名 0 K '読む物：Makefile（版 abc1234）' "$x"

echo "結果：$n 件、ok $((n - bad)) 件、NG $bad 件"
echo "置き場（消していない）：$d"
[ "$bad" -eq 0 ]
