#!/bin/bash
# bash junbi.sh 空の置き場（自分の worktree の中）：2 本の台本を commit から取り出す。ほかの役の worktree は読まない・そこで流さない
set -eu; w=$1; me=$(cd "$(dirname "$0")" && pwd); r=$(git -C "$me" rev-parse --show-toplevel)
A=4416ded3b8a610e28aed8ff6bddaecc6c84a4f76; B=919d4dbe3dcd6a08cc5fbff355c94a5ee368e91d; A1=791bedceef2a6ce7de33dc721487521ea79ec13e
mkdir -p "$w/a" "$w/b" "$w/in"
git -C "$r" archive $A design/checks/980_g7d2_yomi_a tools/ops crest/step > "$w/a.tar" && tar -xf "$w/a.tar" -C "$w/a"
git -C "$r" archive $A1 design/checks/980_g7_yomi_a > "$w/a1.tar" && tar -xf "$w/a1.tar" -C "$w/a"
git -C "$r" archive $B design/checks/980_g7d2_yomi_b tools/ops crest/step > "$w/b.tar" && tar -xf "$w/b.tar" -C "$w/b"
rm "$w/a.tar" "$w/a1.tar" "$w/b.tar"
