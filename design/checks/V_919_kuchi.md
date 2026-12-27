副：V-919-kuchi
枝：v/919-kuchi
先に見た物：#919 の投稿 8113595529・8113760690・8118560929、`V_919_awase3.md` と `V_919_awase3/run3.sh`。実の記録は、値を出さない口の出力だけ（`--open` は使っていない。測りの値は開いて読んでいない）

# 滴と波の 9 本を開く直前の、値を出さない口の確かめ：**開いてよい**（台本と記録の形の側。判定ではない）

## 読んだ版
| 物 | 版 |
| --- | --- |
| 1 人目 | 枝 `v/919-naoshi1` `1d9f1128ed477d7c7c6eb73eb1a21c8856906cfb` の `design/checks/145_teki_run/read145.py` |
| 2 人目 | 枝 `v/919-naoshi2` `41aa1cefaa077d41fc8e76757f08fb65e343573a` の `design/checks/145_teki_read2.py`（SHA-256 `00af4cf61dda8164f4767b629d9df0efc368e4742efa3eacf7d4d3751c32eafa`、照合した） |
| 表 | `design/checks/145_teki_LINES.md`（1 人目の木の物）。SHA-256 `0d58186b88c16c7b39c51faf5c5d936c2bb22adccf11999ac07c41f066eb7bda`（照合した） |
| 環境 | Python 3.13.5、numpy 2.5.5、scipy 1.18.1、sympy 1.14.0、mpmath 1.3.0（前の副の venv を読むだけ） |

2 つの枝の head は、流した後もこの版のまま。

## 条件
| 条件 | 見た事 |
| --- | --- |
| 9 本と門が終わった | 9 本とも済み。歩の行も門の行も全部そろう |
| 1 人目 | `ended and complete: 9 of 9`。`would not be opened` は無い。9 本とも `no problem found` |
| 2 人目 | 9 本とも「済み・食い違い 無し・欠け 無し」。表に無い名 無し |
| `open_gate` | 版の木の `crest`・`design/checks`（2 人目の台本を含む）を文字で探して、呼びは無い |

## 口の出力
1 人目（歩ごとの秒とメモリの欄は省いた）：
```
S0_24  done     steps 80/80    no problem found
S1_24  done     steps 80/80    no problem found
S2_24  done     steps 80/80    no problem found
W_24   done     steps 120/120  no problem found
Wp_24  done     steps 120/120  no problem found
S1_36  done     steps 180/180  no problem found
S2_36  done     steps 180/180  no problem found
W_36   done     steps 270/270  no problem found
W_48   done     steps 480/480  no problem found
ended and complete: 9 of 9
```
2 人目：
```
値を出さない口：表の 9 本のうち、在る 9 本。表に無い名 無し
S0_24  済み | 歩の行 81/81 | 門の行 9/9 | 食い違い 無し | 欠け 無し
S1_24  済み | 歩の行 81/81 | 門の行 9/9 | 食い違い 無し | 欠け 無し
S2_24  済み | 歩の行 81/81 | 門の行 9/9 | 食い違い 無し | 欠け 無し
W_24   済み | 歩の行 121/121 | 門の行 13/13 | 食い違い 無し | 欠け 無し
Wp_24  済み | 歩の行 121/121 | 門の行 13/13 | 食い違い 無し | 欠け 無し
S1_36  済み | 歩の行 181/181 | 門の行 19/19 | 食い違い 無し | 欠け 無し
S2_36  済み | 歩の行 181/181 | 門の行 19/19 | 食い違い 無し | 欠け 無し
W_36   済み | 歩の行 271/271 | 門の行 28/28 | 食い違い 無し | 欠け 無し
W_48   済み | 歩の行 481/481 | 門の行 49/49 | 食い違い 無し | 欠け 無し
```
各行の後ろの「使わない欄の NaN」（欄の名だけ）は省いた。

## 台本と命令
`<木>` は 1 人目の版の `git archive`（`crest design/checks`）に、2 人目の版の `145_teki_read2.py` を足した物。`<置き場>` は、9 本への symlink だけを並べた自分の置き場。`<木>` で、1 スレッド、`ulimit -v 2000000`：
- `PYTHONPATH=crest/step python -B design/checks/145_teki_run/read145.py <置き場>`
- `python -B design/checks/145_teki_read2.py <置き場>`

台帳：`ledger.sh run V-919-kuchi .1 2.0 -- bash run.sh`、返事は yes。2 本とも終了の符号 0。GPU は使っていない。

## 自分で確かめた所と、読んだだけの所
- 確かめた：上の 2 本の口の出力、台本と表の SHA-256、2 つの枝の head、`open_gate` の文字の探し。
- 読んだだけ：値を出さない口が値を出さない事は、出力の行を作る所のコードと、出力そのもので見た。

## 言えない事
- 値を出さない口は、開く時の門の全部（走りの頭の表の SHA-256、9 本の台本の版の一致など）は見ない。そこは `--open` の時に台本が見る。
- 値がどの語になるか、2 本が同じ語になるかは見ていない。
