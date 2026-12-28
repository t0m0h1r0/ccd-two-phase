# #965 B1 と順 2 の出力（走りの記録の写し。読みの語は N が足していない）

固定の表：`79a3a1d6ebea1d811fa49e99c4f0ca515b2229f5`。開く許し：main の `docs/now.md` の `965-B1`・`965-jun2`。

| ファイル | 中身 | 作った版 |
| --- | --- | --- |
| `b1_exit.tsv` | B1 の走りと照らしの出口（全部 0） | `b1.sh`（`a3f51916`）、走りは `499157c408c09299a1b79b223bd28df4e1316647` |
| `b1_yomi.md`・`b1_yomi.json` | B1 の読み（`b1_yomi.py`。語は台本が固定の表から出した物）。開いたのは 1 回 | `a3f51916` |
| `niban_n24.jsonl`・`niban_n36.jsonl`・`niban_n48.jsonl` | 順 2（`niban.py`）の出力。末の行が和 | `a3f51916`。部品の版は各ファイルの頭と末の `versions`（`manifest_differ`・`runs_differ` は空） |

順 2 の末の行の和（η の形の和 `wa.total`。上界ではない）：格子 24 が 1.098e-14、36 が 1.708e-14、48 が 2.546e-14。作り直した予測の曲線は、保存の cm と全歩でビット一致（24/24、54/54、96/96）。

## 再現
```bash
LEDGER=<台帳の入口> bash design/checks/965_niban/b1.sh
source crest/step/env.sh theoremA <N> 1; export SHIFT=0
<台帳の入口> run <名> <コア時間> <GB> -- python -B -I crest/step/envgate.py design/checks/965_niban/niban.py <出力> <B1 の置き場>/out/b<N> --as-gb <上限> --maru --kyoyou 2.3e-14,2.3e-15 --hyo 79a3a1d6ebea1d811fa49e99c4f0ca515b2229f5
<台帳の入口> run <名> .02 1 -- python -B -I design/checks/965_niban/b1_yomi.py <B1 の置き場> <出力> --hyo 79a3a1d6ebea1d811fa49e99c4f0ca515b2229f5
```
`--as-gb` は格子 24・36・48 で 4・6・8。numpy 2.5.5、scipy 1.18.1。

## やり直し（値を読む前に止まった物）
- 順 2 の格子 24 の 1 回目：固定の表の commit が手元に無く、状態を開く前の門で止まった。取得の後に流し直した。
- 順 2 の格子 48 の 1 回目：背景の実行の 1 時間の上限に掛かる前に N が PID で止めた（約 .5 コア時間）。途中の出力は読んでいない。上の表は、会話から切り離して流した 2 回目。
