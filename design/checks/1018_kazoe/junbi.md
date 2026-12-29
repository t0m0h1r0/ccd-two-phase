副：N-1018-junbi
枝：n/1018-kazoe
先に見た物：#1018 の本文と投稿 8149586656・8186265477（一覧の頭は 8147100374・8149440531・8149569877 も）、このフォルダの `kami.md`・台本、`crest/step/env.sh`、`stop_tau_h4/` の `check24.py`・`REPRODUCE.md`・`MANIFEST.json`・`tac.py` の一部、`978_hozen/README.md`（頭 90 行）、残してある走り n24・n36 の起こしの台本と記録の 1 行め、台帳の `ledger.sh`・`ledger.md`・`budget.py`（一部）

# #1018 本の走りの準備（本の走りは未実施）

## 版

`8cf824fa`（`1ba38197` に `kami.md` の 1 行を足しただけ。足した行は 8149586656 の引用と一致。台本は替えていない）。

## 流し方（`kami.md` の「流し方」との違いは 2 つ）

`honban.sh` は出力をこの木の `_out/` に固定するので使わず、中の 3 段（`hashiru.sh`・照らし・`matome.py`）を同じ順で直に呼ぶ。台帳の名と出力の名は `N-1018-k24`・`N-1018-k36`。台本の字は替えない。

`${T}` はこの枝の木、`${N}` は新しい空の置き場、`${PY}` は共有の仮想環境の Python、`${L}` は台帳の入口、`${A}` は残してある走りの置き場（`978_hozen` の印と同じ）。順に 1 本ずつ。前が 0 で終わらなければ次を流さない。

```
cd ${T} && ${L} run N-1018-k24 0.3 2 -- env PY=${PY} bash -c 'set -e; D=design/checks/1018_kazoe; O=${N}/N-1018-k24; test ! -e "$O"; "$D/hashiru.sh" wrap 24 2 "$O"; "$PY" crest/step/setups/stop_tau_h4/check24.py "$O" > "$O/onaji.txt"; "$PY" "$D/matome.py" "$O" > "$O/hyou.md"'
cd ${T} && ${L} run N-1018-k36 0.9 3.5 -- env PY=${PY} bash -c 'set -e; D=design/checks/1018_kazoe; O=${N}/N-1018-k36; test ! -e "$O"; "$D/hashiru.sh" wrap 36 2 "$O"; "$PY" "$D/kurabe.py" record "$O" ${A}/cstop/runs/n36 > "$O/onaji.txt"; "$PY" "$D/matome.py" "$O" > "$O/hyou.md"'
```

終わったら `onaji.txt` を見て、0 で終わった時だけ `hyou.md` を読む。

## スレッドと版の根拠

- 2 スレッド。残してある n24・n36 の起こしの台本 `${A}/cstop/c1.sh` の字：`SHIFT=0 ./run.sh $1 2 tac.py runs/n$1` と `go 24 & go 36 & wait`。`run.sh` は `OPENBLAS_NUM_THREADS=$2 OMP_NUM_THREADS=$2`。`REPRODUCE.md`：「元の走りはスレッド 2 で流した物と同じビットになる」。
- 元の走りは Python 3.13.5・numpy 2.5.5・scipy 1.18.1。共有の仮想環境も同じ版（`dist-info` の名で見た。起動していない）。

## 照らしの相手

- 24：`check24.py` の中の表（`check24.py` の SHA-256 `3d19b258f4eac3578cca48e59dd25f37ddc03296e3f53c20fff7bdcb4009bbeb`）。
- 36：`${A}/cstop/runs/n36`（`log` と `s_*` 55・`st_*` 54。`log` の SHA-256 `5ca035788a6d9023bdbc57e04429f8d5d14fe7cc4cfa95f868b4254a52d5bf38`）。1 行めの `tac.py`（鍵の名は `ta.py`）と `stop.py` の SHA-256 は、この木の物と同じ。
- 名の同じ `${A}/ta/runs/n36` は停止の線の無い前の版なので使わない。V の木に在る n36 は状態 4 本だけで `log` が無いので使えない（`kurabe.py record` は状態の名の組が同じ事を条件にする）。

## SHA-256（流す台本と読みの字）

| ファイル | SHA-256 |
| --- | --- |
| `kami.md`（読みの字） | `1be868d39809cf6928ef59c9cede02616e0f66be6f078591d657122158f8a712` |
| `kazoe.py` | `3b1c1217ba2ddb2c3071d2c29483b3cddc3e438d39c4c8566240f4657152e996` |
| `matome.py` | `e35c02429104f217960122463ed1e0a907192530bdf2a004fc7dde749bc7c03e` |
| `kurabe.py` | `e241ac919cd23e50122bc03254f38e7ac1f7a0d3eec64cbb666315a6c1cc634c` |
| `hashiru.sh` | `7d6ad1e392bcc289036d8808f9162526d36c374b908d8307f0fb9fb2581ba861` |
| `env.sh` | `efc9e6bf347fc16921d448583f522812ae055d90a870a170e1c9f5b14d1fff09` |
| `cut.py` | `a1b7766731a468ce65b6a7f8e25bf037c5c279aeb4d0d343a9dc3cc032ceb437` |
| `tac.py` | `23f687a96cba62df17b096133768337538774e97d0f64a8b057e4314870b83e2` |
| `stop.py` | `fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709` |

## 見積もり

予約はコア時間 0.3 と 0.9（合わせて 1.2。上限 5）、メモリ 2 GB と 3.5 GB（1 本ずつ）。使う見込みは 0.15〜0.2 と 0.5〜0.65（`kami.md` の表の写し。元の記録の秒からの見込みで、今回は測り直していない）。

## 言えない事

- 上の 2 行は流していない（構文も実行では確かめていない）。
- 36 の照らしが通るかは分からない（残してある走りは、`fastA`・`fastpy`・`r3o2`・`r3r_d`・`r2space` の字が main と違う）。
- 元の走りの Python の版は、起こしの台本が指す仮想環境の今の中身で見た。走った時の版は記録に無い。
