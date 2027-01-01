副：N 計算の副（票 #1352 の判じの台本と対照）
枝：n/1352-lambda-ran（下書き。commit・push していない）
先に見た物：紙 kami.md の版 5（同じ置き場）、V_1352b.md、1310_sute_jotai の台本と README

# #1352 の判じの流し方

**`taisho1352.py` は主 N が 1 度流して 32 のうち 32 が通った**（結果は `taisho1352_kekka.json`。1 歩の CPU 1.30 秒、3840 歩で 1.39 コア時間の目安）。**`hanji1352.py` の判じの道は流していない。** 値は開いていない。**判じの式は未固定（T の版 2 と V の判定の後）。`judge()` は呼ぶと止まり、判じの台本は走りを開かずに止まる。**

主 N が流した命令（`env.sh` は通していない。python は走りと同じ 943 の計器の venv）：

```bash
bash <台帳の入口> run taisho1352.py .1 2 -- bash -c 'ulimit -v 2097152 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 timeout 900 <python> -E -s -B "$0" --ki <7b53d457 の木> --out <新しい置き場>' <この置き場>/taisho1352.py
```

| 物 | 中身 |
| --- | --- |
| `kami.md` | 紙（版 5） |
| `hanji1352.py` | 読む所・`d_m`・歩ごとの数・語の数え。判じの `judge()` は未実装 |
| `taisho1352.py` | 判じの式に依らない対照（作った曲線と偽のファイル）と、1 歩の時間 |

## 置き場
`hanji1352.py` は、リポジトリの `design/checks/1352_lambda_ran/` に置いて使う（そこから 3 つ上の `tools/ops/open_gate.py` を読み、自分の字を固定の版の同じ道と照らす）。`taisho1352.py` は `hanji1352.py` と同じ所に置く。

## 流す命令の形（台帳を通す。起こすのは主）
形は `1310_sute_jotai/README.md` の 5 節を写した。`env.sh`・`envgate.py` の中は読んでいないので、この台本に通るかは分からない。台帳の命令の形は、台帳の道具の字に従う（この副は開いていないので、ここに書かない）。

`<木>` は `7b53d457` の worktree（`242c7efd` の commit も引ける clone）。`<出>` は木の外で `/tmp` でない場所。

```bash
D=<リポジトリ>/design/checks/1352_lambda_ran
# 新しい shell で。ulimit -v と ulimit -t を置く
unset PYTHONPATH; source <木>/crest/step/env.sh theoremA 24 1
export PYTHONPATH=<木>/crest/step/setups/stop_tau_h4:<木>/design/checks/980_dai:$PYTHONPATH OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# 1. 対照（走りの置き場は渡さない）。OUT は新しい置き場
cd <木> && "$PY" $D/taisho1352.py --ki <木> --out <出>/taisho
# 2. 判じ（judge() を書き、JUDGE_FIXED を True にして固定し、許しの行が main に入った後だけ。1 回）
cd <木> && "$PY" $D/hanji1352.py --ki <木> --oya64 <64 点の置き場の親> --oya256 <256 点の置き場の親> --kotei <固定の版 40 桁> --out <出>/hanji
```
- 走りは `<親>/<走りの名>/` を見る。この形かは確かめていない（置き場を見ていない）。
- 主が「読み終えた」を確かめられない走りは `--akenai 名,名`。
- `envgate.py` を通す形にするなら、`--case` の値が要る（1310 の README の形）。`d_m` は密度・粘性に依らないので台本は 1 設定で 12 本を読むが、`envgate.py` が何を求めるかは未確認。

## 出る物
- `hanji1352.json`：走りごとの語、終わりの語、居た・居ないの歩の数、訳ごとの数、「居ない」「未判定」の歩の番号と版。
- `hanji1352_dm.json`：歩ごとの `a = A(d_m)`、(a)・(b)・(b′)・(c)（紙の 4 節。線は未固定）。
- `taisho1352.json`：対照ごとの通り・落ちと、1 歩の時間、3840 歩の掛け算の目安。

## 確かめていない事（書いた時の並び。対照が通った所は、作った曲線の上では動いた）
- 構文、読み込み、対照が通る事。
- `import fastA, r3t` だけで関数が読めるか（`r3t.py`・`r3r_d.py` は読んでいない。画面の出力は捨てる形にした。環境の変数が要れば止まる）。
- `r3o2.py` の差し替えが効く事（台本は関数の名 `curve_ops_w` を見る）。
- `RM.make_c`・`RM.area_newton` の引数の形（字の当たる行から）。
- 道具の対照の相対の線 10⁻⁸ が通る大きさか。外向きの法線 `−iX′` の向きが作った曲線で合うか。
- `curve_ops` をもう 1 度呼んで返しの 4 番目と 6 番目を `∇A`・`Phi` と読む事（`r3o2.py` の `curve_ops_w` の字から）。
- 頭の `sha256` の名と、台本の表（17 の名）が合うか。合わなければ全部が「未判定（版）」に落ちる。
- 固定の表の鍵（S は `hyou.SM`、M4 は `hyou.M4`）は、`kotei980.py` の `hyou` の字から。
- `st_kkk.npz`・`s_kkk.npz` の番号と置き場の形が、実物と合うか。
- 時間とメモリ。3840 回の空間の組み立ては重い見込みだが、測っていない。
- 台本が止まった時は、例外の型と行の番号だけを出す。走り 1 本の途中で止まると、出力の JSON は書かれない（画面の走りごとの行は残る）。
