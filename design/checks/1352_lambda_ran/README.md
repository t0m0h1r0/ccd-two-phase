副：N 計算の副（票 #1352 の判じの台本と対照。版 6）
枝：n/1352-lambda-ran（下書き。commit・push していない）
先に見た物：紙 kami.md の版 6（同じ置き場）の「先に見た物」と同じ

# #1352 の判じの流し方（版 6）

**版 6 の `taisho1352.py` は主 N が 1 度流して 53 のうち 53 が通った**（結果は `taisho1352_kekka.json`。1 歩の CPU 1.40 秒、3840 歩で 1.49 コア時間の目安）。`hanji1352.py` の判じの道（走りを開く道）は流していない。`JUDGE_FIXED` は False で、値は開いていない。

| 物 | 中身 |
| --- | --- |
| `kami.md` | 紙（版 6）。線と対照の正本は 5 節と 7 節 |
| `hanji1352.py` | 読む所・`d_m`・歩ごとの数・`judge()`（表の 10 行）・語の数え |
| `taisho1352.py` | 5.5 の対照 1〜7（2 組）・平行移動・`d_m` の別の組み方・読む所と走りの語・1 歩の時間。判じは `hanji1352.judge()` を直接呼ぶ |

## 置き場
`hanji1352.py` は、リポジトリの `design/checks/1352_lambda_ran/` に置いて使う（そこから 3 つ上の `tools/ops/open_gate.py` を読み、自分の字を固定の版の同じ道と照らす）。`taisho1352.py` は `hanji1352.py` と同じ所に置く。

## 流す命令の形（台帳を通す。起こすのは主）
版 5 で主 N が対照を流した形（`env.sh` は通していない。python は走りと同じ 943 の計器の venv）：

```bash
bash <台帳の入口> run taisho1352.py .1 2 -- bash -c 'ulimit -v 2097152 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 timeout 900 <python> -E -s -B "$0" --ki <7b53d457 の木> --out <新しい置き場>' <この置き場>/taisho1352.py
```

判じ（紙の「開く手順」の 1〜6 の後だけ。1 回）。この形は流して確かめていない。

```bash
D=<リポジトリ>/design/checks/1352_lambda_ran
# 新しい shell で。ulimit -v と ulimit -t を置く
unset PYTHONPATH; source <木>/crest/step/env.sh theoremA 24 1
export PYTHONPATH=<木>/crest/step/setups/stop_tau_h4:<木>/design/checks/980_dai:$PYTHONPATH OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd <木> && "$PY" $D/hanji1352.py --ki <木> --oya64 <64 点の置き場の親> --oya256 <256 点の置き場の親> --kotei <固定の版 40 桁> --out <出>/hanji
```
- `<木>` は `7b53d457` の worktree（`242c7efd` の commit も引ける clone）。`<出>` は木の外で `/tmp` でない場所。
- 走りは `<親>/<走りの名>/` を見る。この形かは確かめていない（置き場を見ていない）。
- 主が「読み終えた」を確かめられない走りは `--akenai 名,名`。
- `env.sh`・`envgate.py` の中は読んでいないので、この台本に通るかは分からない。

## 出る物
- `hanji1352.json`：走りごとの語、終わりの語、居た・居ないの歩の数、訳ごとの数、「居ない」「未判定」の歩の番号と版。
- `hanji1352_dm.json`：表を当てた歩ごとの順と、紙の 5.6 の量。
- `taisho1352.json`：対照ごとの通り・落ちと数、台本 2 つの SHA-256、1 歩の時間。

## 確かめていない事
- 構文、読み込み、対照が通る事。
- `make_c` の 0 番の係数から半径を取る形、組 2 で `c₁` の根が在る事、対照 6 が組 2 でも順 2 に落ちる事。
- 対照 7（`1 + 10⁻⁶` 倍）が順 4 に落ちる事（手の大きさの見積もりは紙の 5.5）。
- 道具の対照の相対の線 10⁻⁸ が通る大きさか。
- 頭の `sha256` の名と台本の表が合うか。合わなければ全部が「未判定（版）」に落ちる。
- `st_kkk.npz`・`s_kkk.npz` の番号と置き場の形が、実物と合うか。
- 時間とメモリ。
- 台本が止まった時は、例外の型と行の番号だけを出す。走り 1 本の途中で止まると、出力の JSON は書かれない（画面の走りごとの行は残る）。
