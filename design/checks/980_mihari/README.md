副：V-980-mihari（台本 1 本と試し、副 1 人）
枝：v/980-mihari
先に見た物：固定の表 `f02234a8`（Wh_256・B_256）と `ea294080`（G7_256）、元の表と補い（`7ecab963`・`8ac83410`・`696c4238`・`2032a2a4`・`1d153bfa`・`b8b83508`）、走りの台本の字（`1ac5b366`・`origin/n/980-dai` の `980_dai/`、`dc1ac14d` の `tameshi_dougu980.py`、`crest/step` の `stop.py`・`ts.py`・`ts_gate.py`）、#980 の 8194801811・8173613033・8195009317。目に入った値：表と投稿と台本の字が引く流す前の数と公開済みの数。走りの記録・状態・値、読みの台本、突き合わせの記録、8173596789 は開いていない

# #980 の形の見張り

**結論**：台本と試しを書いた。**どちらも流していない。** 出すのは、走りの名と「きれい」か外れた項の番号だけ。値も SHA も例外の字も出さない。走りの置き場には書かない。

（手違い 1 つ：書いている途中で、中身が空の `python3` を 1 回起こした。計算はしていない。）

## 命令

```
python design/checks/980_mihari/mihari980.py --kumi Wh|B|G7 --oki OUT --ban 40桁 \
  --sha r3t.py=64桁 --sha r3r_d.py=64桁 --sha r3o2.py=64桁 --sha r2move.py=64桁 \
  [--yuka OUT --yuka-ban 40桁 [--yuka-sha NAME=64桁 …]] [--repo 版を読むリポジトリ]
python design/checks/980_mihari/tameshi_mihari980.py 空の置き場
```

| 引数 | 中身 |
| --- | --- |
| `--kumi` | `Wh`（12 本）・`B`（2 本）・`G7`（14 本。段 1 の 4 本を含む） |
| `--oki` | 走りの置き場。`OUT/hon/<名>/` を読む |
| `--ban` | 流した版。台本の SHA-256 と数の紙の `hyou` をこの版から取る |
| `--sha` | 読まない 4 つの SHA-256。`git cat-file blob 版:crest/step/<名> \| sha256sum`（中は表示されない）。頭に在る名の分が無ければ項 1 |
| `--yuka` | 床の走りの置き場。`Wh` は S の OUT（`OUT/dan1/S0_h_48_1`、置き場が無ければ `S0_h_24_1`）、`B` は G7 の OUT（`OUT/hon/P0_{l,h}_36_1`） |
| `--yuka-ban` | 床の走りを流した版。`--yuka-sha` が無ければ `--sha` を使う |

出力は 1 走り 1 行（タブ区切り）。床は `名<TAB>床<TAB>…` で、外れた時は `5,…`（後ろは床の走りで外れた 1〜4）。符号は 0 全部きれい、4 きれいでない走りが在る、2 引数の誤り。床の引数が無い `Wh`・`B` は、床を `5,1,2,3,4` とする。

## 各項で見た欄と、出どころ

| 項 | 見た物 | 出どころ |
| --- | --- | --- |
| 1 | 行の並びが `head, lines`。または同じ 2 組 `head, lines, head, lines`（G7 の段 1 の 4 本は 1 組だけ） | 8194801811、8195009317、`run980.py` の `main` |
| 1 | 頭の欄はちょうど：`name kind drop pos kazu hyou notes ten kn U N Nc M r rL rH muL muH theta NTH WT WL SGM R center T tau force load CQ DEEP start_sha256 sha256` | `run980.py` の `head` |
| 1 | `hyou` ＝ 固定の表の SHA-256 で、流した版の `kotei980.json`・`kotei_wb980.json` の欄とも同じ | 各表、`kotei980.py` |
| 1 | `ten`（256、S0 は 64）と、格子・歩・時刻・物性・流れ・中心 | 各表の 1・2 節、`kotei980.py` の `bussei` |
| 1 | `sha256` の全部と `notes.wb980` が、流した版のファイルと同じ | `run980.py`、`wb980.py` |
| 1 | `start_sha256` ＝ `s_000.npz` の `c1`。`Wh` は同じ位置の 4 本で同じ | `run980.py` |
| 2 | 全部の行が読め、同じ鍵の重なりが無く、終わりに改行。`"died"` が無い。`rec.k` が 0〜M を順に 1 つずつ。`done` が 1 つで最後。型は `head lines rec resumed paused done` だけ。`resumed`・`paused` の歩は直前の歩 | `run980.py` の `main`・`old` |
| 3 | 全部の行の数が有限で、`rec` に `null` が無い | 8194801811 |
| 3 | 歩 0：`E area mass_L mass_H u_rho umax_L umax_H dumax_L dumax_H kin_U surf_U n_own`、波は `dG dw_L dw_H` | `run980.py` の `more`、`dan980.py` の `YO` |
| 3 | 歩 1〜：上に加えて `cells stop kn E_step work dsurf q_mid q_end resid bad_w step_secs step_cpu smin_all W_kappa rss_GB secs` | `run980.py`、`kumu980.py`、`dan980.py` |
| 3 | `stop`：`curve solve theta map`（ほかは `curve_it theta_it` だけ）。`E_step`：`before after visc` | `stop.py`、`kumu980.py` |
| 3 | `kn` はちょうど `work_s work_e dual_s dual_e abs_work_s abs_work_e drop dA mu L0 L1 sg before after abs_visc abs_force n_pts n_curve ndof secs cpu rss_up_GB`。力が無く流れの在る走り（P）は `U work_s_U work_e_U sum_s_U sum_e_U before_U after_U` も | `kn980.py` の `grab` |
| 3 | `done`・`paused`：`secs cpu peak_GB E_next` | `run980.py` |
| 3 | `bad_w` ＝ 0 | 8194801811 |
| 3 | `lines`：`curve = min(1e-13 R, .01 u)`、`solve = .01 u`、`theta = .01 u/(2√(2πR))`、`map = min(8.9e-16, .01 u)`、`u = tau/N^4`、`CQ = .01` | `stop.py` の `line` |
| 3 | `cells`：歩 0 は 0。`rec[k]` ＝ `s_k` の `cells`。W は全部 0。B・P・S0 は、`s_{k-1}` の `c1` の平均から `j = round((m − .5)N)`、`max\|j\| ≥ N//8` なら `j` を足す | `run980.py` の `home`、`wb980.py` |
| 3 | `gate.jsonl`：歩が `1, 10, 20, …, M`。欄は `k grad grad_y0 q m eta kappa s st area gap gapmax omega qend W_kappa ratio`。全部有限、改行で終わる | `gate980.py`、`ts_gate.py` の `one`、`dan980.py` |
| 4 | ファイルの組がちょうど `s_000`〜`s_M`（`c1 y1 cells`）と `st_001`〜`st_M`（`cm ym`）。読めて有限。`c1`・`cm` の長さは `Nc`、`y1`・`ym` は `kn.ndof` | `run980.py` の冒頭の字と `save`、8195009317 |
| 5 | 床の走りに 1〜4。表は S0 が `980_LINES.md`（`f3e581bf`、`ten` 64）、P0 が `ea294080` | Wh・B の表 |

## 字で決まらなかった所と、倒した側

| # | 所 | 倒した側 |
| --- | --- | --- |
| 1 | **流れ 0 の相の比の欄は、8194801811 では「6 つ」、台本の試しの字では 7 つ**（`e_L e_H st_L st_H st11_L st11_H st_K`。`tameshi_dougu980.py`。欄の名は主から受けた） | 7 つを、`W_h` の走りの `rec` の直下で、`+Infinity` だけ許す。NaN・`-Infinity`・`sat` は項 3。在る事は求めない |
| 2 | 床の S0 も流れ 0 だが、W の走りではない | S0 には例外を当てない。**S0 の記録にこの欄の Infinity が在れば、床が項 3 になり、W の床は「きれいでない」になる。流す前に決めが要るかもしれない** |
| 3 | `rec` の欄のうち `crest/step` が作る物の一覧は、読まない 4 つの側に在る | 知らない欄は、有限なら認める。頭・`kn`・`lines`・終わりの行は、欄の組をちょうどで見る |
| 4 | `smin_all` などに、走りの作りから NaN が入るかは確かめていない（`patch_sparse.py` の形は NaN を書く。980 の走りが通る字は、見た範囲に無い） | 項 3 にする。全部の走りが項 3 になったら、ここを疑う |
| 5 | 読まない 4 つの SHA-256 | 台本は開かず、引数で受ける |
| 6 | 門の記録は「状態」でなく、項の字にも名が無い | 走りの流れが書く記録として項 3 |
| 7 | 頭 2 本の形 | `head, lines, head, lines` だけ。`head, head, lines` は項 1 |
| 8 | 始めの状態が「流した版」に合うか | 版から作り直さない（計算が要る）。頭と `s_000`、`Wh` の同じ位置の 4 本で照らすだけ |
| 9 | 余りの状態、書きかけの `*.tmp.npz` | 項 4 |
| 10 | S0 の 48 と 24 | 48 の置き場が在れば、きれいでなくても 24 へ移らない |
| 11 | B の床 | `P0` の 2 本だけ。B の表の「W との差」の `W_*_48_1` は床でないので見ない（`Wh` の組で見る。`W_l` は見ない） |
| 12 | `home` でずらせない時（`shift` が `None`） | `max\|j\| < N//8 + 2` なら、ずらさない形も認める |

## 見ていない事
- 本物の走りの形に合うかは、1 本も照らしていない。欄の型は台本の字からの読み。
- `deguchi.json`・`hajime.json`・`bn.json`、`crest/step` の木と (あ) の条件、`stop ≤ lines`・面積の比（これは形でなく結果）。
- 版を読む `git` の口は、試しでは偽物に差し替える。本物の口は試していない。
