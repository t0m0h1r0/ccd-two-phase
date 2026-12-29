副：V-980-mihari（台本 1 本と試し、副 1 人）。項 6 は V-980-mihari-kou6（別の副 1 人）
枝：v/980-mihari。項 6 は v/980-mihari-kou6（起点 `c8c99165`）
先に見た物：固定の表 `f02234a8`（Wh_256・B_256）・`ea294080`（G7_256）・`ec57618c`（W_light_256）、元の表と補い（`7ecab963`・`8ac83410`・`696c4238`・`2032a2a4`・`1d153bfa`・`b8b83508`）、走りの台本の字（`1ac5b366`・`origin/n/980-dai` の `980_dai/`、`dc1ac14d` の `tameshi_dougu980.py`、`crest/step` の `stop.py`・`ts.py`・`ts_gate.py`、`8447b7bf` の `s48980.py`）、確かめの紙 `4de63459` の `KAKUNIN.md`、#980 の 8194801811・8173613033・8195009317・8195448187（8195477518 の中身は主から受けた）・8199425805・8199673502。目に入った値：表と投稿と台本の字が引く流す前の数と公開済みの数。走りの記録・状態・値、読みの台本、突き合わせの記録、8173596789 は開いていない。項 6 の副が見た物：#980 の 8200976562、この場所の 3 つ、読みの台本 a `6fc0be5c`・b `e052a9c3` の始めの状態を照らす所、突き合わせの `02414668` の `kazoe_wh.py`・`kazoe_tomo.py`・README と `awase_wh.py` の作り物の所、`1ac5b366` の `run980.py` の `y1` を書く所。走りの記録・状態・値は開いていない

# #980 の形の見張り

**結論**：台本と試しを書いた。**どちらも流していない。** 出すのは、走りの名と「きれい」か外れた項の番号だけ。値も SHA も例外の字も出さない。走りの置き場には書かない。

**項 6 を足した（8200976562。重い滴の W だけ）。足した版も流していない。** 軽い滴の W・B・G7 の道は替えていない（項 6 は `--kumi Wh` の時だけ通る）。

（手違い 1 つ：最初の版を書いている途中で、中身が空の `python3` を 1 回起こした。計算はしていない。直しの回では `python` を起こしていない。）

## 命令

```
python design/checks/980_mihari/mihari980.py --kumi Wh|B|G7|Wl1 --oki OUT --ban 40桁 \
  --sha r3t.py=64桁 --sha r3r_d.py=64桁 --sha r3o2.py=64桁 --sha r2move.py=64桁 \
  [--yuka 名=その走りの置き場 … --yuka-ban 40桁 [--yuka-sha NAME=64桁 …]] [--repo 版を読むリポジトリ]
python design/checks/980_mihari/tameshi_mihari980.py 空の置き場
```

| 引数 | 中身 |
| --- | --- |
| `--kumi` | `Wh`（12 本）・`B`（2 本）・`G7`（14 本。段 1 の 4 本を含む）・`Wl1`（軽い滴の段 1 の `W_l_24_1`・`W_l_36_1`。本物の形の照らし用。床は見ない） |
| `--oki` | 走りの置き場。`OUT/hon/<名>/` を読む |
| `--ban` | 流した版。台本の SHA-256 と数の紙の `hyou` をこの版から取る |
| `--sha` | 読まない 4 つの SHA-256。`git cat-file blob 版:crest/step/<名> \| sha256sum`（中は表示されない）。頭に在る名の分が無ければ項 1 |
| `--yuka` | 床の走りの名と、その走りの置き場（走りの名まで）。`Wh` は `S0_h_48_1=…` か `S0_h_24_1=…` を 1 つ、`B` は `P0_l_36_1=…` と `P0_h_36_1=…` の 2 つ、`G7`・`Wl1` は付けない。違えば引数の誤り。台本は選ばず、探し直さない。置き場が無ければ項 5 |
| `--yuka-ban` | 床の走りを流した版。`--yuka-sha` が無ければ `--sha` を使う |

出力は 1 走り 1 行（タブ区切り）。床は `名<TAB>床<TAB>…` で、外れた時は `5,…`（後ろは床の走りで外れた 1〜4）。項 6 は、満たさない位置の 4 本の全部に `6` が付く（ほかに外れた項が在れば `4,6` など）。差の値は出さない。符号は 0 全部きれい、4 きれいでない走りが在る、2 引数の誤り。

## どの走りが本当の床か（固定の表と走りの台本の字。読みの台本は見ていない）

| 組 | 床の走り | 置き場の形 | 出どころ |
| --- | --- | --- | --- |
| `Wh` | 値を開く commit の時に読める `S0_h_48_1` が在ればそれ、無ければ `S0_h_24_1`。**どちらかは開く前に書き、後で替えない**。`S0_l` で代えない | `S0_h_48_1` は `s48980.py` の OUT の下の `hon/S0_h_48_1`。`S0_h_24_1` は `dan980.py` の段 1 の OUT の下の `dan1/S0_h_24_1` | `980_LINES_WH.md`（`8ac83410`）3.3 節、`980_LINES_Wh_256.md` 4 節、`s48980.py`（`8447b7bf`）、`dan980.py` |
| `B` | `P0_l_36_1`・`P0_h_36_1` | G7 の OUT の下の `hon/` | `980_LINES_B_256.md` 2 節、`980_LINES_B.md` 3.3 節、`g7980.py` |
| `G7`・`Wl1` | 見ない | | |

`S0_h_48_1` が済んでいるかは見ていない。使う走りは、開く前に書いた物を引数に写す。

## 各項で見た欄と、出どころ

| 項 | 見た物 | 出どころ |
| --- | --- | --- |
| 1 | 行の並びが `head, lines`。または同じ 2 組 `head, lines, head, lines`（G7 の段 1 の 4 本は 1 組だけ） | 8194801811、8195009317、`run980.py` の `main` |
| 1 | 頭の欄はちょうど：`name kind drop pos kazu hyou notes ten kn U N Nc M r rL rH muL muH theta NTH WT WL SGM R center T tau force load CQ DEEP start_sha256 sha256` | `run980.py` の `head` |
| 1 | `hyou` ＝ 固定の表の SHA-256 で、流した版の `kotei980.json`・`kotei_wb980.json` の欄とも同じ | 各表、`kotei980.py` |
| 1 | `ten`（256、S0 は 64）と、格子・歩・時刻・物性・流れ・中心 | 各表の 1・2 節、`kotei980.py` の `bussei` |
| 1 | `sha256` の名はちょうど 17 個（`run980.py kotei980.json start145.py kotei980.py mondai980.py nami980.py kn980.py stop.py fastA.py fastpy.py r3t.py r3o2.py r3r_d.py r2space.py r2move.py r3g.py theta.py`）で、全部が流した版のファイルと同じ。`notes` は `W_h`・`B` が `wb980` の 3 つ、ほかは空 | `run980.py`、`wb980.py` |
| 1 | `start_sha256` ＝ `s_000.npz` の `c1`。`Wh` は同じ位置の 4 本で同じ | `run980.py` |
| 2 | 全部の行が読め、同じ鍵の重なりが無く、終わりに改行。`"died"` が無い。`rec.k` が 0〜M を順に 1 つずつ。`done` が 1 つで最後。型は `head lines rec resumed paused done` だけ。`resumed`・`paused` の歩は直前の歩 | `run980.py` の `main`・`old` |
| 3 | 全部の行の数が有限で、`rec` に `null` が無い（例外は下の 1・2 だけ） | 8194801811、8195448187、8195477518 |
| 3 | 歩 0：`E area mass_L mass_H u_rho umax_L umax_H dumax_L dumax_H kin_U surf_U n_own`、波は `dG dw_L dw_H` | `run980.py` の `more`、`dan980.py` の `YO` |
| 3 | 歩 1〜：上に加えて `cells stop kn E_step work dsurf q_mid q_end resid bad_w step_secs step_cpu smin_all W_kappa rss_GB secs` | `run980.py`、`kumu980.py`、`dan980.py` |
| 3 | `stop`：ちょうど `curve solve theta map curve_it theta_it`。`E_step`：`before after visc` | `stop.py`、`kumu980.py` |
| 3 | `kn` はちょうど `work_s work_e dual_s dual_e abs_work_s abs_work_e drop dA mu L0 L1 sg before after abs_visc abs_force n_pts n_curve ndof secs cpu rss_up_GB`。力が無く流れの在る走り（P）は `U work_s_U work_e_U sum_s_U sum_e_U before_U after_U` も | `kn980.py` の `grab` |
| 3 | `done`・`paused`：`secs cpu peak_GB E_next` | `run980.py` |
| 3 | 歩 1〜M の全部で、`rec` の欄の組（入れ子の鍵も）が同じ。歩 0 の欄の名は歩 1 にも在る | 主の指示（確かめの指摘 4） |
| 3 | `bad_w` ＝ 0 | 8194801811 |
| 3 | `lines`：`curve = min(1e-13 R, .01 u)`、`solve = .01 u`、`theta = .01 u/(2√(2πR))`、`map = min(8.9e-16, .01 u)`、`u = tau/N^4`、`CQ = .01` | `stop.py` の `line` |
| 3 | `cells`：歩 0 は 0。`rec[k]` ＝ `s_k` の `cells`。W は全部 0。B・P・S0 は、`s_{k-1}` の `c1` の平均から `j = round((m − .5)N)`、`max\|j\| ≥ N//8` なら `j` を足す | `run980.py` の `home`、`wb980.py` |
| 3 | `gate.jsonl`：歩が `1, 10, 20, …, M`。欄は `k grad grad_y0 q m eta kappa s st area gap gapmax omega qend W_kappa ratio`。全部有限、改行で終わる | `gate980.py`、`ts_gate.py` の `one`、`dan980.py` |
| 4 | ファイルの組がちょうど `s_000`〜`s_M`（`c1 y1 cells`）と `st_001`〜`st_M`（`cm ym t` のちょうど 3 つ）。読めて有限。`c1`・`cm` の長さは `Nc`、`y1`・`ym` は `kn.ndof`。`t` の形（長さ・型）は字に無いので、空でない有限な数（か数の配列）とだけする | `run980.py` の冒頭の字と `save`、8195009317。`st_*` の 3 つの鍵は 8199425805（P 統括が `crest/step/r3o2.py` の `stage` の行を引く。説明の字は `cm, ym` の 2 つ。台本の書き手の副は `r3o2.py` を開いていない） |
| 5 | 床の走りに 1〜4。表は S0 が `980_LINES.md`（`f3e581bf`、`ten` 64）、P0 が `ea294080` | Wh・B の表 |
| 6 | `Wh` だけ。`s_000.npz` の `c1` の SHA-256 が、同じ滴・格子・位置（名から取る。位置 1・2・3 の 4 本ずつ）の全部の対で同じ。`y1` の長さが同じで、`max\|Δy1\| / max(max\|y1\|, 1) ≤ 1e-10`（SHA-256 が同じなら差は 0 なので、別に見ない） | 8200976562、読みの台本 a の `hajime_wakare`・b の `cross`、`run980.py` の `save(… s_000.npz, c1, y1, cells)` |

## 字で決まらなかった所と、倒した側

| # | 所 | 倒した側 |
| --- | --- | --- |
| 1 | 波 W の比の欄（P 統括 8195477518。8195448187 の 2 の 7 つから替わった） | **6 つを名で**：`e_L e_H st_L st_H st11_L st11_H`。`W` の走り（`W_h`・`W_l`）の `rec` の直下で、有限でも有限でなくてもよい（NaN・±Infinity）。`st_K` は有限を求め、有限でなければ項 3。`null` は項 3。在る事は求めない（欄の組が歩で同じ事は見る）。引数では足せない |
| 2 | 床の S0（始めの速度 0。同 1 で決まった） | S0 の走りだけ、名で 7 つ（`sat e_L e_H st_L st_H st11_L st11_H`。8195448187 の 1、8199673502）は有限でなくてよい。`dual_s`・`dual_e`・`stop.*`・`E_step.visc`・`area`・`mass_*`・`E`・`st_K` は有限を求める。P・B には移さず、W に `sat` は許さない |
| 3 | `crest/step` が作る `rec` の欄の一覧は、読まない 4 つの側に在る | 知らない欄は、有限で、歩 1 からの組が同じなら認める。作りが歩で欄を替えるなら、正しい走りも項 3 |
| 4 | `smin_all` などに、走りの作りから NaN が入るかは、読まない 4 つの中は言えない | 項 3 にする |
| 5 | 読まない 4 つの SHA-256 | 台本は開かず、引数で受ける |
| 6 | 門の記録は「状態」でなく、項の字にも名が無い | 走りの流れが書く記録として項 3 |
| 7 | 頭 2 本の形 | `head, lines, head, lines` だけ。`head, head, lines` は項 1 |
| 8 | 始めの状態が「流した版」に合うか | 版から作り直さない（計算が要る）。照らすのは曲線 `c1`（頭と `s_000`）と、`Wh` の同じ位置の 4 本の間の `c1`・`y1`（項 1・6）だけ。`Wl1`・`B`・`G7` の `y1` は有限かだけ |
| 9 | 余りの状態、書きかけの `*.tmp.npz` | 項 4 |
| 10 | B の床 | `P0` の 2 本だけ。B の表の「W との差」の `W_*_48_1` は床でないので見ない |
| 11 | `home` でずらせない時（`shift` が `None`） | `max\|j\| < N//8 + 2` なら、ずらさない形も認める |
| 12 | 流していない走り | `1,2,3,4`（壊れた走りと同じ。`G7`・`Wh` は、段 2 の前に通すと段 2 の分がこうなる）。`Wh` は項 6 も付く（下の 14） |
| 13 | 項 6 の割る数の `max\|y1\|` が、2 本のどちらか（a は大きい方、b は小さい方） | 小さい方（比が大きくなる、狭い側）。比べるのは 4 本の全部の対で、始めの 1 本との差だけにしない |
| 14 | 項 6 で、始めの状態の読めない・無い走りが在る位置 | 満たさない側：その位置の 4 本に項 6。a・b は読めた走りの間だけを比べる。`y1` が有限な実数の 1 列でない時も同じ。読めない走りは項 4 でも外れるので、開く・開かないは替わらない。**4 本がそろう前に通すと、済んだ走りにも項 6 が付く**（差が在るという意味ではない） |
| 15 | 項 6 の「始めの曲線」に、頭の `start_sha256` も入れるか | `s_000` の `c1` だけ。頭と `s_000` の違い、頭どうしの違いは、前からの項 1 が見る（残した）。曲線が頭ごと違う位置は `1,6` |
| 16 | 項 6 を付ける走り | 満たさない位置の 4 本の全部（「その位置は全部 INVALID」に合わせる）。どの 1 本が違うかは出さない |

## 見ていない事
- 本物の走りの形に合うかは、1 本も照らしていない。欄の型は台本の字からの読み。
- `deguchi.json`・`hajime.json`・`bn.json`、`crest/step` の木と (あ) の条件、`stop ≤ lines`・面積の比（これは形でなく結果）。
- 版を読む `git` の口は、試しでは偽物に差し替える。本物の口は試していない。
