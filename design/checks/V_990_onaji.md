副：V-990-onaji（1 人）
枝：v/990-onaji
先に見た物：対象の紙の全部（結論を含む）、`990_terashi.md`（`6bb38a00`）の語の検索で当たった行（「効くかを言えない所」、1 人目の表に触れる行を含む）、`docs/decisions.md`・`docs/now.md` の検索で当たった行（状況の語と、別の調べの傾きの数が入る）。#980 の走りの記録と値は開いていない

# 版の差の表（`design/checks/980_onaji/onaji.md`）の確かめ

## 判定：要修正
- `crest/step/` の字が 7 版で同じ、は成る。
- 抜けは 1 つ在る：**B の `home` は `wb980.py` が差し替えた物で、表の「触れる」に無い。**
- 「言えない事」の環境の変数の束は、起こす台本を読むと字のとおりでない。
- 項目 18 の字への当てはめは、**言えない**（指定の場所に字が見つからない）。

## 読んだ版
- 対象：枝の先 `89ea6356aaa87a15db90175b125f98bd51a78e21`（紙の blob `f915e518f37bddc9398273751ea0368c12ca84a5`）
- 照らした台本：`5334ba48f270fe6dbf234ce945dbfd43bd427d8a`
- 走りの版：`242c7efd8fe4379ca98ec1edf45500895c6a62a0`、`827f41410103afb1b12e9bae06619cd79c38b43e`、`8447b7bf1919a3bd4ec98f63eade618fbfc094cc`、`1ac5b3661cbaa6545c041132f07030537a9f6276`、`f14db4ffaba82f4ad487ba5900d69b877bec9f41`、`dfb52b5f117d8023c27ee6a910149877f54c8acd`
- main（docs）：`c6ccd1f4b8096ea07e2ca2b79d536ec532328716`

## (1) 木の識別：成る
`crest/step` は 7 版の全部で `ac216ce456f7f2872295358e4b956b1b650b760e`。`requirements/` の木も 7 版で同じ（`a08f536ac40f05aa63469a9c1027739ed5256456`。実際の環境は見ていない）。

## (2) 抜けと字

### 指摘 1（要修正）：B の `home`
- `run980.py` 32 行は `if MON.nami or …: return`。B も `MON.nami` を持つ（`mondai980.make` が波を作り、`wb980.py` が `Nagare` で包む）。`run980.py` の字だけでは、B で `home` は働かない。
- 働かせるのは `wb980.py` 31〜36 行の `home` と 37 行の `MO.make, Q.home = make, home`：B の時だけ `MON.nami` を一時 `None` にして `run980.home` を呼ぶ。`Nagare` は `CELLS` を読んで荷重の中心をずらし返す。
- 表の `wb980.py` の行は `make` と荷重だけを挙げる。

直し：
1. (い) の表に行を足す。「`wb980.py` の `home`（`Q.home` を差し替える）｜B では `MON.nami` を外して `run980.home` を呼ぶ。`run980.py` の字だけでは B は戻さない。ずらした数は `Nagare` の荷重の中心に入る｜B｜**触れる**（歩と歩の間）」
2. 「中心が N/8 セル以上動いたら、…`tac.py` には無い。」の行の「G7・B。」→「G7。B は `wb980.py` の差し替えを通して。」
3. 結論「**6 つの版どうしの差で、1 歩の計算に触れる物は、荷重（問題）の分だけ。**」→「**6 つの版どうしの差で、1 歩の計算に触れる物は、荷重（問題）の分と、B の `home`（`wb980.py`）。**」

### 指摘 2（要修正）：環境の変数
元の字：「`run980.py` の始めの照らしが止めるのは … `CQ`・`DEEP` は記録の頭に書くだけ、`NGCT`・`R2DROPN`・`XCROSS`・`FINALPROJ`・`R2ETA`・`NONORMAL`・`FQ` は照らしも記録もしない。これを決めるのは `env.sh` と、読んでいない `go980.sh`・`gowb980.sh`。`wb980.py` の頭の字は「環境の門が記録を書く」と言うが、働いたかは見ていない。」

読んだ字（`go980.sh`・`gowb980.sh`・`env.sh`・`envgate.py`）：
- `CQ DEEP TH SGM NONORMAL FQ …`（と `PYTHONPATH`）を `unset` してから、`env.sh theoremA` を読む。`env.sh` は `NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 CASE=tgs WT=mass PAD=1` を置く。
- その後で `RHO`・`RV`・`M`・`NTH`（`kotei980.env`）と `SHIFT=0`・`MKL_NUM_THREADS=1` を置く。
- `envgate.py --case` を通して流す。`NGCT`・`XCROSS`・`R2DROPN`・`FINALPROJ`・`R2ETA`・`NGQ`・`PAD` は決まった値でないと始めない。`CQ`・`DEEP`・`NONORMAL`・`FQ` などは、在れば始めない。通れば `<DIR>.<台本>.env.json` に値を書く。

直し（新しい字）：「`go980.sh`・`gowb980.sh` を通す走りは、`env.sh`（theoremA）の値に `RHO`・`RV`・`M`・`NTH`・`SHIFT=0` を重ね、`envgate.py` がほかの切り替えを照らして `<DIR>.<台本>.env.json` に書く（字の読み）。走りがこの入口を通った事と、記録の中身は見ていない。`run980.py` を直に呼べば、この照らしは掛からない。」
あわせて、(う) の `go980.sh`・`gowb980.sh` の行の「**中は読んでいない。**…｜分けない」→「環境を決めて `envgate.py` 経由で流す。`env.sh` の値との差は `RHO`・`RV`・`M`・`NTH`・`SHIFT=0`・`MKL_NUM_THREADS=1`｜数と道具」。

### 指摘 3（小）：版の差のファイルの並べ残し
(う) は版の間で替わるファイルの全部を並べていない。無い物：`chi3980.py`、`utsusu980.py`、`w_chi980.json`、`tameshi*`、`terasu_*`、`*.md`。1 歩の道（`run980`／`wb980 … run`）の `import` には出てこない。`chi3980` は `wb980.py` の `chi3` だけが読む。
直し：(う) に 1 行「数える道具・試し・照らし・紙（`chi3980.py`・`utsusu980.py`・`w_chi980.json`・`tameshi*`・`terasu_*`・`*.md`）｜走りの `import` に無い｜道具」。
「走りの `import` に無い」は `import` の検索の結果で、`utsusu980`・`w_chi980.json`・`terasu_sha980` の中は読んでいない。

### 指摘 4（小）：`TEN` の行
「M4 a〜c：MA・MC。M4 d：＋MD。G7 から後：P0・…」は足し合わせに読める。`1ac5b366` 以後の `TEN` に MA・MC・MD は無い。
直し：「G7 から後：P0・PS・PL・PSe・PLe・W・B」→「G7 から後：P0・PS・PL・PSe・PLe・W・B（M の組は入っていない）」。

### 読み込みの道（表の外が 1 歩に入るか）
- `PYTHONPATH` は `go980.sh` が消してから作る：`setups/stop_tau_h4`・`crest/step`・`crest/step/setups`。先頭は台本の場所（`980_dai`）。
- `980_dai` と `crest/step` のファイル名に、同じ名は見つからなかった（一覧を目で照らした）。
- 走りの道の差し替えは、`stop.py`、`kn980.install`、`run980.py` の `D.*`、`wb980.py` の `KO.*`・`MO.make`・`Q.home`。表に無い 1 歩の差し替えは、指摘 1 の `home` だけを見つけた。
- `jogen980.sh` はメモリの上限だけ。`dougu980.sh` は変数 `GO980` で入口を替えられる（道具の走りだけ）。`PYTHON`（解釈系の選び）は呼ぶ側が渡す。
- 段を流す台本の入口の既定は `go980.sh`（重い滴・B は `gowb980.sh`）で、`--go` の差し替えは `--shiken` の時だけ（`m4980` は `242c7efd`・`827f4141`、`s48980` は `8447b7bf`、`g7980`・`wb_dan980` は `dfb52b5f`。当たった行の読み）。

### ほかに照らして合った行
- `run980`・`kn980`・`mondai980`・`nami980`・`start145`・`gate980`・`bn980` は 6 版で同じ。`go980.sh` は 6 版で同じ blob、`gowb980.sh` は在る 3 版で同じ。
- `kotei980.json` の `M.chikara`（M4 d）、`hyou*`・`ten.*` の差。`kotei_wb980.json` の G7→`dfb52b5f` の差は `hyou.Wh`・`hyou.B` だけ。
- `kumu980` の `Vk`、`kotei980.py` の表と始めない条件。
- 荷重の分け：0（S0・M4 a〜c・G7）、体積力（M4 d）、体積力＋界面（W・B）。`nami980.load` は `D.exact_quad`・`D.WL`・`D.WHH`・`D.G.ev` を呼ぶ。`Nagare` は読む中心をずらし、固有の形を表（`Hyou`）で読む。
- `a_M`：S0 は 64、ほかの走りは 256。

## (3) 項目 18 の字に使えるか：言えない
- `docs/now.md` と `docs/` の検索（「項目 18」「完成条件」、番号の表の行）で、項目 18 の字は見つからなかった。`now.md` は正本の表を #978 とする。#978 は読む物に無いので開いていない。`decisions.md` 148 行は #990 を「項目 18 の 2 人目の照らし」と呼ぶだけ。
- 表そのものが支えられる範囲（項目の字とは照らしていない）：
  - 言える：`crest/step` の字が 7 版で同じ。呼ぶ側の 1 歩に触れる差は、荷重と `home`（指摘 1 を直した上で）。字の読み。
  - 言えない：走りの実体が同じ事（記録を開いていない）。#990 の結果が密度比 1000・粘性比 100・重い滴・`a_M` 256 に当たる事（#990 の紙は「当たるのは基の設定だけ」）。荷重の 0 でない走りの荷重の扱いを #990 が照らした事。

## 照らしていない所
- `r3r_d.py`・`r3t.py`・`r2move.py`・`r3o2.py` は開いていない。「`uref`・`trace` は 1 歩の中で記録の欄にだけ」「`F` の式の字」「`exact_quad` の点の数」「`lin`・`qf` が状態に書かない」は確かめていない。
- 続きから流す時（`RM.space(q["c1"])` で空間を作り直す）が、続けて流した歩と同じ計算になるかは確かめていない。表は「道具」に入れる。
- `r2space.py` の結びの同点の行、#980・#978 の投稿、紙の「先に在った記録」の表、`dan980.py`・`dougu980.py` の差の中身、`gate980.py`・`bn980.py`・`start145.py`・`tameshi*` の中身。
- 台本・python・計算は流していない。

## 命令
`git rev-parse <版>:crest/step`・`<版>:requirements`、`git diff [--name-status|--stat] <版> <版> -- <道>`、`git show <版>:<道>`、`git ls-tree [-r] <版> -- <道>`、`git grep -n <字> <版> -- <道>`（`crest/step` の検索は上の 4 本を除く指定）。
