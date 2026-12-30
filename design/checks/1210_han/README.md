副：1 体
枝：n/1210-han
先に見た物：票 #1210 の本文、下の「読んだ版」の台本（実の記録・値・状態は開いていない）

# #1210 判定用の走り（#980）で読み込むファイルは、版が決まるか

## 結論
1. 走りの計算の本体（run980 が読む物と数の紙）は、走りの記録の頭の `sha256`（重い滴の波と B は `notes.wb980` も）で決まる。表の版は `hyou`。**頭に commit の欄は無い**。
2. 通し台本・門（gate980）・B_N（bn980）・判じ（kumu980・dougu980）・go980.sh は頭に指紋が無く、出口の記録の `commit`（HEAD）でだけ決まる（条件つき）。
3. どちらでも決まらない物は、環境の部品（Python・numpy・scipy。S は mpmath・sympy も）、台帳の入口、`tools/ops/run_names.py`、W・Wh・B の OUT の試しの字。組ごとに 5〜7。ほかに未確認が 3〜4。

## 組ごとの数
「決まらない」= 頭の指紋でも、木の照らしが掛かる commit でも版が決まらない物。

| 組（版） | run_names.py | 環境の部品 | git の外の物 | 決まらない 計 | 未確認（下の表） |
|---|---|---|---|---|---|
| S 段 1（7b53d457） | 読まない | 5 | 台帳 1 | 6 | 4 |
| S 段 2（d9b645a3） | 読まない | 5 | 台帳 1 | 6 | 4 |
| S0 格子 48（8447b7bf） | 1 | 5 | 台帳 1 | 7 | 4 |
| M4 a〜c（242c7efd） | 1 | 3 | 台帳 1 | 5 | 3 |
| M4 d（827f4141） | 1 | 3 | 台帳 1 | 5 | 3 |
| W 軽（f14db4ff） | 1 | 3 | 台帳・nami.txt 2 | 6 | 3 |
| G7（1ac5b366） | 1 | 3 | 台帳 1 | 5 | 3 |
| 重い W・B（dfb52b5f） | 1 | 3 | 台帳・tameshi.txt 2 | 6 | 3 |
| S 段 4（518dbfa2） | 1 | 5 | 台帳 1 | 7 | 4 |
| S 段 5（50353523・f0b745f0） | 1 | 5 | 台帳 1 | 7 | 4 |

環境の部品 3 = Python・numpy・scipy。5 = それと mpmath・sympy（bn980 は S だけ）。未確認 3 = ts_gate.py・curve・t4。4 = それと ba。

## 表
読み込む行は「版の頭 4 字:ファイル:行」（拡張子は省く所が在る）。run980 と、その下の物は、11 の版で同じ blob（kotei980 は版で違う。kotei980.json の中身は開いていない）。

### A. 頭の指紋で決まる
欄は run980.py 59〜60 行の `head`（DIR/log の始めの行）。

| ファイル | 読み込む行 | 欄 | 判じ |
|---|---|---|---|
| run980.py | 7b53:gate980:6、7b53:bn980:29（走りは go980.sh から＝未確認） | sha256 | 決まる |
| kotei980.py | 7b53:run980:7 ほか | sha256 | 決まる |
| kotei980.json | 7b53:kotei980:4 | sha256 | 決まる |
| mondai980.py | 7b53:run980:7 | sha256 | 決まる |
| nami980.py | 7b53:mondai980:45（W だけ）。指紋は全部の組（run980:59） | sha256 | 決まる |
| start145.py | 7b53:run980:7、mondai980:4、nami980:6 | sha256 | 決まる |
| kn980.py | 7b53:run980:7 | sha256 | 決まる |
| stop・fastA・r3t（開いていない） | 7b53:run980:5・7 | sha256 | 決まる（中身の指紋） |
| fastA.fastpy の指すファイル | 7b53:run980:59 | sha256 | 中身は決まる。どの commit の物かは未確認 |
| T.D・T.D.T3・T3.R・RM・G・T.theta の実体（開いていない） | 7b53:run980:8・59 | sha256 | 決まる。ファイルの名は未確認 |
| wb980.py・nami_omoi980.py・kotei_wb980.json（Wh・B） | dfb5:wb_dan980:15、wb980:23、wb980:4 | notes.wb980（wb980:30） | 決まる（go の入口が wb980.py を通る場合。gowb980.sh は未確認） |
| 固定の表（git の中の md） | 7b53:dan980:30、f14d:dan980:114 | hyou（SHA-256） | 決まる |

### B. commit でだけ決まる（頭に指紋は無い）
欄は出口の記録：本ごとの deguchi.json の `commit`、まとめの deguchi*.json の `commit`、S0・S4・S5・G7・W・Wh・B・M4 の hajime.json、M4・G7 系の道具の走りの kekka.json。

| ファイル | 読み込む行 | 判じ |
|---|---|---|
| dan980.py | 8447:s48980:14、518d:s45980:7、242c:m4980:15、f14d:w980:11、1ac5:g7980:16（S 段 1・2 は入口） | 条件つきで決まる |
| s48980.py・s45980.py・m4980.py・m4d980.py・g7980.py・w980.py・wb_dan980.py | 入口。827f:m4d980:10、f14d:w980:11、dfb5:wb_dan980:15 | 同上 |
| kumu980.py | 7b53:dan980:12、7b53:dougu980:3 | 同上 |
| dougu980.py | 7b53:dan980:48、242c:m4980:68、1ac5:g7980:16、7b53:dougu980.sh:6 | 同上（S0・S4・S5 は読まない） |
| dougu980.sh | 7b53:dan980:108、242c:m4980:120、1ac5:g7980:164 | 同上 |
| gate980.py | go980.sh から（未確認） | 同上。gate.jsonl に頭は無い |
| bn980.py（S） | go980.sh から（未確認） | 同上。bn.json に指紋の欄は無い |
| go980.sh | 7b53:dan980:108、8447:s48980:75、518d:s45980:69、7b53:dougu980.sh:4〜5 | 同上。中身とその先は「読まない物・未確認」 |
| gowb980.sh（Wh・B） | dfb5:wb_dan980:17・32・33 | 同上。中身は「読まない物・未確認」 |
| jogen980.sh（G7・W・Wh・B） | f14d:dan980:127 | 同上。読む物の一覧に無いので開いていない |
| w_chi980.json（W・Wh・B の流す前の条件） | f14d:w980:12 | 同上。開いていない |

`run_w_light_dougu.sh` を呼ぶ行は、読んだ台本では見付からなかった。

条件（台本の字）：
- `commit` は台本の居る木の `git rev-parse HEAD`。
- 本の始めの前に `git status --porcelain` を `design/checks/980_dai`・`crest/step` だけに掛ける（7b53:dan980:27）。`--shiken` は飛ばす。無視の指定（ignore）に当たる物は出ない。
- 照らすのは本の始めの前だけ。台本の読み込み（起こした時）と、走りの後の門の間は、続けては見ていない。
- S 段 1・2 は hajime.json を書かず、道具の走りの kekka.json にも commit が無い。
- 外れた本は本ごとの deguchi.json が無い。commit はまとめの deguchi*.json だけ。

### C. 決まらない
| 物 | 読み込む行 | 理由 |
|---|---|---|
| tools/ops/run_names.py | 242c:dan980:14〜15、f14d:dan980:14〜15 | git の中だが、木の照らしの道の外。指紋も無い（計算でなく名の記録の道具） |
| 台帳の入口（`--ledger` の道） | 7b53:dan980:38、f14d:dan980:127 | 別の置き場。道も指紋も記録しない |
| Python | dougu980.sh:6 の `$PYTHON`、8447:s48980 の末の行 | 環境の部品。版の欄が無い |
| numpy・scipy | 7b53:run980:4、7b53:start145:4 | 同上 |
| mpmath・sympy（S） | 7b53:bn980:4 | 同上 |
| OUT/nami.txt（W）・OUT/tameshi.txt（Wh・B） | f14d:w980:40、dfb5:wb_dan980:22 | 実行時に作る。git の外。指紋が無い |

### 未確認（置き場が分からず、判じない）
| 物 | 読み込む行 | 分からない所 |
|---|---|---|
| ts_gate.py | 7b53:gate980:6（字を読んで exec） | 頭に指紋が無い。stop の隣に在り、照らしの道の中かは未確認 |
| curve・t4 | 7b53:run980:5〜6、kn980:10、start145:5〜6 | `files` の式に名では出ない。RM・G などの実体と同じかは未確認 |
| ba（S） | 7b53:bn980:20 | 頭に指紋が無い。置き場は未確認 |

中が照らしの道の中なら commit で決まり、外なら決まらない。

数えていない物：前の段の出口の記録（deguchi.json・kekka.json、--karui・--omoi の先）と状態 s_*.npz。走りが作る記録で、台本は入力に読む（指紋の照らしは無い）。/proc の読みも数えない。

## 足せる記録の 1 行の案（台本は替えない）
始めていない組（S 段 4・5、M4 段 3、重い W・B、G7 段 2）を起こす直前に、流す者が 1 行を **OUT の外**（例：OUT の隣の `<OUT の名>.kankyou.jsonl`）に足す。

`{"utc":…,"kumi":…,"HEAD":…,"status_ignored":<git status --porcelain --ignored -- design/checks/980_dai crest/step tools/ops>,"sha256":{"tools/ops/run_names.py":…,"台帳の入口":…,"ts_gate.py":…,"curve":…,"t4":…,"ba":…},"ver":{"python":…,"numpy":…,"scipy":…,"mpmath":…,"sympy":…},"OUT_txt_sha256":{…}}`

- OUT の中に置かない：S0・S4・S5・M4・G7 の台本は、始めの記録の無い空でない OUT を断る（518d:s45980 の `s.atarashii`、1ac5:g7980 の `kara_datta`）。
- ts_gate・curve・t4・ba の道は、走りと同じ環境で読み込み先を見て決める（未確認の 4 つもここで決まる）。

## 読んだ版と、確かめた範囲
- 入口：組の表の 11 の版の dan980・s48980・m4980・m4d980・w980・g7980・wb_dan980・s45980。
- 下の物：run980・kn980・mondai980・nami980・start145・gate980（全版で同じ blob を確かめた）、bn980（7b53・d9b6・8447・518d・5035・f0b7 が同じ）、kumu980（2 種）、kotei980（5 種）、dougu980.py・.sh（各 2 種）、dan980（4 種）、m4980（2 種）、wb980・nami_omoi980（dfb5）、ops980（dfb5。試し専用で、読み込む行は無かった）。
- 自分で確かめた所：`git rev-parse` で blob の同じ・違い。`git show` の字で読み込みの行と頭の欄。行の番号は `git show … | grep -n`（手で読んだ行も在る）。
- 読んだだけの所：全部が字の読み。流して確かめた物は無い。実の記録の頭は開いていないので、欄に実際に何が入ったかは見ていない。組と版の対応は渡された通り。
- 台本と命令：足した台本は無い。`git show <版>:design/checks/980_dai/<名>`、`git rev-parse <版>:<道>`。

## 言えない事
- 読み込みは辿り切っていない。止まった所：go980.sh・gowb980.sh（読まない物）、その先の env.sh 等、jogen980.sh、stop・fastA・r3t・t4・curve・ba・ts_gate.py・run_names.py（開いていない）。これらがさらに読む物は、この表に無い。
- `*.env.json` を書く行は、読んだ台本に無かった（wb980.py の頭の字では「環境の門」が書く）。欄の名は未確認。環境の部品の版がそこに在れば、C の環境の部品の判じは変わる。
- utsusu980・mitsumori980・terashi_s5・terasu_sha980・terasu_ten980・chi980・chi3980 は開いていない。run・gate の道で読み込む行は、読んだ台本には無かった（chi 系は wb980 の chi の下の命令だけが読む）。
- 判定の読み（値を読む側の台本）は、問いの外で見ていない。
