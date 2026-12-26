副：V-842-leanme
枝：v/842-leanme
先に見た物：作業の共通の決まり、書き手への頼みの文、この頼みの文、Lean のファイルの注（書き手の字）、記憶の一覧（題だけ）。書き手の結果 `842_leanawase.md` は、自分の判定（1〜6 節）を commit した後に開いた（7 節）
済んだ所・次の所：全部済み。残り無し。

読んだ版：Lean 前 `133638878f0b746b532aba289959aa6fb69ce84a` → 今 `2f8bb08892ceb9486e6a40eb3a37e2aca0dcfbd3`。紙（書き手が合わせた版）187 `9c1a56671c26eaef8abd84d1ba6b1b930ca57554`、192 `4605ee1cd4b4a23192edb968ab5460271731b096`。紙（今の版）187 `b22b3c4e3e9d69c7e0e971e997078a518292f3e4`、192 `87446ffffc9008c4cb53d22bbd232a4e5b6b8109`。下の行番号は、断りが無ければ「書き手が合わせた版」の物。

**結論**
1. 替わった・足された宣言 132 個のうち、書き手が合わせた版の紙と違うのは **2 個（出どころは 1 つ）**：(R4-b) の仮定が、紙の 192 の 271 行の「(R4-b) に入る、ほかの分」（`E_n + U_n` に比例する分）を落としていて、紙より強い。結論の次数には効かない。
2. 局所の収支の 2 つの系（今の仮定：主 3・系 2.5／(β₂) の下：主 3.5・系 3）は、紙の表と同じ条件。最大の箱と動かない帯は、**(Z3) を仮定した側の数**（2.5／2、3／2.5）。
3. 紙の今の版と合わない所は 7 つ（4 節）。どれも紙が先に進んだ物で、Lean の文が偽になる物は無い。3.5 次・4 次は崩れない。

**自分で確かめた所**：132 個の前の文・今の文を機械で並べ、紙の行と 1 つずつ照らした。仮定の欄の冪・ノルム・歩の範囲。`sorry`・公理・`native_decide` の字が `formal/CrestFormal` に無い事（字の検索だけ）。**読んだだけ**：Lean の証明の中（見ていない。型の検査は流していない。書き手の「全部の確かめは通った」に頼る）。紙の証明そのもの。

## 1. 数

| 見た宣言 | 同じ | 部品（紙に文が無い道具。中身は自明か、紙の証明の 1 段） | 例（空でない事） | 紙に字は無いが紙から出る | 合わない（紙より強い） |
| --- | --- | --- | --- | --- | --- |
| 132 | 74 | 37 | 18 | 1 | **2** |

ほかに、消えた宣言 6 個（`third_order_all`・`third_order_band`・`budget_all_run`・`budget_max_run`・`part_a`・`lemmaG_sum9`）。文は同じで、仮定の構造体の中身だけが替わった定理（`convergence`・`convergence_count_E2`・`theorem_A`・`prop_E`・`crest_total`・`order_total`・`order_max_now`・`order_band_static` など）は、構造体の行で見た。

## 2. 1 つずつ

「同じ」＝仮定も結論も紙の行と同じ（定数の名の違い、`L²` の量を実数の列で書く事は数えない）。

| # | ファイル | 名 | 替・新 | 日本語の 1 文 | 紙の行 | 判定 |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | `BoxCount` | `Local` | 替 | 1 箱の定数の並びに、(R5) の局所でない分の定数 k₅′ を足した | 192 の 8 節 (R5) の 1 つめの注 | 部品 |
| 2 | `BoxCount` | `Local.Fits` | 替 | C₅ は局所の分の定数 ＋ `c_𝓔^{1/2}k₅′` 以上 | 同上（「`C₅s_n` の内に入る」） | 同じ |
| 3 | `BoxCount` | `OneBox` | 替 | 1 箱の行：(R1) は `h⁷`、(R4) の最大は `X_n + Ξ_n`、(R4-a)(R4-b) の全部の箱は `h⁴ + Ξ_n + h^{1/2}(A_n + E_n)`、(R5) に `h·s_n`、`Ξ_n ≥ 0` | 192：88〜94・257・258・271 行、8 節 | **強い（1 欄 `R4ab`：3 節の イ）**。ほかの欄は同じ |
| 4 | `BoxCount` | `row1` | 替 | (R1) の全部の箱は `C₁h⁷` | 192：88 行、5 節 | 同じ |
| 5 | `BoxCount` | `row4` | 替 | (R4) の全部の箱は `C₄τ(X_n + Ξ_n + h^{1/2}A_n)` | 192：91 行 | 同じ |
| 6 | `BoxCount` | `allBoxes_of_oneBox` | 替 | 1 箱の行と (N3)(Z1)〜(Z3) から、全部の箱の列の仮定がそろう | 192：86〜110 行 | 同じ |
| 7 | `BoxCount` | `L_all_of_oneBox` | 替 | 同じ仮定で `F ≤ Ch^q` | 192：115 行 | 同じ |
| 8 | `BoxCount` | `exConsts` | 替 | 空でない事の例に、足した欄の値（`Ξ = 0`・`q = p − 1/2`・`k₅′ = 0`）を入れた | — | 例 |
| 9 | `BoxCount` | `exLocal` | 替 | 空でない事の例に、足した欄の値（`Ξ = 0`・`q = p − 1/2`・`k₅′ = 0`）を入れた | — | 例 |
| 10 | `BoxCount` | `exRun` | 替 | 空でない事の例に、足した欄の値（`Ξ = 0`・`q = p − 1/2`・`k₅′ = 0`）を入れた | — | 例 |
| 11 | `BudgetChain` | `Consts` | 替 | 定数に `K_Ξ ≥ 0` を足した | 192 の 2 節の頭（正の数） | 同じ |
| 12 | `BudgetChain` | `Consts.Valid` | 替 | 定数に `K_Ξ ≥ 0` を足した | 192 の 2 節の頭（正の数） | 同じ |
| 13 | `BudgetChain` | `Consts.C` | 替 | 定理 L の定数 | 192：119 行（`K_s` を `K_s + K_t` と読む） | 同じ |
| 14 | `BudgetChain` | `Run` | 替 | 走りの量に `Ξ_n` と次数 `q` を足した | 192：58〜62 行 | 同じ（注の字：`s` は `s_n + t_n`。`Ω_n` の注に、標本の残り `C‖ω_n^Γ‖` を含む事が書いていない） |
| 15 | `BudgetChain` | `AllBoxes` | 替 | 全部の箱の列の仮定。(R1) `h⁷`、(R4) に `Ξ_n`・`h^{1/2}A_n`、(N3) と q の範囲 | 192：88〜110 行、114 行 | 同じ |
| 16 | `BudgetChain` | `Band` | 替 | 帯の列の仮定。同じ直し | 同じ行の「帯」の列 | 同じ |
| 17 | `BudgetChain` | `MaxBox` | 替 | 最大の列の仮定。(R4) は `X_n + h^{7/2} + h^{−1/2}Ξ_n + A_n` | 同じ行の「最大」の列 | 同じ |
| 18 | `BudgetChain` | `core` | 替 | 3 つの読みに共通の鎖 | 192：121〜131 行 | 部品 |
| 19 | `BudgetChain` | `L_all` | 替 | `F ≤ Ch^q` | 192：115 行 | 同じ |
| 20 | `BudgetChain` | `L_band` | 替 | `F^帯 ≤ Ch^q`（帯の自分の列を仮定） | 192：116 行 | 同じ |
| 21 | `BudgetChain` | `L_max` | 替 | どの箱も `Ch^{q−1/2}` 以下（最大の自分の列を仮定） | 192：117 行 | 同じ |
| 22 | `BudgetChain` | `order_all_now` | 新 | `q = p − 1` で、主 `h³`・系 `h^{2.5}` | 192：135・136 行（系 1・系 2） | 同じ |
| 23 | `BudgetChain` | `order_all_beta2` | 新 | `q = p − 1/2` で、主 `h^{3.5}`・系 `h³` | 192：541〜543 行（系 5 の全部の箱） | 同じ（(β₂) は Lean では「q の値」。(β₂) ⇒ (N3) は Lean の外） |
| 24 | `BudgetChain` | `order_band` | 新 | 帯の自分の列の下で、`q = p − 1`：3／2.5、`q = p − 1/2`：3.5／3 | 192：116 行に (p, q) を入れた物 | 同じ（系 3・系 4 とは別の道。(Z2)(Z3) の帯の列を仮定） |
| 25 | `BudgetChain` | `order_max` | 替 | 最大の自分の列の下で、`q = p − 1`：2.5／2、`q = p − 1/2`：3／2.5 | 192：117 行、545 行の後ろの句 | 同じ |
| 26 | `BudgetChain` | `Run.rest` | 新 | (R4) とほかの分を分けて読む道具 | 192：142〜144 行（系 4 の証明） | 部品 |
| 27 | `BudgetChain` | `Run.part4` | 新 | (R4) とほかの分を分けて読む道具 | 192：142〜144 行（系 4 の証明） | 部品 |
| 28 | `BudgetChain` | `Q_split` | 新 | (R4) とほかの分を分けて読む道具 | 192：142〜144 行（系 4 の証明） | 部品 |
| 29 | `BudgetChain` | `Consts.C_drop4` | 新 | (R4) とほかの分を分けて読む道具 | 192：142〜144 行（系 4 の証明） | 部品 |
| 30 | `BudgetChain` | `rest_all` | 新 | (R4) のほかの分は、全部の箱で `Ch^{p−1/2}` | 192：143 行（「一番低いのは…」の `h^{−1}` を掛ける前） | 同じ |
| 31 | `BudgetChain` | `part4_core` | 新 | (R4) とほかの分を分けて読む道具 | 192：142〜144 行（系 4 の証明） | 部品 |
| 32 | `BudgetChain` | `exConsts` | 替 | 例に足した欄（`Ξ = 0`、`q = p − 1/2`） | — | 例 |
| 33 | `BudgetChain` | `exRun` | 替 | 例に足した欄（`Ξ = 0`、`q = p − 1/2`） | — | 例 |
| 34 | `BudgetChain` | `ex_q` | 新 | 例に足した欄（`Ξ = 0`、`q = p − 1/2`） | — | 例 |
| 35 | `BudgetChain` | `ex_N3` | 新 | 例に足した欄（`Ξ = 0`、`q = p − 1/2`） | — | 例 |
| 36 | `BudgetNow` | `abs_le_nrmAll` | 新 | どの箱の値も `h^{−1}‖v‖_全` 以下 | 192：142 行 | 同じ |
| 37 | `BudgetNow` | `L_max_direct` | 替 | 全部の列と (R4) の最大の列だけで、最大の箱は `2Ch^{p−3/2}` | 192：138・143 行（系 4） | 同じ |
| 38 | `BudgetNow` | `nrmBand_le_nrmAll` | 新 | (G3) の下で `‖v‖_帯 ≤ c_𝓑^{−1/2}h^{−1/2}‖v‖_全` | 192：142 行 | 同じ |
| 39 | `BudgetNow` | `L_band_direct` | 替 | 全部の列・(G3)・(R4) の帯の列だけで、帯は `Ch^{p−1}` | 192：138・144 行（系 4。(G4) は (R4) の帯の列の中） | 同じ |
| 40 | `BudgetNow` | `order_direct` | 替 | 系 4 の次数：最大 2.5／2、動かない帯 3／2.5 | 192：138 行 | 同じ |
| 41 | `BudgetNow` | `L_max_assuming_Z2max` | 替 | 定理 L の (L-大)・(L-帯) の別名 | 192：116・117 行 | 同じ |
| 42 | `BudgetNow` | `L_band_assuming_Zband` | 替 | 定理 L の (L-大)・(L-帯) の別名 | 192：116・117 行 | 同じ |
| 43 | `BudgetNow` | `MaxRows` | 替 | 最大の列から (Z2) を除いた行 | 192：88〜110 行の「最大」 | 同じ |
| 44 | `BudgetNow` | `GapRun` | 替 | (Z2) の出どころの量に、標本の反復の残り `ω` と定数 `K_ω` | 192：358・360 行 | 部品 |
| 45 | `BudgetNow` | `GapConsts` | 替 | (Z2) の出どころの量に、標本の反復の残り `ω` と定数 `K_ω` | 192：358・360 行 | 部品 |
| 46 | `BudgetNow` | `GapConsts.Valid` | 替 | (Z2) の出どころの量に、標本の反復の残り `ω` と定数 `K_ω` | 192：358・360 行 | 部品 |
| 47 | `BudgetNow` | `Z2MaxParts` | 替 | `J_n^∞` は 4 つの分 ＋ `h^{−1/2}ω_n`、`Σω_n ≤ K_ωh^p` | 192：360 行 | 同じ |
| 48 | `BudgetNow` | `GapConsts.KJmax` | 替 | 足した分の定数 | — | 部品 |
| 49 | `BudgetNow` | `Z2AllParts` | 替 | `J_n` は止めた残り・3′ の式・`ξ_θ` の項 ＋ `ω_n` | 192：358 行 | 同じ |
| 50 | `BudgetNow` | `GapConsts.KJall` | 替 | 足した分の定数 | — | 部品 |
| 51 | `BudgetNow` | `BandRowsStatic` | 替 | 動かない帯：帯の (R) の列と、(Z) の全部の列・(G3)。同じ直し | 192：88〜110 行、9 節の「帯の箱の読み」 | 同じ（`p ≥ 3.5` は前から在る欄。紙の使う p は 4 と 3.5 だけ） |
| 52 | `BudgetNow` | `exRunJ` | 替 | 例に足した欄 | — | 例 |
| 53 | `BudgetNow` | `exJ_N3` | 新 | 例に足した欄 | — | 例 |
| 54 | `BudgetNow` | `exGap` | 替 | 例に足した欄 | — | 例 |
| 55 | `BudgetNowLink` | `crest_budget_direct` | 替 | 収束の仮定とつないで、系 4 の次数（(R4) の自分の列を仮定） | 192：138 行、187：1050〜1064 行の表 | 同じ |
| 56 | `BudgetNowLink` | `crest_budget_direct_E2` | 替 | 収束の仮定とつないで、系 4 の次数（(R4) の自分の列を仮定） | 192：138 行、187：1050〜1064 行の表 | 同じ |
| 57 | `BudgetNowLink` | `crest_budget_direct_noE2` | 替 | 収束の仮定とつないで、系 4 の次数（(R4) の自分の列を仮定） | 192：138 行、187：1050〜1064 行の表 | 同じ |
| 58 | `BudgetTotal` | `TotalRows` | 替 | 全運動量の 7 行。(R1) `h⁷`、(R4) に `h^{3/2}A_n` | 192：441〜447 行 | 同じ（(R4) は `hΞ_n ≤ C‖ξ_θ‖_{H¹}` の逆不等式の後の形） |
| 59 | `BudgetTotal` | `Consts.CSa` | 替 | 足した行の定数 | 192：450 行 | 部品 |
| 60 | `BudgetTotalLink` | `TotalLink` | 替 | 全運動量の仮定。曲線の誤差は `max_{k≤n}𝓔_k + X` で読み、標本の残り `ω` を足した | 187：711 行、192：358・441〜447 行 | 同じ |
| 61 | `BudgetTotalLink` | `crest_inputs` | 替 | 収束の結論から (N1)(N2) と `max_{k≤n}𝓔_k + X ≤ Ch^{p}` | 192：99・100 行、187：711 行 | 同じ |
| 62 | `ConvergenceChain` | `Emx` | 新 | 視野 M の列の `max_{k≤n}𝓔_k` | 187：203・1048 行 | 同じ |
| 63 | `ConvergenceChain` | `Edm` | 新 | 帰納の列の `max_{k≤n}𝓔_k`（自分の視野） | 187：1505 行（6′ 行） | 同じ |
| 64 | `ConvergenceChain` | `En_le_Emx` | 新 | 最大の列の自明な性質 | — | 部品 |
| 65 | `ConvergenceChain` | `Emx_nonneg` | 新 | 最大の列の自明な性質 | — | 部品 |
| 66 | `ConvergenceChain` | `Ed_le_Edm` | 新 | 最大の列の自明な性質 | — | 部品 |
| 67 | `ConvergenceChain` | `Edm_nonneg` | 新 | 最大の列の自明な性質 | — | 部品 |
| 68 | `ConvergenceChain` | `exists_Edm_eq` | 新 | 最大の列の自明な性質 | — | 部品 |
| 69 | `ConvergenceChain` | `Core` | 替 | 収束の鎖の仮定。(Rem) の Gronwall の列が `𝓔_n²` から `max_{k≤n}𝓔_k²` に | 187：203・261・1048 行 | 同じ |
| 70 | `ConvergenceChain` | `SwRow` | 替 | (J) の行の部品。補題 G の和が `h⁹` から `h⁸`、対の足す項が `X²` | 187：1013・1048・1050 行 | 同じ |
| 71 | `ConvergenceChain` | `horizon_step` | 替 | 視野 M の不等式。和の列が `max_{k≤n}` | 187：261・1048 行、1505 行の (T) | 同じ |
| 72 | `ConvergenceChain` | `LocalAll` | 替 | (N1)(N2) を除いた、全部・最大の列の仮定 | 192：88〜110 行 | 同じ |
| 73 | `ConvergenceChain` | `LocalMax` | 替 | (N1)(N2) を除いた、全部・最大の列の仮定 | 192：88〜110 行 | 同じ |
| 74 | `ConvergenceChain` | `allBoxes_of_local` | 新 | つなぎの道具 | — | 部品 |
| 75 | `ConvergenceChain` | `maxBox_of_local` | 新 | つなぎの道具 | — | 部品 |
| 76 | `ConvergenceChain` | `crest_X` | 新 | つなぎの道具 | — | 部品 |
| 77 | `ConvergenceChain` | `crest_N3_now` | 新 | `Ξ_n ≤ Ch^{−1}(max_{k≤n}𝓔_k + X)` から `Σ_nτΞ_n ≤ Kh^{p−1}` | 192：101 行、187：711 行 | 同じ |
| 78 | `ConvergenceChain` | `crest_budget` | 替 | 収束の仮定とつないで `F ≤ Ch^q`、最大 `Ch^{q−1/2}`（最大の列を仮定） | 192：115・117 行 | 同じ |
| 79 | `ConvergenceChain` | `crest_budget_E2` | 替 | `N_替 ≤ Ch^{−2}`・`R ≤ Ch⁴`：q = 3 で 3（最大 2.5）、q = 3.5 で 3.5（最大 3） | 192：135・541〜545 行 | 同じ |
| 80 | `ConvergenceChain` | `crest_budget_noE2` | 替 | `N_替 ≤ Ch^{−3}`・`R ≤ Ch^{3.5}`：q = 2.5 で 2.5（最大 2）、q = 3 で 3（最大 2.5） | 192：136・541〜545 行 | 同じ |
| 81 | `EqualFluids` | `theorem_A_sum` | 替 | 密度も粘性も同じ時の和の不等式。和の列が `max_{k≤n}` | 187：261 行 | 同じ |
| 82 | `GapSup` | `thmP_now` | 新 | 標本の上で 0 の分に、`Σh^{−1}‖j_n‖_∞ ≤ Ch^{min(3/4, δ/2)}` | 187：904 行 | 同じ（紙の文の、標本の上で 0 の分だけ。止めた残りと標本の残りの `h^{1+δ}` は入っていない。注に書いて在る） |
| 83 | `HorizonPartner` | `CoreRest` | 替 | `Core` から (T) を除いた物。(Rem) の同じ直し | 187：1048・1505 行 | 同じ |
| 84 | `HorizonPartner` | `crest_budget_partner` | 替 | (T) を相手の近似から出した形の `crest_budget` | `crest_budget` の 3 つと同じ行 | 同じ |
| 85 | `HorizonPartner` | `crest_budget_E2_partner` | 替 | (T) を相手の近似から出した形の `crest_budget` | `crest_budget` の 3 つと同じ行 | 同じ |
| 86 | `HorizonPartner` | `crest_budget_noE2_partner` | 替 | (T) を相手の近似から出した形の `crest_budget` | `crest_budget` の 3 つと同じ行 | 同じ |
| 87 | `RemChain` | `RowConsts` | 替 | 行の定数・列に、終わりの射影の求積の残り（`C_q`・`ω^q`）を足した | 187：64・329 行 | 部品 |
| 88 | `RemChain` | `RowConsts.Valid` | 替 | 行の定数・列に、終わりの射影の求積の残り（`C_q`・`ω^q`）を足した | 187：64・329 行 | 部品 |
| 89 | `RemChain` | `Cev` | 替 | `max𝓔²` の端の定数に `2C_qT` | 187：329 行 | 同じ |
| 90 | `RemChain` | `Fits` | 替 | 定数の合わせに `θ ≤ 1` を足した | （字は無い） | 紙に字は無いが、紙から出る（3 節の S4） |
| 91 | `RemChain` | `RowData` | 替 | 行の定数・列に、終わりの射影の求積の残り（`C_q`・`ω^q`）を足した | 187：64・329 行 | 部品 |
| 92 | `RemChain` | `RowsAt` | 替 | 1 歩の行の仮定。𝓔 は `max_{k≤n}𝓔_k`、`‖q′_n‖ ≤ C_qτh·max𝓔 + ω^q_n` | 187：203・329・64 行 | 同じ（前から在る `g_row` は窓を使って読む：3 節の ロ） |
| 93 | `RemChain` | `RemGoal` | 替 | (Rem) の文 | 187：261・1048 行 | 同じ |
| 94 | `RemChain` | `rem_at` | 替 | 行の仮定と `h ≤ 1` から (Rem) | 187：3.3〜3.5 節・5 節の表 | 同じ |
| 95 | `RemChain` | `rem_of_rows` | 替 | 行の仮定と `h ≤ 1` から (Rem) | 187：3.3〜3.5 節・5 節の表 | 同じ |
| 96 | `RemChain` | `core_of_rows` | 替 | 行の仮定と `h ≤ 1` から (Rem) | 187：3.3〜3.5 節・5 節の表 | 同じ |
| 97 | `RemChain` | `rate_row` | 替 | `Cτ𝓔·max𝓔 + Cτ𝓔σ` の行を、行の形に入れる | 187：907 行の⑦ | 部品 |
| 98 | `RemChain` | `rem_187` | 替 | 行の仮定と `h ≤ 1` から (Rem) | 187：3.3〜3.5 節・5 節の表 | 同じ |
| 99 | `RemChain` | `exK` | 替 | 例 | — | 例 |
| 100 | `RemChain` | `exA` | 替 | 例 | — | 例 |
| 101 | `ResidualLines` | `Residual` | 替 | 残差に `‖ω_n^Γ‖ ≥ 0` を足した | 187：865・869 行 | 同じ |
| 102 | `ResidualLines` | `Residual.R` | 替 | 残差の和 R の式 | 187：869 行（項ごとに同じ） | 同じ |
| 103 | `ResidualLines` | `Residual.Nonneg` | 替 | 残差に `‖ω_n^Γ‖ ≥ 0` を足した | 187：865・869 行 | 同じ |
| 104 | `ResidualLines` | `exResidual` | 替 | 例 | — | 例 |
| 105 | `ResidualLines` | `ya_all` | 新 | (R4-a) の右辺が (R4) の右辺の内 | 192：257・91 行 | 部品 |
| 106 | `ResidualLines` | `ya_max` | 新 | (R4-a) の右辺が (R4) の右辺の内 | 192：257・91 行 | 部品 |
| 107 | `ResidualLines` | `part_d` | 替 | (R4-d) に `h‖ξ_θ‖_{H¹}` を足した形が `τ(X_n + Ξ_n)` の内 | 192：260 行・7 節の頭 | 同じ |
| 108 | `ResidualLines` | `part_e` | 替 | (R4-e) に `h^{3/2}‖ξ_θ‖_{H¹}` を足した形が同じ内 | 192：261 行・7 節の頭 | 同じ |
| 109 | `ResidualLines` | `PartConsts.Cmax` | 替 | (R4-a) を最大の組から外した定数 | — | 部品 |
| 110 | `ResidualLines` | `PartConsts.C4` | 替 | (R4-a) を最大の組から外した定数 | — | 部品 |
| 111 | `ResidualLines` | `Pieces.rest` | 替 | (R4-a)(R4-b) のほかの 7 つの和と、全部の和 | 192 の 7 節の頭 | 同じ |
| 112 | `ResidualLines` | `Pieces.total` | 替 | (R4-a)(R4-b) のほかの 7 つの和と、全部の和 | 192 の 7 節の頭 | 同じ |
| 113 | `ResidualLines` | `Bounds` | 替 | (R4) の部品 (a)〜(i) の行 | 192：257〜265 行、271 行 | **強い（3 欄 `rb_all`・`rb_band`・`rb_max`：3 節の イ）**。ほかの欄は同じ |
| 114 | `ResidualLines` | `rest_max` | 替 | (R4-a)(R4-b) のほかは、1 箱が `Cτ(X_n + Ξ_n)` 以下 | 192 の 7 節の頭 | 同じ |
| 115 | `ResidualLines` | `R4_of_parts` | 替 | 部品から (R4) の 3 つの列 | 192：91 行 | 同じ |
| 116 | `ResidualLines` | `R4_fields` | 替 | 部品から (R4) の 3 つの列 | 192：91 行 | 同じ |
| 117 | `ResidualLines` | `exPieces` | 替 | 例 | — | 例 |
| 118 | `ResidualLines` | `example_holds` | 替 | 例 | — | 例 |
| 119 | `SwitchRows` | `TabConsts` | 替 | 表の行の定数・列に、`ρ_n` と残差の分を足した | 187：203・1050 行 | 部品 |
| 120 | `SwitchRows` | `TabConsts.Valid` | 替 | 表の行の定数・列に、`ρ_n` と残差の分を足した | 187：203・1050 行 | 部品 |
| 121 | `SwitchRows` | `PF0` | 新 | 和の定数 | — | 部品 |
| 122 | `SwitchRows` | `PF1` | 新 | 和の定数 | — | 部品 |
| 123 | `SwitchRows` | `PF` | 替 | 和の定数 | — | 部品 |
| 124 | `SwitchRows` | `PM` | 替 | 和の定数 | — | 部品 |
| 125 | `SwitchRows` | `PF0_nonneg` | 新 | 和の定数 | — | 部品 |
| 126 | `SwitchRows` | `Aux` | 替 | 表の行の定数・列に、`ρ_n` と残差の分を足した | 187：203・1050 行 | 部品 |
| 127 | `SwitchRows` | `Tab` | 替 | 補題 A・G と (ii)(iii) の表の 1 歩の行。𝓔 は `max_{k≤n}𝓔_k`、`h⁴` は `ρ_n`、4 行めに 𝓔、残差の和 `≤ Ch^{4.5}R` | 187：1010〜1050 行 | 同じ（前から在る `Pg` は窓を使って読む：3 節の ロ） |
| 128 | `SwitchRows` | `pairs_of_tab` | 替 | 対の項の和。足す項は `X²`（`p = 4`） | 187：1048・1050 行 | 同じ |
| 129 | `SwitchRows` | `swRow_of_tab` | 替 | 表の行から `SwRow`。滑りの和の `h⁹` の仮定が消えた | 187：1013 行 | 同じ |
| 130 | `SwitchRows` | `exTab` | 替 | 例 | — | 例 |
| 131 | `SwitchRows` | `exAux` | 替 | 例 | — | 例 |
| 132 | `SwitchRows` | `nonvacuous` | 替 | 例 | — | 例 |

## 3. 仮定を強める向きの足し

| 番号 | 足し | 使う宣言 | 紙に在るか |
| --- | --- | --- | --- |
| S1 | (N3) `Σ_nτΞ_n ≤ K_Ξh^q` と `p − 1 ≤ q ≤ p − 1/2` | `AllBoxes`・`Band`・`MaxBox`・`MaxRows`・`BandRowsStatic`・`LocalAll`・`LocalMax`・`allBoxes_of_oneBox`・`L_all_of_oneBox` | 在る（192 の 101・114 行） |
| S2 | (R4) の自分の列（最大の列・帯の列） | `L_max_direct`・`L_band_direct`・`order_direct`・`crest_budget_direct` の 3 つ | 在る（192 の 138・142 行「(R4) の分だけを (R) の自分の列で読み」。帯の列は (G4) を使う列） |
| S3 | 標本の反復の残りの和 `Σω_n ≤ K_ωh^p`、残差の式の `‖ω_n^Γ‖` | `Z2MaxParts`・`Z2AllParts`・`TotalLink`・`Residual.R` | 在る（192 の 358・360 行、187 の 869 行） |
| S4 | 端の冪 `θ ≤ 1` | `Fits` | 字は無いが、紙から出る。端の項は紙で `h^{3/2}max𝓔²` と、射影の残りの `Σ_n Cτh𝓔·max𝓔 ≤ CTh·max𝓔²`。`h ≤ 1` なので `θ = 1` と選べば両方入る。結論の次数に θ は出ない |
| S5 | `h ≤ 1` | `rem_at`・`rem_of_rows`・`core_of_rows`・`rem_187` | 紙から出る（192 の 2 節「`h ≤ h₀ ≤ 1`」、187 の「`h ≤ h₀`」） |
| S6 | `p = 4`（右辺の `X` の中の冪） | `pairs_of_tab`・`swRow_of_tab` | 紙から出る（187 の 1048 行は `h⁸` だけ。結論の側の定理は前から `p = 4`） |
| S7 | `Ξ_n ≥ 0`・`A_n ≥ 0`・`‖ω_n^Γ‖ ≥ 0`、足した定数 `≥ 0` | `OneBox`・`Bounds`・`Residual.Nonneg`・`*.Valid` | 在る（ノルム。定数は正の数） |
| S8 | `Στρ_n² ≤ C_ρX²`、残差の分の和 `≤ C_Rh^{4.5}R` | `Tab` | 在る（187 の 203・1050 行）。前の字（`h⁴`、残差なし）は、この特別な場合 |
| S9 | `Σω^q_n ≤ QX`（前は `Σ‖q′_n‖ ≤ QX`） | `RowsAt` | 在る（187 の 64・329 行）。`C_q = 0` で前の字に戻るので、弱める向き |
| S10 | `Ξ_n ≤ C_Ξh^{−1}(max_{k≤n}𝓔_k + X)` | `crest_N3_now` | 在る（187 の (2.5)、192 の 101 行の逆不等式。`τ²`・`S_σ`・`h⁵`・`θ_k²` は X の内） |
| S11 | `ρ_n = 0`、`‖∂_sj_n‖ ≤ C₁τ`、`ΣJ_n ≤ Kh^{−1/2}(h⁴ + R)` | `thmP_now` | 在る（187 の 904 行。書き手が合わせた版では） |
| ほか | — | — | 足しでない替わりは、どれも弱める向き：`𝓔_n → max_{k≤n}𝓔_k`、`h⁸ → h⁷`（(R1)）、`h⁹ → h⁸`（滑り）、(R4) の右辺の足し、`Ed → Edm` |

**紙と合わない所・注の要る所**

- **イ（合わない。`Bounds.rb_all`・`rb_band`・`rb_max`、`OneBox.R4ab`）**：紙の表の行（192 の 258 行）は `Cτ(h⁴ + Ξ_n)`（最大 `Cτ(h^{7/2} + h^{−1/2}Ξ_n)`）で、Lean はこれと同じ字。しかし紙の 271 行は、同じ (R4-b) に「像の曲線と予測の曲線の差の分」（微分 `Cτh^{1/2}(E_n + U_n)`）と「相手の局所の直し q の分」（微分 `Cτ(h⁴ + E_n + U_n + ‖ξ_θ‖_{H¹})`）が入ると言い、和は `Cτ(X_n + Ξ_n)` の内とだけ言う。`E_n + U_n` は `h⁴ + Ξ_n` の内ではない（一番簡単な例：曲線の誤差 0、`E_n = U_n = h^{3.5}`。`p = 4` の時だけは (N2) で `h⁴` に入る）。`Bounds` には `U_n` の引数そのものが無い。だから (R4-b) の欄は、紙が支える物より強い。
  - 直しの字：`rb_all`・`rb_band`：`(h^4 + Ξ)` → `(h^4 + Ξ + (E + U))`。`OneBox.R4ab`：`(h^4 + Ξ_n + h^{1/2}(A_n + E_n))` → `(h^4 + Ξ_n + E_n + U_n + h^{1/2}·A_n)`。結論の (R4) は `X_n` に `E_n + U_n` を含むので、文は替わらない見込み（証明は直していない）。
  - **紙の側の気づき（1 人）**：最大の列では、q の分が `h^{−1/2} ×` 曲線の L² で読まれて `Cτh^{−1/2}(E_n + U_n)` になり、(R4) の最大の列 `Cτ(X_n + h^{7/2} + h^{−1/2}Ξ_n + A_n)` の字の内に無い。歩の和は `h^{p−1/2}` で、要る冪 `h^{q−1/2} ≥ h^{p−1}` より余るので、次数には効かない。192 の 91 行（今の版も同じ字）に 1 項足すか、271 行に最大の列の読みを書く事が要る。
- **ロ（窓を使えば出る。前から在る欄）**：`Tab.Pg`（`‖Pg_n‖ ≤ Cτh⁴`）と `RowsAt.g_row`（`Στγ_n² ≤ CX²`）には、187 の 3.3 節の表の `Pg` の行の 3 つめ `Cτ²h^{−1/2}𝓔` が無い。紙はこれを Gronwall に入れる。窓 `𝓔 ≤ εh^{5/2}` の下では `Cτh⁴` の内なので、欄は成る。ただし窓の冪 `q = 5/2` は `Consts` の注の値で、条件には書いていない。注に 1 句要る。
- **ハ（注の字だけ）**：`BudgetChain.Run.Ω` の注に、標本の残り `C‖ω_n^Γ‖`（192 の 61 行）が無い。`Run.s` は「`s_n + t_n` と読む」だが、`TotalRows.S5` と `TotalLink.Z1`・`Z1t` は `s` を法線だけ、`t` を別に読む（和にすると緩い側なので、文は成る）。
- **ニ（例）**：空でない事の例は、どれも段 1 の `Ξ_n = 0`。足した行（(N3)・(R4) の `Ξ_n`・標本の残り）は、例では自明に成る。

## 4. 局所の収支の 2 つの系

| 読み | 紙（4605ee1c の 0 節の表） | Lean の定理 | Lean の仮定 | 同じ条件か |
| --- | --- | --- | --- | --- |
| 全部の箱、今の仮定 | 3／2.5 | `order_all_now`、つないだ形 `crest_budget_E2`・`_noE2` の `q = p − 1` | (N1)(N2)（つないだ形では出る）・(N3) `q = p − 1`（`crest_N3_now` で出る）・(Z1)(Z2)(Z3) の全部の列・`N_替 ≤ Ch^{−2}`（主だけ。(E2) の帰結）・`R ≤ Ch^p` | 同じ（系 1・系 2 の字） |
| 全部の箱、(β₂) の下 | 3.5／3 | `order_all_beta2`、同 `q = p − 1/2` | 同じ物で `q = p − 1/2` | 同じ（系 5）。(β₂) そのものは Lean に無く、(N3) の値として入る。(β₂) ⇒ (N3) は紙だけ |
| 最大の箱 | 2.5／2 | `order_direct`・`crest_budget_direct_*`（別の道 `order_max_now`） | 全部の列（**(Z3) `Σ_nΩ_n ≤ K_Ωh^{p+1/2}` を含む**）と (R4) の最大の列 | 同じ（系 4）。**(Z3) が在る側** |
| 帯、動かない | 3／2.5 | `order_direct`・`crest_budget_direct_*`（別の道 `order_band_static`） | 同上、(G3)、(R4) の帯の列 | 同じ（系 4）。**(Z3) が在る側** |
| 帯、動く | 3／2.5（(β₂) の下 3.5／3） | 無い（系 3 の Lean は無い、と `Band` の注に書いて在る） | — | Lean に無い。`order_band` は帯の自分の列 (Z2)(Z3) を仮定した別の読み |
| 最大の箱、(Z2)(Z3) の最大の列も仮定 | 3／2.5（(β₂) の下） | `order_max` の後ろの組 | 最大の列の全部、`q = p − 1/2` | 同じ（系 5 の終わりの句） |
| 全運動量 | 4／3.5 | `crest_total_E2`・`_noE2`（文は替わっていない） | (Z3) の全部の列を含む | 同じ |

## 5. 紙の今の版と合わない所（名指すだけ）

| 番号 | 今の版の字 | Lean の所 | 向き |
| --- | --- | --- | --- |
| 1 | 192 の 0.1 節・系 1〜3：全部の箱の 3／2.5 と全運動量の 4／3.5 には (Z3) は要らず、`Σ_nΩ_n ≤ Ch^p`（R の内）で足りる | `AllBoxes.Z3`・`LocalAll.Z3`・`TotalLink.Z3`（`h^{p+1/2}`） | Lean の仮定が余分に強い（3.5／3 には要る） |
| 2 | 192 の 0 節の表：最大の箱は (Z3) 無しで 2／1.5、動かない帯は 2.5／2（(Z3) が在れば 2.5／2、3／2.5） | (Z3) 無しの数の定理が無い。`BudgetNow` の頭の注・README の「今の入力から出る」「今の仮定で言える」 | 注の字が合わない |
| 3 | 192 の 14 節：3.5／3 には (β₂)〔写しの線形、主は (iv) も〕と (Z3) の 2 つ | `BudgetChain`・`ConvergenceChain` の注、README の「(β₂) の下」 | 注だけ（(Z3) は仮定の欄に在る） |
| 4 | 192 の 84 行：`s_n` は面積の残差 `\|α_n\|` も含む | `Run.s` の注、`ResidualLines` の 13 番（R から (Z1) を出す定理は `s`・`t` だけの和） | 注と、13 番の `s` の読み（R は `\|α_n\|` を含むので、`s := s + \|α\|` でも成る） |
| 5 | 187 の 100・984・1000 行：標本の上で 0 になるのは `j_n − j_n^止 − j_n^ω − j^平`（隙間の平均 `j^平` と、(j4) が足された） | `GapSup.thmP_now` の注（`j_n − j_n^止 − j_n^ω` は標本の上で 0） | 注の字が合わない。定理の文は、新しい相手に当てればそのまま使える |
| 6 | 187 の 1153 行：拘束の外れ `κ_n` の分が `C(κ_nh^{4.5} + κ_n²)`、和は `Ch^{4.5}R + CR²` | `Tab.res_sum`（右辺は `C_Rh^{4.5}R` だけ） | Lean の仮定が強い。`+ C·R²` を足しても、結論の足す項は `X²` なので同じ |
| 7 | 187 の 102・1010 行：継ぎ目の比に `Ch^{−2}‖ω_n‖` | `Core.b`・`b_sum` の注（`Σh^{−1}‖j_n‖_∞` と求積の継ぎ目だけ） | 注だけ（b は抽象の数） |
| ほか | (R4-b) の表と 271 行の食い違い（3 節のイ）は、今の版（298 行）にも同じ字で在る | `Bounds`・`OneBox` | 3 節のイのまま |

## 6. main に入れてよいか

前提：基の枝（前の版）も main に無い。`formal/` の 11 ファイル（`BoxCount`・`BudgetTotal`・`BudgetTotalLink`・`EnergyChain`・`EqualFluids`・`GapSup`・`HorizonPartner`・`RemChain`・`ResidualLines`・`StageLink`・`SwitchRows`）は main では新しいファイル。main（`c9ca841b6f2bab62ccd823bdf5ae1752de73013f`）との合わせに、字の衝突は無い（機械で見た）。

| ファイル | 判定 | 条件 |
| --- | --- | --- |
| `BudgetChain`・`BudgetNowLink`・`BudgetTotal`・`BudgetTotalLink`・`ConvergenceChain`・`EqualFluids`・`HorizonPartner`・`RemChain`・`StageLink`・`SwitchRows` | 入れてよい | 注の直し（3 節のロ・ハ、5 節の 1・3・4・6・7）は後でもよい |
| `BudgetNow` | 入れてよい | 頭の注の「今の入力から出る」に「(Z3) を仮定して」の句を足す（5 節の 2） |
| `GapSup` | 入れてよい | `thmP_now` の注（5 節の 5）は後でもよい |
| `BoxCount`・`ResidualLines` | **直しか注の後** | 3 節のイ。文は偽ではないが、(R4-b) の欄の注「今の字の支えは補題 ν1 と相手の分」は、`E_n + U_n` の分について成らない |
| README | 注の直しの後 | 5 節の 2・3、(94) の行の消えた名 `Step.part_a`、7 節の終わりの項 |

## 7. 書き手の結果との照らし（1〜6 節を commit `04424d61bfea6f02e14c6d60c7db6a800be06541` に固定した後に、`842_leanawase.md` を開いた）

- **一致**：前 → 今の表（1 節）の行は、どれも自分の判定と同じ。系の数、(Z2)(Z3) の扱い、(β₂) ⇒ (N3) が Lean の外に在る事、動く帯（系 3）が無い事、例で `Ξ_n = 0` の事も、書き手が自分で書いている。
- **仮定を強める向きの足し（書き手の 2 節）の挙げ漏れ**：
  1. `Residual.R` と `Residual.Nonneg` の `‖ω_n^Γ‖`（1 節には在るが 2 節に無い。残差の限り `R ≤ c_Rh^p` が、その分だけ強くなる。紙に在る：187 の 869 行）。
  2. `crest_N3_now` の行 `Ξ_n ≤ C_Ξh^{−1}(max_{k≤n}𝓔_k + X)`、`thmP_now` の仮定 3 つは、新しい定理の仮定（(N3) の訳の中と 1 節に触れて在る。どれも紙に在る）。
  3. 紙に無い余分は無い（`θ ≤ 1` だけが、字は無く紙から出る物）。
- **書き手が挙げていない食い違い**：3 節のイ（(R4-b) の `E_n + U_n` の分）。書き手は「192 の表の今の字」に合わせていて、その表と 271 行の食い違いは紙の側に在る。3 節のロ（`Pg` の行の `Cτ²h^{−1/2}𝓔`）も触れていない。
- **main に入れる時に、同じ PR で直す字**：`docs/theory/deps.yaml` の 704 行（とそこから作る `deps.md`）・`docs/notes/191_crest_theorem_table.md` の 35 行に、消えた名 `third_order_all`・`third_order_band` が残る（書き手の 5 節と同じ。検査の道具は Lean の名を見ないので、赤にはならない）。**書き手が挙げていない物**：`formal/README.md` の (94) の行に、消えた名 `Step.part_a` が残る（`Step.part_a`〜`part_i` → `Step.part_c`〜`part_i`・`Step.ya_all`・`Step.ya_max`）。

## 8. 言えない事

- 紙の証明が正しいか、CREST が仮定を満たすか。Lean の証明の中の筋。型の検査の結果（自分では流していない）。
- 紙の行の対応は、名と冪とノルムの一致で見た。抽象の数の列（`Ξ`・`ω`・`ρ`）が、紙の量に本当に当たるかは、注の字に頼る。

## 付録：替わった文（機械。前と今の、違う行だけ）

`theorem` は文（`:=` の前）、`def`・`structure` は全部。注は除いた。

```
* [替] BoxCount.lean:Local
  今 k5' : ℝ
* [替] BoxCount.lean:Local.Fits
  今 k5' : 0 ≤ l.k5'
  前 C5 : l.k5 * √l.w * (l.cg5 + l.cv5) ≤ c.C5
  今 C5 : l.k5 * √l.w * (l.cg5 + l.cv5) + √l.cE * l.k5' ≤ c.C5
* [替] BoxCount.lean:OneBox
  前 R1max : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ l.k1 * R.h ^ (8:ℝ)
  今 Ξ_nonneg : ∀ n, 0 ≤ R.Ξ n
  今 R1max : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ l.k1 * R.h ^ (7:ℝ)
  前 R4max : ∀ n < R.N, ∀ e, |R.d4 e n - X.d4b e n| ≤ l.k4 * R.τ * R.X n
  前 R4b : ∀ n < R.N, nrmAll R.h (fun e => X.d4b e n) ≤ l.k4b * R.τ * R.h ^ (4:ℝ)
  今 R4max : ∀ n < R.N, ∀ e, |R.d4 e n - X.d4b e n| ≤ l.k4 * R.τ * (R.X n + R.Ξ n)
  今 R4ab : ∀ n < R.N, nrmAll R.h (fun e => X.d4b e n)
  今 ≤ l.k4b * R.τ * (R.h ^ (4:ℝ) + R.Ξ n + R.h ^ (1 / 2 : ℝ) * (R.A n + R.E n))
  今 + l.k5' * R.h * R.s n
* [替] BoxCount.lean:row1
  前 nrmAll R.h (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (8:ℝ)
  今 nrmAll R.h (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ)
* [替] BoxCount.lean:row4
  前 (hn : n < R.N) : nrmAll R.h (fun e => R.d4 e n) ≤ c.C4 * R.τ * R.X n
  今 (hn : n < R.N) : nrmAll R.h (fun e => R.d4 e n)
  今 ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)
* [替] BoxCount.lean:allBoxes_of_oneBox
  今 (hq : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2)
  今 (N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q)
* [替] BoxCount.lean:L_all_of_oneBox
  今 (hq : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2)
  今 (N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q)
  前 R.F ≤ c.C * R.h ^ (R.p - 1 / 2)
  今 R.F ≤ c.C * R.h ^ R.q
* [替] BoxCount.lean:exConsts
  今 KΞ := 1
* [替] BoxCount.lean:exLocal
  今 k5' := 0
* [替] BoxCount.lean:exRun
  今 q := p - 1 / 2
  今 Ξ := fun _ => 0
- [消] BudgetChain.lean:third_order_all
- [消] BudgetChain.lean:third_order_band
* [替] BudgetChain.lean:Consts
  今 KΞ : ℝ
* [替] BudgetChain.lean:Consts.Valid
  今 KΞ : 0 ≤ c.KΞ
* [替] BudgetChain.lean:Consts.C
  前 + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2) + c.C5 * c.Ks + c.C6 * c.KJ + c.C7 * c.KΩ
  今 + (c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 2) + c.C4 * (c.KΞ + √c.T * c.KA))
  今 + c.C5 * c.Ks + c.C6 * c.KJ + c.C7 * c.KΩ
* [替] BudgetChain.lean:Run
  今 q : ℝ
  今 Ξ : ℕ → ℝ
* [替] BudgetChain.lean:AllBoxes
  前 R1 : ∀ n < R.N, nrmAll R.h (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (8:ℝ)
  今 q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  今 N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  今 R1 : ∀ n < R.N, nrmAll R.h (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ)
  前 R4 : ∀ n < R.N, nrmAll R.h (fun e => R.d4 e n) ≤ c.C4 * R.τ * R.X n
  今 R4 : ∀ n < R.N, nrmAll R.h (fun e => R.d4 e n)
  今 ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)
* [替] BudgetChain.lean:Band
  前 R1 : ∀ n < R.N, nrmBand R.band (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (8:ℝ)
  今 q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  今 N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  今 R1 : ∀ n < R.N, nrmBand R.band (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ)
  前 R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n) ≤ c.C4 * R.τ * R.X n
  今 R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n)
  今 ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)
* [替] BudgetChain.lean:MaxBox
  前 R1 : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ c.C1 * R.h ^ (8:ℝ)
  今 q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  今 N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  今 R1 : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ c.C1 * R.h ^ (7:ℝ)
  前 R4 : ∀ n < R.N, ∀ e, |R.d4 e n| ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ))
  今 R4 : ∀ n < R.N, ∀ e, |R.d4 e n|
  今 ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ) + R.h ^ (-(1 / 2) : ℝ) * R.Ξ n + R.A n)
* [替] BudgetChain.lean:core
  前 (c : Consts) (hc : c.Valid) {h τ p : ℝ} {N : ℕ} (hh : 0 < h) (hh1 : h ≤ 1)
  今 (c : Consts) (hc : c.Valid) {h τ p q : ℝ} {N : ℕ} (hh : 0 < h) (hh1 : h ≤ 1)
  前 (d1 d2 d3 d4 d5 d6 d7 : ι → ℕ → ℝ) (A E U s Jr Ωr : ℕ → ℝ)
  今 (d1 d2 d3 d4 d5 d6 d7 : ι → ℕ → ℝ) (A E U Ξ s Jr Ωr : ℕ → ℝ)
  前 {a2 a3 a5 θ k6 l6 k7 l7 x4 : ℝ}
  今 {a2 a3 a5 θ k6 l6 k7 l7 x4 eΞ eA : ℝ}
  前 (hx4 : x4 ≤ h ^ θ)
  前 (R1 : ∀ n < N, nrm (fun e => d1 e n) ≤ c.C1 * h ^ (8:ℝ))
  今 (hx4 : x4 ≤ h ^ θ) (tΞ : θ ≤ q + eΞ) (tA : θ ≤ p + eA)
  今 (R1 : ∀ n < N, nrm (fun e => d1 e n) ≤ c.C1 * h ^ (7:ℝ))
  前 ≤ c.C4 * τ * (E n + U n + U (n + 1) + h ^ (-3:ℝ) * E n * U (n + 1) + h ^ (4:ℝ) + x4))
  今 ≤ c.C4 * τ * (E n + U n + U (n + 1) + h ^ (-3:ℝ) * E n * U (n + 1) + h ^ (4:ℝ) + x4)
  今 + (c.C4 * h ^ eΞ * (τ * Ξ n) + c.C4 * h ^ eA * (τ * A n)))
  今 (N3 : ∑ n ∈ range N, τ * Ξ n ≤ c.KΞ * h ^ q)
* [替] BudgetChain.lean:L_all
  前 R.F ≤ c.C * R.h ^ (R.p - 1 / 2)
  今 R.F ≤ c.C * R.h ^ R.q
* [替] BudgetChain.lean:L_band
  前 R.FBand ≤ c.C * R.h ^ (R.p - 1 / 2)
  今 R.FBand ≤ c.C * R.h ^ R.q
* [替] BudgetChain.lean:L_max
  前 |R.Q e| ≤ c.C * R.h ^ (R.p - 1)
  今 |R.Q e| ≤ c.C * R.h ^ (R.q - 1 / 2)
* [新] BudgetChain.lean:order_all_now
  今 theorem order_all_now (c : Consts) (hc : c.Valid) :
  今 ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι),
  今 (∀ α, AllBoxes c (R α) ∧ (R α).q = (R α).p - 1) → ∀ α,
  今 ((R α).p = 4 → (R α).F ≤ C * (R α).h ^ (3:ℝ))
  今 ∧ ((R α).p = 7 / 2 → (R α).F ≤ C * (R α).h ^ (5 / 2 : ℝ))
* [新] BudgetChain.lean:order_all_beta2
  今 theorem order_all_beta2 (c : Consts) (hc : c.Valid) :
  今 ∃ C : ℝ, ∀ (P ι : Type) [Fintype ι] (R : P → Run ι),
  今 (∀ α, AllBoxes c (R α) ∧ (R α).q = (R α).p - 1 / 2) → ∀ α,
  今 ((R α).p = 4 → (R α).F ≤ C * (R α).h ^ (7 / 2 : ℝ))
  今 ∧ ((R α).p = 7 / 2 → (R α).F ≤ C * (R α).h ^ (3:ℝ))
* [新] BudgetChain.lean:order_band
  今 theorem order_band (c : Consts) (hc : c.Valid) :
  今 ∃ C : ℝ, ∀ (P ι : Type) (R : P → Run ι), (∀ α, Band c (R α)) → ∀ α,
  今 ((R α).q = (R α).p - 1 → ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (3:ℝ))
  今 ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (5 / 2 : ℝ)))
  今 ∧ ((R α).q = (R α).p - 1 / 2 → ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (7 / 2 : ℝ))
  今 ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (3:ℝ)))
* [替] BudgetChain.lean:order_max
  前 ((R α).p = 7 / 2 → |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
  前 ∧ ((R α).p = 4 → |(R α).Q e| ≤ C * (R α).h ^ (3:ℝ))
  今 ((R α).q = (R α).p - 1 → ((R α).p = 4 → |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
  今 ∧ ((R α).p = 7 / 2 → |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ)))
  今 ∧ ((R α).q = (R α).p - 1 / 2 → ((R α).p = 4 → |(R α).Q e| ≤ C * (R α).h ^ (3:ℝ))
  今 ∧ ((R α).p = 7 / 2 → |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ)))
* [新] BudgetChain.lean:Run.rest
  今 noncomputable def Run.rest (R : Run ι) (e : ι) : ℝ := ∑ n ∈ range R.N,
  今 (R.d1 e n + R.d2 e n + R.d3 e n + 0 + R.d5 e n + R.d6 e n + R.d7 e n)
* [新] BudgetChain.lean:Run.part4
  今 noncomputable def Run.part4 (R : Run ι) (e : ι) : ℝ := ∑ n ∈ range R.N, R.d4 e n
* [新] BudgetChain.lean:Q_split
  今 theorem Q_split {c : Consts} {R : Run ι} (H : Base c R) :
  今 R.Q = fun e => R.rest e + R.part4 e
* [新] BudgetChain.lean:Consts.C_drop4
  今 theorem Consts.C_drop4 {c : Consts} (hc : c.Valid) : ({ c with C4 := 0 } : Consts).C ≤ c.C
* [新] BudgetChain.lean:rest_all
  今 theorem rest_all [Fintype ι] (c : Consts) (hc : c.Valid) (R : Run ι) (H : AllBoxes c R) :
  今 nrmAll R.h R.rest ≤ c.C * R.h ^ (R.p - 1 / 2)
* [新] BudgetChain.lean:part4_core
  今 theorem part4_core (nrm : (ι → ℝ) → ℝ)
  今 (add : ∀ u v : ι → ℝ, nrm (fun e => u e + v e) ≤ nrm u + nrm v)
  今 (sub : ∀ (N : ℕ) (v : ℕ → ι → ℝ),
  今 nrm (fun e => ∑ n ∈ range N, v n e) ≤ ∑ n ∈ range N, nrm (v n))
  今 (zero : nrm (fun _ => 0) ≤ 0) (c : Consts) (hc : c.Valid) (R : Run ι) (H : Base c R)
  今 (N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q) {θ x4 eΞ eA : ℝ} (tp : θ ≤ R.p)
  今 (t4 : θ ≤ 4) (hx4 : x4 ≤ R.h ^ θ) (tΞ : θ ≤ R.q + eΞ) (tA : θ ≤ R.p + eA)
  今 (R4 : ∀ n < R.N, nrm (fun e => R.d4 e n) ≤ c.C4 * R.τ * (R.X n + x4)
  今 + (c.C4 * R.h ^ eΞ * (R.τ * R.Ξ n) + c.C4 * R.h ^ eA * (R.τ * R.A n))) :
  今 nrm R.part4 ≤ c.C * R.h ^ θ
* [替] BudgetChain.lean:exConsts
  前 noncomputable def exConsts : Consts := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1⟩
  今 noncomputable def exConsts : Consts := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1⟩
* [替] BudgetChain.lean:exRun
  今 q := p - 1 / 2
  今 Ξ := fun _ => 0
* [新] BudgetChain.lean:ex_q
  今 theorem ex_q {q : ℝ} : (exRun h N p q).p - 1 ≤ (exRun h N p q).q
  今 ∧ (exRun h N p q).q ≤ (exRun h N p q).p - 1 / 2
* [新] BudgetChain.lean:ex_N3
  今 theorem ex_N3 (hh : 0 < h) (q : ℝ) :
  今 ∑ n ∈ range (exRun h N p q).N, (exRun h N p q).τ * (exRun h N p q).Ξ n
  今 ≤ exConsts.KΞ * (exRun h N p q).h ^ (exRun h N p q).q
* [新] BudgetNow.lean:abs_le_nrmAll
  今 theorem abs_le_nrmAll [Fintype ι] {h : ℝ} (hh : 0 < h) (v : ι → ℝ) (e : ι) :
  今 |v e| ≤ h ^ (-1:ℝ) * nrmAll h v
* [替] BudgetNow.lean:L_max_direct
  前 (e : ι) : |R.Q e| ≤ c.C * R.h ^ (R.p - 3 / 2)
  今 (R4 : ∀ n < R.N, ∀ e, |R.d4 e n|
  今 ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ) + R.h ^ (-(1 / 2) : ℝ) * R.Ξ n + R.A n))
  今 (e : ι) : |R.Q e| ≤ 2 * c.C * R.h ^ (R.p - 3 / 2)
* [新] BudgetNow.lean:nrmBand_le_nrmAll
  今 theorem nrmBand_le_nrmAll [Fintype ι] {h : ℝ} (hh : 0 < h) (B : Finset ι) {cB : ℝ} (hcB : 0 < cB)
  今 (G3 : cB * h ^ (-1:ℝ) ≤ (B.card : ℝ)) (v : ι → ℝ) :
  今 nrmBand B v ≤ nrmAll h v / (√cB * h ^ (1 / 2 : ℝ))
* [替] BudgetNow.lean:L_band_direct
  前 {cB : ℝ} (hcB : 0 < cB) (G3 : cB * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ)) :
  前 R.FBand ≤ c.C / √cB * R.h ^ (R.p - 1)
  今 {cB : ℝ} (hcB : 0 < cB) (G3 : cB * R.h ^ (-1:ℝ) ≤ (R.band.card : ℝ))
  今 (R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n)
  今 ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)) :
  今 R.FBand ≤ (c.C / √cB + c.C) * R.h ^ (R.p - 1)
* [替] BudgetNow.lean:order_direct
  前 ((R α).p = 4 →
  前 (∀ e, |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
  前 ∧ (cB * (R α).h ^ (-1:ℝ) ≤ ((R α).band.card : ℝ) → (R α).FBand ≤ C * (R α).h ^ (3:ℝ)))
  前 ∧ ((R α).p = 7 / 2 →
  前 (∀ e, |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ))
  前 ∧ (cB * (R α).h ^ (-1:ℝ) ≤ ((R α).band.card : ℝ)
  前 → (R α).FBand ≤ C * (R α).h ^ (5 / 2 : ℝ)))
  今 ((∀ n < (R α).N, ∀ e, |(R α).d4 e n| ≤ c.C4 * (R α).τ * ((R α).X n + (R α).h ^ (7 / 2 : ℝ)
  今 + (R α).h ^ (-(1 / 2) : ℝ) * (R α).Ξ n + (R α).A n)) →
  今 ((R α).p = 4 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (5 / 2 : ℝ))
  今 ∧ ((R α).p = 7 / 2 → ∀ e, |(R α).Q e| ≤ C * (R α).h ^ (2:ℝ)))
  今 ∧ (cB * (R α).h ^ (-1:ℝ) ≤ ((R α).band.card : ℝ) →
  今 (∀ n < (R α).N, nrmBand (R α).band (fun e => (R α).d4 e n)
  今 ≤ c.C4 * (R α).τ * ((R α).X n + (R α).Ξ n + (R α).h ^ (1 / 2 : ℝ) * (R α).A n)) →
  今 ((R α).p = 4 → (R α).FBand ≤ C * (R α).h ^ (3:ℝ))
  今 ∧ ((R α).p = 7 / 2 → (R α).FBand ≤ C * (R α).h ^ (5 / 2 : ℝ)))
* [替] BudgetNow.lean:L_max_assuming_Z2max
  前 |R.Q e| ≤ c.C * R.h ^ (R.p - 1)
  今 |R.Q e| ≤ c.C * R.h ^ (R.q - 1 / 2)
* [替] BudgetNow.lean:L_band_assuming_Zband
  前 R.FBand ≤ c.C * R.h ^ (R.p - 1 / 2)
  今 R.FBand ≤ c.C * R.h ^ R.q
* [替] BudgetNow.lean:MaxRows
  前 R1 : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ c.C1 * R.h ^ (8:ℝ)
  今 q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  今 N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  今 R1 : ∀ n < R.N, ∀ e, |R.d1 e n| ≤ c.C1 * R.h ^ (7:ℝ)
  前 R4 : ∀ n < R.N, ∀ e, |R.d4 e n| ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ))
  今 R4 : ∀ n < R.N, ∀ e, |R.d4 e n|
  今 ≤ c.C4 * R.τ * (R.X n + R.h ^ (7 / 2 : ℝ) + R.h ^ (-(1 / 2) : ℝ) * R.Ξ n + R.A n)
* [替] BudgetNow.lean:GapRun
  今 ω : ℕ → ℝ
* [替] BudgetNow.lean:GapConsts
  今 Kω : ℝ
* [替] BudgetNow.lean:GapConsts.Valid
  今 Kω : 0 ≤ g.Kω
* [替] BudgetNow.lean:Z2MaxParts
  今 + R.h ^ (-(1 / 2) : ℝ) * G.ω n
  今 ω_sum : ∑ n ∈ range R.N, G.ω n ≤ g.Kω * R.h ^ R.p
* [替] BudgetNow.lean:GapConsts.KJmax
  前 g.LΛ * g.Kρ + g.Ce * (√c.T * c.KA + c.T * c.KE) + g.Cξ * c.T * g.KΞ + g.Cs * c.T
  今 g.LΛ * g.Kρ + g.Ce * (√c.T * c.KA + c.T * c.KE) + g.Cξ * c.T * g.KΞ + g.Cs * c.T + g.Kω
* [替] BudgetNow.lean:Z2AllParts
  今 + G.ω n
  今 ω_sum : ∑ n ∈ range R.N, G.ω n ≤ g.Kω * R.h ^ R.p
* [替] BudgetNow.lean:GapConsts.KJall
  前 g.Cρ * g.Kρ + g.C3p * (c.T + (√c.T * c.KA + c.T * c.KE)) + g.cξ * c.T * g.KΞ
  今 g.Cρ * g.Kρ + g.C3p * (c.T + (√c.T * c.KA + c.T * c.KE)) + g.cξ * c.T * g.KΞ + g.Kω
* [替] BudgetNow.lean:BandRowsStatic
  前 R1 : ∀ n < R.N, nrmBand R.band (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (8:ℝ)
  今 q_range : R.p - 1 ≤ R.q ∧ R.q ≤ R.p - 1 / 2
  今 N3 : ∑ n ∈ range R.N, R.τ * R.Ξ n ≤ c.KΞ * R.h ^ R.q
  今 R1 : ∀ n < R.N, nrmBand R.band (fun e => R.d1 e n) ≤ c.C1 * R.h ^ (7:ℝ)
  前 R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n) ≤ c.C4 * R.τ * R.X n
  今 R4 : ∀ n < R.N, nrmBand R.band (fun e => R.d4 e n)
  今 ≤ c.C4 * R.τ * (R.X n + R.Ξ n + R.h ^ (1 / 2 : ℝ) * R.A n)
* [替] BudgetNow.lean:exRunJ
  今 q := p - 1 / 2
  今 Ξ := fun _ => 0
* [新] BudgetNow.lean:exJ_N3
  今 theorem exJ_N3 (hh : 0 < h) : ∑ _n ∈ range N, h ^ 2 * (0:ℝ) ≤ 1 * h ^ (p - 1 / 2)
* [替] BudgetNow.lean:exGap
  前 noncomputable def exGap : GapConsts := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1⟩
  今 noncomputable def exGap : GapConsts := ⟨1, 1, 1, 1, 1, 1, 1, 1, 1, 1⟩
* [替] BudgetNowLink.lean:crest_budget_direct
  前 (∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 3 / 2))
  前 ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) → Rb.FBand ≤ C * R.h ^ (pb - 1))
  今 ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
  今 + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)) →
  今 ∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 3 / 2))
  今 ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
  今 (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
  今 ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
  今 Rb.FBand ≤ C * R.h ^ (pb - 1))
* [替] BudgetNowLink.lean:crest_budget_direct_E2
  前 theorem crest_budget_direct_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts)
  前 (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts)
  前 (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
  今 theorem crest_budget_direct_E2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
  今 (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
  今 (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
  前 (∀ e, |Rb.Q e| ≤ C * R.h ^ ((4:ℝ) - 3 / 2))
  前 ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) → Rb.FBand ≤ C * R.h ^ ((4:ℝ) - 1))
  今 ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
  今 + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)) →
  今 ∀ e, |Rb.Q e| ≤ C * R.h ^ ((4:ℝ) - 3 / 2))
  今 ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
  今 (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
  今 ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
  今 Rb.FBand ≤ C * R.h ^ ((4:ℝ) - 1))
* [替] BudgetNowLink.lean:crest_budget_direct_noE2
  前 theorem crest_budget_direct_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts)
  前 (hs : s.Valid) (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts)
  前 (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
  今 theorem crest_budget_direct_noE2 (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
  今 (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
  今 (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) {cB : ℝ}
  前 (∀ e, |Rb.Q e| ≤ C * R.h ^ ((7 / 2 : ℝ) - 3 / 2))
  前 ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) → Rb.FBand ≤ C * R.h ^ ((7 / 2 : ℝ) - 1))
  今 ((∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
  今 + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)) →
  今 ∀ e, |Rb.Q e| ≤ C * R.h ^ ((7 / 2 : ℝ) - 3 / 2))
  今 ∧ (cB * R.h ^ (-1:ℝ) ≤ (Rb.band.card : ℝ) →
  今 (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
  今 ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)) →
  今 Rb.FBand ≤ C * R.h ^ ((7 / 2 : ℝ) - 1))
* [替] BudgetTotal.lean:TotalRows
  前 S1 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d1 e n| ≤ c.C1 * R.h ^ (8:ℝ)
  今 S1 : ∀ n < R.N, R.h ^ 2 * |∑ e, R.d1 e n| ≤ c.C1 * R.h ^ (7:ℝ)
  今 + c.C4 * R.τ * R.h ^ (3 / 2 : ℝ) * R.A n
* [替] BudgetTotal.lean:Consts.CSa
  前 + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1)
  今 + c.C4 * c.T * (c.KE + 2 * c.KU + c.KE * c.KU + 1) + c.C4 * (√c.T * c.KA + c.T * c.KE)
* [替] BudgetTotalLink.lean:TotalLink
  前 + g.C3p * Rb.τ * Rb.h ^ (1 / 2 : ℝ) * (Rb.h ^ (9 / 2 : ℝ) + Rb.A n) + g.cξ * Rb.τ * G.Ξ n
  今 + g.C3p * Rb.τ * Rb.h ^ (1 / 2 : ℝ) * (Rb.h ^ (9 / 2 : ℝ) + Rb.A n) + g.cξ * Rb.τ * G.Ξ n + G.ω n
  今 ω_sum : ∑ n ∈ range Rb.N, G.ω n ≤ g.Kω * Rb.h ^ Rb.p
  前 curve : ∀ n < R.N, G.Ξ n ≤ CΞ * (R.Ed n + R.X c.p)
  今 curve : ∀ n < R.N, G.Ξ n ≤ CΞ * (R.Edm n + R.X c.p)
* [替] BudgetTotalLink.lean:crest_inputs
  前 ∧ ∀ n ≤ R.N, R.Ed n + R.X c.p ≤ (c.K + 1) * sx * R.h ^ pb
  今 ∧ ∀ n ≤ R.N, R.Edm n + R.X c.p ≤ (c.K + 1) * sx * R.h ^ pb
- [消] ConvergenceChain.lean:budget_all_run
- [消] ConvergenceChain.lean:budget_max_run
* [新] ConvergenceChain.lean:Emx
  今 noncomputable def Emx (M n : ℕ) : ℝ := partialSups (fun k => R.En M k) n
* [新] ConvergenceChain.lean:Edm
  今 noncomputable def Edm (n : ℕ) : ℝ := partialSups (fun k => R.Ed k) n
* [新] ConvergenceChain.lean:En_le_Emx
  今 theorem En_le_Emx {M k n : ℕ} (hk : k ≤ n) : R.En M k ≤ R.Emx M n
* [新] ConvergenceChain.lean:Emx_nonneg
  今 theorem Emx_nonneg (M n : ℕ) : 0 ≤ R.Emx M n
* [新] ConvergenceChain.lean:Ed_le_Edm
  今 theorem Ed_le_Edm {k n : ℕ} (hk : k ≤ n) : R.Ed k ≤ R.Edm n
* [新] ConvergenceChain.lean:Edm_nonneg
  今 theorem Edm_nonneg (n : ℕ) : 0 ≤ R.Edm n
* [新] ConvergenceChain.lean:exists_Edm_eq
  今 theorem exists_Edm_eq (n : ℕ) : ∃ j ≤ n, R.Edm n = R.Ed j
* [替] ConvergenceChain.lean:Core
  前 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.En M n ^ 2
  今 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
* [替] ConvergenceChain.lean:SwRow
  前 ∑ n ∈ range M, ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2 ≤ s.CG * (R.h ^ 9 + R.Nsw * R.h ^ 10)
  今 ∑ n ∈ range M, ‖R.Γ M (n + 1) - R.Γ M n‖ ^ 2 ≤ s.CG * (R.h ^ 8 + R.Nsw * R.h ^ 10)
  前 + s.PF * (R.h ^ 8 + R.Nsw * R.h ^ 10) + s.PM * (R.h ^ 4 + √R.Nsw * R.h ^ 5) * m
  今 + s.PF * R.X c.p ^ 2 + s.PM * (R.h ^ 4 + √R.Nsw * R.h ^ 5) * m
* [替] ConvergenceChain.lean:horizon_step
  前 + ∑ k ∈ range M, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * R.Ed k ^ 2
  今 + ∑ k ∈ range M, (2 * c.CL * c.a1 ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
* [替] ConvergenceChain.lean:LocalAll
  前 R1 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d1 e n) ≤ cb.C1 * Rb.h ^ (8:ℝ)
  今 q_range : Rb.p - 1 ≤ Rb.q ∧ Rb.q ≤ Rb.p - 1 / 2
  今 N3 : ∑ n ∈ range Rb.N, Rb.τ * Rb.Ξ n ≤ cb.KΞ * Rb.h ^ Rb.q
  今 R1 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d1 e n) ≤ cb.C1 * Rb.h ^ (7:ℝ)
  前 R4 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d4 e n) ≤ cb.C4 * Rb.τ * Rb.X n
  今 R4 : ∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d4 e n)
  今 ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n)
* [替] ConvergenceChain.lean:LocalMax
  前 R1 : ∀ n < Rb.N, ∀ e, |Rb.d1 e n| ≤ cb.C1 * Rb.h ^ (8:ℝ)
  今 q_range : Rb.p - 1 ≤ Rb.q ∧ Rb.q ≤ Rb.p - 1 / 2
  今 N3 : ∑ n ∈ range Rb.N, Rb.τ * Rb.Ξ n ≤ cb.KΞ * Rb.h ^ Rb.q
  今 R1 : ∀ n < Rb.N, ∀ e, |Rb.d1 e n| ≤ cb.C1 * Rb.h ^ (7:ℝ)
  前 R4 : ∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ))
  今 R4 : ∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
  今 + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n)
* [新] ConvergenceChain.lean:allBoxes_of_local
  今 theorem allBoxes_of_local {ι : Type*} [Fintype ι] (c : Consts) (hc : c.Valid) (l : LinkConsts)
  今 (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx : ℝ} (s0 : 0 ≤ sx)
  今 (R : Run V) (Rb : BudgetChain.Run ι) (H : Core c R) (J : JRow c R) (Lo : LocalAll cb Rb)
  今 (Li : Link c l pb R Rb) (hh0 : R.h ≤ c.h0) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
  今 BudgetChain.AllBoxes (bridge c sx l cb) Rb
* [新] ConvergenceChain.lean:maxBox_of_local
  今 theorem maxBox_of_local {ι : Type*} (c : Consts) (hc : c.Valid) (l : LinkConsts)
  今 (hl : l.Valid) (cb : BudgetChain.Consts) (hcb : cb.Valid) {pb sx : ℝ} (s0 : 0 ≤ sx)
  今 (R : Run V) (Rb : BudgetChain.Run ι) (H : Core c R) (J : JRow c R) (Lm : LocalMax cb Rb)
  今 (Li : Link c l pb R Rb) (hh0 : R.h ≤ c.h0) (Xle : R.X c.p ≤ sx * R.h ^ pb) :
  今 BudgetChain.MaxBox (bridge c sx l cb) Rb
* [新] ConvergenceChain.lean:crest_X
  今 theorem crest_X (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
  今 (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
  今 (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
  今 (hpb : pb = 5 - κ / 2) :
  今 ∃ sx h0 : ℝ, 0 ≤ sx ∧ (bridge c sx l cb).Valid ∧ 0 < h0 ∧
  今 ∀ (V : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : Run V),
  今 Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb → R.h ≤ h0 →
  今 JRow c R ∧ R.h ≤ c.h0 ∧ R.X c.p ≤ sx * R.h ^ pb
* [新] ConvergenceChain.lean:crest_N3_now
  今 theorem crest_N3_now (c : Consts) (hc : c.Valid) (hp : c.p = 4) (s : SwConsts) (hs : s.Valid)
  今 (hJF : s.KA + s.CG + s.PF ≤ c.JF) (hJM : s.PM ≤ c.JM) (l : LinkConsts) (hl : l.Valid)
  今 (cb : BudgetChain.Consts) (hcb : cb.Valid) (Cc : ℝ) (hCc : 0 ≤ Cc) (κ pb : ℝ) (hκ : 2 ≤ κ)
  今 (hpb : pb = 5 - κ / 2) {CΞ : ℝ} (hCΞ : 0 ≤ CΞ) :
  今 ∃ K h0 : ℝ, 0 ≤ K ∧ 0 < h0 ∧ ∀ (V ι : Type) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  今 (R : Run V) (Rb : BudgetChain.Run ι),
  今 Core c R → SwRow c s R → R.Nsw ≤ Cc * R.h ^ (-κ) → R.R ≤ l.cR * R.h ^ pb →
  今 Link c l pb R Rb → R.h ≤ h0 →
  今 (∀ n < R.N, Rb.Ξ n ≤ CΞ * R.h ^ (-1:ℝ) * (R.Edm n + R.X c.p)) →
  今 ∑ n ∈ range Rb.N, Rb.τ * Rb.Ξ n ≤ K * Rb.h ^ (pb - 1)
* [替] ConvergenceChain.lean:crest_budget
  前 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ (pb - 1 / 2))
  前 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 1))
  今 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ Rb.q)
  今 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ (Rb.q - 1 / 2))
* [替] ConvergenceChain.lean:crest_budget_E2
  前 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ ((4:ℝ) - 1 / 2))
  前 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ ((4:ℝ) - 1))
  今 (LocalAll cb Rb → (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ))
  今 ∧ (Rb.q = 7 / 2 → Rb.F ≤ C * R.h ^ (7 / 2 : ℝ)))
  今 ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ))
  今 ∧ (Rb.q = 7 / 2 → |Rb.Q e| ≤ C * R.h ^ (3:ℝ)))
* [替] ConvergenceChain.lean:crest_budget_noE2
  前 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ ((7 / 2 : ℝ) - 1 / 2))
  前 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ ((7 / 2 : ℝ) - 1))
  今 (LocalAll cb Rb → (Rb.q = 5 / 2 → Rb.F ≤ C * R.h ^ (5 / 2 : ℝ))
  今 ∧ (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ)))
  今 ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 5 / 2 → |Rb.Q e| ≤ C * R.h ^ (2:ℝ))
  今 ∧ (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ)))
* [替] EqualFluids.lean:theorem_A_sum
  前 + ∑ k ∈ range M, (2 * c.CL * (1 + c.CT) ^ 2 * (R.τ + R.b k)) * R.Ed k ^ 2
  今 + ∑ k ∈ range M, (2 * c.CL * (1 + c.CT) ^ 2 * (R.τ + R.b k)) * R.Edm k ^ 2
* [新] GapSup.lean:thmP_now
  今 theorem thmP_now {N : ℕ} (Jinf ρ J D : Fin N → ℝ) {C₁ τ T h K R c₀ δ : ℝ} (hh : 0 < h)
  今 (hh1 : h ≤ 1) (hC : 0 ≤ C₁) (hτ : 0 ≤ τ) (hT : N * τ ≤ T) (hK : 0 ≤ K) (hc₀ : 0 ≤ c₀)
  今 (hρ0 : ∀ n, ρ n = 0) (hJ : ∀ n, 0 ≤ J n)
  今 (hpt : ∀ n, Jinf n ^ 2 ≤ ρ n ^ 2 + 2 * (J n * D n)) (hD : ∀ n, D n ≤ C₁ * τ)
  今 (hJsum : ∑ n, J n ≤ K * (h ^ (-(1 / 2) : ℝ) * (h ^ (4:ℝ) + R)))
  今 (hR : R ≤ c₀ * h ^ (5 / 2 + δ)) :
  今 ∑ n, h⁻¹ * Jinf n ≤ √(2 * C₁ * T * (K * (1 + c₀))) * h ^ (min (3 / 4) (δ / 2))
* [替] HorizonPartner.lean:CoreRest
  前 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.En M n ^ 2
  今 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
* [替] HorizonPartner.lean:crest_budget_partner
  前 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ (pb - 1 / 2))
  前 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ (pb - 1))
  今 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ Rb.q)
  今 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ (Rb.q - 1 / 2))
* [替] HorizonPartner.lean:crest_budget_E2_partner
  前 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ ((4:ℝ) - 1 / 2))
  前 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ ((4:ℝ) - 1))
  今 (LocalAll cb Rb → (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ))
  今 ∧ (Rb.q = 7 / 2 → Rb.F ≤ C * R.h ^ (7 / 2 : ℝ)))
  今 ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ))
  今 ∧ (Rb.q = 7 / 2 → |Rb.Q e| ≤ C * R.h ^ (3:ℝ)))
* [替] HorizonPartner.lean:crest_budget_noE2_partner
  前 (LocalAll cb Rb → Rb.F ≤ C * R.h ^ ((7 / 2 : ℝ) - 1 / 2))
  前 ∧ (LocalMax cb Rb → ∀ e, |Rb.Q e| ≤ C * R.h ^ ((7 / 2 : ℝ) - 1))
  今 (LocalAll cb Rb → (Rb.q = 5 / 2 → Rb.F ≤ C * R.h ^ (5 / 2 : ℝ))
  今 ∧ (Rb.q = 3 → Rb.F ≤ C * R.h ^ (3:ℝ)))
  今 ∧ (LocalMax cb Rb → ∀ e, (Rb.q = 5 / 2 → |Rb.Q e| ≤ C * R.h ^ (2:ℝ))
  今 ∧ (Rb.q = 3 → |Rb.Q e| ≤ C * R.h ^ (5 / 2 : ℝ)))
* [替] RemChain.lean:RowConsts
  今 Cq : ℝ
* [替] RemChain.lean:RowConsts.Valid
  今 Cq : 0 ≤ k.Cq
* [替] RemChain.lean:Cev
  前 noncomputable def Cev : ℝ := ∑ j, k.Se j
  今 noncomputable def Cev (T : ℝ) : ℝ := ∑ j, k.Se j + 2 * k.Cq * T
* [替] RemChain.lean:Fits
  前 Ce : k.Cev ≤ c.Ce
  今 Ce : k.Cev c.T ≤ c.Ce
  今 θ_le : c.θ ≤ 1
* [替] RemChain.lean:RowData
  今 ωq : ℕ → ℕ → ℝ
* [替] RemChain.lean:RowsAt
  前 row : ∀ i, ∀ n < M, A.t i M n ≤ R.τ * A.a i M n * A.gr M n + R.τ * A.β i M n * R.En M n
  前 + R.τ * k.kap i * R.En M n * A.gr M n + k.lam i * (R.τ + R.b n) * R.En M n ^ 2 + A.f i M n
  今 row : ∀ i, ∀ n < M, A.t i M n ≤ R.τ * A.a i M n * A.gr M n + R.τ * A.β i M n * R.Emx M n
  今 + R.τ * k.kap i * R.Emx M n * A.gr M n + k.lam i * (R.τ + R.b n) * R.Emx M n ^ 2 + A.f i M n
  前 + k.SL j * ∑ n ∈ range M, (R.τ + R.b n) * R.En M n ^ 2
  今 + k.SL j * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
  前 ≤ R.τ * (A.ρ M n + k.Cr * R.En M n + k.Cg * A.gr M n) + A.ω M n
  今 ≤ R.τ * (A.ρ M n + k.Cr * R.Emx M n + k.Cg * A.gr M n) + A.ω M n
  前 q_sum : ∑ n ∈ range M, ‖R.q' n‖ ≤ k.Q * R.X c.p
  今 q_row : ∀ n < M, ‖R.q' n‖ ≤ k.Cq * (R.τ * R.h * R.Emx M n) + A.ωq M n
  今 ωq_sum : ∑ n ∈ range M, A.ωq M n ≤ k.Q * R.X c.p
* [替] RemChain.lean:RemGoal
  前 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.En M n ^ 2
  今 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
* [替] RemChain.lean:rem_at
  前 (hτb : R.τ ≤ k.τb) {A : RowData ι κ} {M : ℕ} (hM : M ≤ R.N) (rows : RowsAt c k R A M)
  今 (hτb : R.τ ≤ k.τb) (h1 : R.h ≤ 1) {A : RowData ι κ} {M : ℕ} (hM : M ≤ R.N)
  今 (rows : RowsAt c k R A M)
  前 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.En M n ^ 2
  今 + c.CL * ∑ n ∈ range M, (R.τ + R.b n) * R.Emx M n ^ 2
* [替] RemChain.lean:rem_of_rows
  前 (hτb : R.τ ≤ k.τb) {A : RowData ι κ} (rows : Rows c k R A) : RemGoal c R
  今 (hτb : R.τ ≤ k.τb) (h1 : R.h ≤ 1) {A : RowData ι κ} (rows : Rows c k R A) : RemGoal c R
* [替] RemChain.lean:core_of_rows
  前 (hτb : R.τ ≤ k.τb) {A : RowData ι κ} (rows : Rows c k R A) : Core c R
  今 (hτb : R.τ ≤ k.τb) (h1 : R.h ≤ 1) {A : RowData ι κ} (rows : Rows c k R A) : Core c R
* [替] RemChain.lean:rate_row
  前 theorem rate_row {τ b E G C σ t : ℝ} (hb : 0 ≤ b) (hC : 0 ≤ C)
  前 (h : t ≤ C * τ * E ^ 2 + C * τ * E * σ) :
  前 t ≤ τ * 0 * G + τ * (C * σ) * E + τ * 0 * E * G + C * (τ + b) * E ^ 2 + 0
  今 theorem rate_row {τ b E Ex G C σ t : ℝ} (hτ : 0 ≤ τ) (hb : 0 ≤ b) (hC : 0 ≤ C) (hσ : 0 ≤ σ)
  今 (hE : 0 ≤ E) (hEx : E ≤ Ex) (h : t ≤ C * τ * (E * Ex) + C * τ * E * σ) :
  今 t ≤ τ * 0 * G + τ * (C * σ) * Ex + τ * 0 * Ex * G + C * (τ + b) * Ex ^ 2 + 0
* [替] RemChain.lean:rem_187
  前 {A : RowData Row187 Sum187} (rows : Rows c k R A) : RemGoal c R
  今 (h1 : R.h ≤ 1) {A : RowData Row187 Sum187} (rows : Rows c k R A) : RemGoal c R
* [替] RemChain.lean:exK
  前 { η := 1 / 12, τb := 1, CK := 1, C4 := 1, Cr := 0, Cg := 0, Pr := 0, Pg := 0, W := 0, Q := 0,
  今 { η := 1 / 12, τb := 1, CK := 1, C4 := 1, Cr := 0, Cg := 0, Pr := 0, Pg := 0, W := 0,
  今 Cq := 0, Q := 0,
* [替] RemChain.lean:exA
  前 s := fun _ _ _ => 0, ρ := fun _ _ => 0, γ := fun _ _ => 0, ω := fun _ _ => 0 }
  今 s := fun _ _ _ => 0, ρ := fun _ _ => 0, γ := fun _ _ => 0, ω := fun _ _ => 0,
  今 ωq := fun _ _ => 0 }
- [消] ResidualLines.lean:part_a
* [替] ResidualLines.lean:Residual
  今 ωΓ : ℕ → ℝ
* [替] ResidualLines.lean:Residual.R
  前 + r.s n + r.t n + |r.α n| + r.ω n + r.j n)
  今 + r.s n + r.t n + |r.α n| + r.ω n + r.ωΓ n + r.j n)
* [替] ResidualLines.lean:Residual.Nonneg
  今 ωΓ : ∀ n < r.N, 0 ≤ r.ωΓ n
* [替] ResidualLines.lean:exResidual
  今 ωΓ := fun _ => 0
* [新] ResidualLines.lean:ya_all
  今 theorem ya_all {A Ξ : ℝ} (hΞ : 0 ≤ Ξ) :
  今 h ^ (5:ℝ) + h * Ξ + h ^ (1 / 2 : ℝ) * (A + E) ≤ X h E U U' + Ξ + h ^ (1 / 2 : ℝ) * A
* [新] ResidualLines.lean:ya_max
  今 theorem ya_max {A Ξ : ℝ} (hΞ : 0 ≤ Ξ) :
  今 h ^ (5:ℝ) + h ^ (1 / 2 : ℝ) * Ξ + (A + E)
  今 ≤ X h E U U' + h ^ (7 / 2 : ℝ) + h ^ (-(1 / 2) : ℝ) * Ξ + A
* [替] ResidualLines.lean:part_d
  前 theorem part_d {x Cd : ℝ} (hC : 0 ≤ Cd) (hx : |x| ≤ Cd * τ * (h ^ (1 / 2 : ℝ) * E + h * τ ^ 2)) :
  前 |x| ≤ Cd * (1 + c2 ^ 2) * τ * X h E U U'
  今 theorem part_d {x Cd Ξ : ℝ} (hC : 0 ≤ Cd) (hΞ : 0 ≤ Ξ)
  今 (hx : |x| ≤ Cd * τ * (h ^ (1 / 2 : ℝ) * E + h * τ ^ 2 + h * Ξ)) :
  今 |x| ≤ Cd * (1 + c2 ^ 2) * τ * (X h E U U' + Ξ)
* [替] ResidualLines.lean:part_e
  前 theorem part_e {x Ce : ℝ} (hC : 0 ≤ Ce) (hx : |x| ≤ Ce * τ * (h * E + h ^ (6:ℝ))) :
  前 |x| ≤ Ce * τ * X h E U U'
  今 theorem part_e {x Ce Ξ : ℝ} (hC : 0 ≤ Ce) (hΞ : 0 ≤ Ξ)
  今 (hx : |x| ≤ Ce * τ * (h * E + h ^ (6:ℝ) + h ^ (3 / 2 : ℝ) * Ξ)) :
  今 |x| ≤ Ce * τ * (X h E U U' + Ξ)
* [替] ResidualLines.lean:PartConsts.Cmax
  前 k.Ca + k.Cc * k.c2 ^ 2 + k.Cd * (1 + k.c2 ^ 2) + k.Ce + k.Cf + k.Cg
  今 k.Cc * k.c2 ^ 2 + k.Cd * (1 + k.c2 ^ 2) + k.Ce + k.Cf + k.Cg
* [替] ResidualLines.lean:PartConsts.C4
  前 noncomputable def PartConsts.C4 (k : PartConsts) : ℝ := (1 + √k.cE) * k.Cmax + k.Cb
  今 noncomputable def PartConsts.C4 (k : PartConsts) : ℝ := (1 + √k.cE) * k.Cmax + k.Ca + k.Cb
* [替] ResidualLines.lean:Pieces.rest
  前 P.va e + P.vc e + P.vd e + P.ve e + P.vf e + P.vg e + P.vh e + P.vi e
  今 P.vc e + P.vd e + P.ve e + P.vf e + P.vg e + P.vh e + P.vi e
* [替] ResidualLines.lean:Pieces.total
  前 def Pieces.total {ι : Type*} (P : Pieces ι) (e : ι) : ℝ := P.rest e + P.vb e
  今 def Pieces.total {ι : Type*} (P : Pieces ι) (e : ι) : ℝ := P.rest e + (P.va e + P.vb e)
* [替] ResidualLines.lean:Bounds
  前 structure Bounds {ι : Type*} [Fintype ι] (k : PartConsts) (h τ E U' εm ε' : ℝ) (band : Finset ι)
  前 (P : Pieces ι) : Prop where
  前 ra : ∀ e, |P.va e| ≤ k.Ca * τ * h ^ (5:ℝ)
  前 rb_all : BudgetChain.nrmAll h P.vb ≤ k.Cb * τ * h ^ (4:ℝ)
  前 rb_band : BudgetChain.nrmBand band P.vb ≤ k.Cb * τ * h ^ (4:ℝ)
  前 rb_max : ∀ e, |P.vb e| ≤ k.Cb * τ * h ^ (7 / 2 : ℝ)
  今 structure Bounds {ι : Type*} [Fintype ι] (k : PartConsts) (h τ E U' A Ξ εm ε' : ℝ)
  今 (band : Finset ι) (P : Pieces ι) : Prop where
  今 ra_all : BudgetChain.nrmAll h P.va
  今 ≤ k.Ca * τ * (h ^ (5:ℝ) + h * Ξ + h ^ (1 / 2 : ℝ) * (A + E))
  今 ra_band : BudgetChain.nrmBand band P.va
  今 ≤ k.Ca * τ * (h ^ (5:ℝ) + h * Ξ + h ^ (1 / 2 : ℝ) * (A + E))
  今 ra_max : ∀ e, |P.va e| ≤ k.Ca * τ * (h ^ (5:ℝ) + h ^ (1 / 2 : ℝ) * Ξ + (A + E))
  今 rb_all : BudgetChain.nrmAll h P.vb ≤ k.Cb * τ * (h ^ (4:ℝ) + Ξ)
  今 rb_band : BudgetChain.nrmBand band P.vb ≤ k.Cb * τ * (h ^ (4:ℝ) + Ξ)
  今 rb_max : ∀ e, |P.vb e| ≤ k.Cb * τ * (h ^ (7 / 2 : ℝ) + h ^ (-(1 / 2) : ℝ) * Ξ)
  前 rd : ∀ e, |P.vd e| ≤ k.Cd * τ * (h ^ (1 / 2 : ℝ) * E + h * τ ^ 2)
  前 re : ∀ e, |P.ve e| ≤ k.Ce * τ * (h * E + h ^ (6:ℝ))
  今 rd : ∀ e, |P.vd e| ≤ k.Cd * τ * (h ^ (1 / 2 : ℝ) * E + h * τ ^ 2 + h * Ξ)
  今 re : ∀ e, |P.ve e| ≤ k.Ce * τ * (h * E + h ^ (6:ℝ) + h ^ (3 / 2 : ℝ) * Ξ)
  今 A_nonneg : 0 ≤ A
  今 Ξ_nonneg : 0 ≤ Ξ
* [替] ResidualLines.lean:rest_max
  前 theorem rest_max (hk : k.Valid) (S : Step h τ k.c1 k.c2 E U U') (H : Bounds k h τ E U' εm ε' band P)
  前 (e : ι) : |P.rest e| ≤ k.Cmax * τ * X h E U U'
  今 theorem rest_max (hk : k.Valid) (S : Step h τ k.c1 k.c2 E U U')
  今 (H : Bounds k h τ E U' A Ξ εm ε' band P) (e : ι) :
  今 |P.rest e| ≤ k.Cmax * τ * (X h E U U' + Ξ)
* [替] ResidualLines.lean:R4_of_parts
  前 (G2 : (Fintype.card ι : ℝ) ≤ k.cE * h ^ (-2:ℝ)) (H : Bounds k h τ E U' εm ε' band P) :
  前 BudgetChain.nrmAll h P.total ≤ k.C4 * τ * X h E U U'
  前 ∧ BudgetChain.nrmBand band P.total ≤ k.C4 * τ * X h E U U'
  前 ∧ ∀ e, |P.total e| ≤ k.C4 * τ * (X h E U U' + h ^ (7 / 2 : ℝ))
  今 (G2 : (Fintype.card ι : ℝ) ≤ k.cE * h ^ (-2:ℝ)) (H : Bounds k h τ E U' A Ξ εm ε' band P) :
  今 BudgetChain.nrmAll h P.total ≤ k.C4 * τ * (X h E U U' + Ξ + h ^ (1 / 2 : ℝ) * A)
  今 ∧ BudgetChain.nrmBand band P.total ≤ k.C4 * τ * (X h E U U' + Ξ + h ^ (1 / 2 : ℝ) * A)
  今 ∧ ∀ e, |P.total e|
  今 ≤ k.C4 * τ * (X h E U U' + h ^ (7 / 2 : ℝ) + h ^ (-(1 / 2) : ℝ) * Ξ + A)
* [替] ResidualLines.lean:R4_fields
  前 (H : ∀ n < Rb.N, Bounds k Rb.h Rb.τ (Rb.E n) (Rb.U (n + 1)) (εm n) (ε' n) Rb.band (P n)) :
  前 (∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d4 e n) ≤ cb.C4 * Rb.τ * Rb.X n)
  前 ∧ (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n) ≤ cb.C4 * Rb.τ * Rb.X n)
  前 ∧ (∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)))
  今 (H : ∀ n < Rb.N, Bounds k Rb.h Rb.τ (Rb.E n) (Rb.U (n + 1)) (Rb.A n) (Rb.Ξ n) (εm n) (ε' n)
  今 Rb.band (P n)) :
  今 (∀ n < Rb.N, BudgetChain.nrmAll Rb.h (fun e => Rb.d4 e n)
  今 ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n))
  今 ∧ (∀ n < Rb.N, BudgetChain.nrmBand Rb.band (fun e => Rb.d4 e n)
  今 ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.Ξ n + Rb.h ^ (1 / 2 : ℝ) * Rb.A n))
  今 ∧ (∀ n < Rb.N, ∀ e, |Rb.d4 e n| ≤ cb.C4 * Rb.τ * (Rb.X n + Rb.h ^ (7 / 2 : ℝ)
  今 + Rb.h ^ (-(1 / 2) : ℝ) * Rb.Ξ n + Rb.A n))
* [替] ResidualLines.lean:exPieces
  前 def exPieces : Pieces Bool := ⟨fun _ => 1, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0,
  今 def exPieces : Pieces Bool := ⟨fun _ => 0, fun _ => 0, fun _ => 1, fun _ => 0, fun _ => 0,
* [替] ResidualLines.lean:example_holds
  前 ∧ Bounds exConsts 1 1 0 0 0 0 (univ : Finset Bool) exPieces
  今 ∧ Bounds exConsts 1 1 0 0 0 0 0 0 (univ : Finset Bool) exPieces
- [消] SwitchRows.lean:lemmaG_sum9
* [替] SwitchRows.lean:TabConsts
  今 Cρ : ℝ
  今 CR : ℝ
* [替] SwitchRows.lean:TabConsts.Valid
  今 Cρ : 0 ≤ t.Cρ
  今 CR : 0 ≤ t.CR
* [新] SwitchRows.lean:PF0
  今 noncomputable def PF0 : ℝ :=
  今 t.CI + 2 * t.C1 ^ 2 * c.T * t.ν⁻¹ + 2 * t.C2 ^ 2 * c.T * t.ν⁻¹
  今 + 2 * t.C4 ^ 2 * c.T * t.ν⁻¹ + t.C8 * c.T
  今 + 2 * t.C9 ^ 2 * c.c2 ^ 2 * c.T * t.ν⁻¹
  今 + t.C10 * c.c2 * √(c.T / c.c1) * (1 / 2)
  今 + t.Cii * (t.CA + t.Cg) * c.c2 ^ 4 + t.Cii * t.CP ^ 2 * c.c2 * c.T
* [新] SwitchRows.lean:PF1
  今 noncomputable def PF1 : ℝ :=
  今 (t.C2 + t.C4 + t.C9 * c.c2) * (1 / 2 * (t.Cρ + c.T)) + t.CR
* [替] SwitchRows.lean:PF
  前 noncomputable def PF : ℝ :=
  前 t.CI + 2 * t.C1 ^ 2 * c.T * t.ν⁻¹ + (2 * t.C2 ^ 2 * c.T * t.ν⁻¹ + t.C2 * c.T)
  前 + (2 * t.C4 ^ 2 * c.T * t.ν⁻¹ + t.C4 * c.T) + t.C8 * c.T
  前 + (2 * t.C9 ^ 2 * c.c2 ^ 2 * c.T * t.ν⁻¹ + t.C9 * c.c2 * c.T)
  前 + t.C10 * c.c2 * √(c.T / c.c1) * (1 / 2)
  前 + t.Cii * (t.CA + t.Cg) * c.c2 ^ 4 + t.Cii * t.CP ^ 2 * c.c2 * c.T
  今 noncomputable def PF : ℝ := t.PF0 c + t.PF1 c
* [替] SwitchRows.lean:PM
  前 t.CI + t.C2 * c.T + t.C5 * c.T + t.C6 * c.c2 * c.T + t.C7 * √(c.T / c.c1) + t.C9 * c.c2 * c.T
  今 t.CI + t.C2 * c.T + t.C4 * c.T + t.C5 * c.T + t.C6 * c.c2 * c.T + t.C7 * √(c.T / c.c1) + t.C9 * c.c2 * c.T
* [新] SwitchRows.lean:PF0_nonneg
  今 theorem PF0_nonneg (hc : c.Valid) (ht : t.Valid) : 0 ≤ t.PF0 c
* [替] SwitchRows.lean:Aux
  今 ρ : ℕ → ℕ → ℝ
  今 res : ℕ → ℕ → ℝ
* [替] SwitchRows.lean:Tab
  今 ρ_sum : ∀ M ≤ R.N, R.Win c.ε c.q M → ∑ n ∈ range M, R.τ * a.ρ M n ^ 2 ≤ t.Cρ * R.X c.p ^ 2
  今 res_sum : ∀ M ≤ R.N, R.Win c.ε c.q M →
  今 ∑ n ∈ range M, a.res M n ≤ t.CR * (R.h ^ 4 * √R.h) * R.R
  前 pair R M 0 ≤ a.sw M 0 + a.p1 M 0 + a.p2 M 0 + a.pe0 M
  今 pair R M 0 ≤ a.sw M 0 + a.p1 M 0 + a.p2 M 0 + a.res M 0 + a.pe0 M
  前 pair R M (k + 1) ≤ a.sw M (k + 1) + a.p1 M (k + 1) + a.p2 M (k + 1)
  今 pair R M (k + 1) ≤ a.sw M (k + 1) + a.p1 M (k + 1) + a.p2 M (k + 1) + a.res M (k + 1)
  前 a.p2 M n ≤ t.C2 * R.τ * (R.h ^ 4 + R.En M n + √R.h * a.D M n) * (R.h ^ 4 * √R.h)
  今 a.p2 M n ≤ t.C2 * R.τ * (a.ρ M n + R.Emx M n + √R.h * a.D M n) * (R.h ^ 4 * √R.h)
  前 a.p4 M k ≤ t.C4 * R.τ * (a.D M k + R.h ^ 4) * (R.h ^ 4 * √R.h)
  今 a.p4 M k ≤ t.C4 * R.τ * (a.D M k + a.ρ M k + R.Emx M k) * (R.h ^ 4 * √R.h)
  前 a.p5 M k ≤ t.C5 * R.τ * R.h ^ 4 * R.En M k
  今 a.p5 M k ≤ t.C5 * R.τ * R.h ^ 4 * R.Emx M k
  前 a.p6 M k ≤ t.C6 * (R.τ / R.h) ^ 2 * R.En M k * (R.h ^ 4 * √R.h)
  今 a.p6 M k ≤ t.C6 * (R.τ / R.h) ^ 2 * R.Emx M k * (R.h ^ 4 * √R.h)
  前 a.p7 M k ≤ t.C7 * R.h ^ 6 * (√(a.cnt k) * R.En M k)
  今 a.p7 M k ≤ t.C7 * R.h ^ 6 * (√(a.cnt k) * R.Emx M k)
  前 a.p9 M k ≤ t.C9 * (R.τ / R.h) * R.τ * (R.h ^ 4 + R.En M k + √R.h * a.D M k) * (R.h ^ 4 * √R.h)
  今 a.p9 M k ≤ t.C9 * (R.τ / R.h) * R.τ * (a.ρ M k + R.Emx M k + √R.h * a.D M k)
  今 * (R.h ^ 4 * √R.h)
  前 a.p10 M k ≤ t.C10 * (R.τ / R.h) * (√(a.cnt k) * R.h ^ 6 + R.h * √R.h * R.En M k)
  今 a.p10 M k ≤ t.C10 * (R.τ / R.h) * (√(a.cnt k) * R.h ^ 6 + R.h * √R.h * R.Emx M k)
* [替] SwitchRows.lean:pairs_of_tab
  前 theorem pairs_of_tab {c : Consts} (hc : c.Valid) {t : TabConsts} (ht : t.Valid) {a : Aux}
  今 theorem pairs_of_tab {c : Consts} (hc : c.Valid) (hp4 : c.p = 4) {t : TabConsts} (ht : t.Valid) {a : Aux}
  前 + t.PF c * (R.h ^ 8 + R.Nsw * R.h ^ 10) + t.PM c * (R.h ^ 4 + √R.Nsw * R.h ^ 5) * m
  今 + t.PF c * R.X c.p ^ 2 + t.PM c * (R.h ^ 4 + √R.Nsw * R.h ^ 5) * m
* [替] SwitchRows.lean:swRow_of_tab
  前 theorem swRow_of_tab {c : Consts} (hc : c.Valid) {t : TabConsts} (ht : t.Valid) {a : Aux}
  前 {R : Run V} (H : Core c R) (h1 : R.h ≤ 1) (Tb : Tab c t a R)
  前 (slip9 : ∀ M ≤ R.N, R.Win c.ε c.q M → ∑ n ∈ range M, a.sl M n ≤ t.CS * R.h ^ 9) :
  今 theorem swRow_of_tab {c : Consts} (hc : c.Valid) (hp : c.p = 4) {t : TabConsts} (ht : t.Valid)
  今 {a : Aux} {R : Run V} (H : Core c R) (h1 : R.h ≤ 1) (Tb : Tab c t a R) :
* [替] SwitchRows.lean:exTab
  前 { ν := 1, KA := 0, CGl := 0, CS := 0, CA := 0, Cg := 0, CP := 0, Cii := 0, CI := 0, C1 := 0,
  今 { ν := 1, KA := 0, CGl := 0, CS := 0, CA := 0, Cg := 0, CP := 0, Cii := 0, CI := 0, Cρ := 0,
  今 CR := 0, C1 := 0,
* [替] SwitchRows.lean:exAux
  前 { D := fun _ _ => 0, cnt := fun _ => 0, sl := fun _ _ => 0, locG := fun _ _ => 0,
  今 { D := fun _ _ => 0, ρ := fun _ _ => 0, res := fun _ _ => 0, cnt := fun _ => 0, sl := fun _ _ => 0, locG := fun _ _ => 0,
* [替] SwitchRows.lean:nonvacuous
  前 ∧ (∀ M ≤ R.N, R.Win (exConsts 4).ε (exConsts 4).q M →
  前 ∑ n ∈ range M, a.sl M n ≤ exTab.CS * R.h ^ 9)
```

