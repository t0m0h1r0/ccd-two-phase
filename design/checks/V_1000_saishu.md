副：V-1000-saishu
枝：v/1000-saishu
先に見た物：票の文（対象の commit・問い・書く限り）。対象の commit の字（下の「読んだ範囲」）。そのうち台帳 `docs/theory/deps.yaml` の頭の注「lean の限り」（`Core.Rem` は結論と同じ強さ、と書く 1 行。#1007 の監査と決めの番号を名指す）は、自分の判定を書く前に読んだ（票が名指した「台帳の差分」の内）。PR と票の投稿・`design/checks` の `V_` の紙・`v/` の枝・commit の文は開いていない。差分に在る `design/checks` の 4 つの紙（`1000_naoshi2.md` ほか）は、`--stat` の名前だけ見て、中は開いていない。証明の中身（tactic）は、ファイルを丸ごと表示した時に画面に入ったが、追っていない（判定に使っていない）。

# PR #1000「重・定理」の最終の通し（文の強さ。1 体・1 回）

## 結論：要修正（Major 1、Minor 4。Critical は無い）

問い：積んだ 1 本の主な定理の Lean の文は、紙（187・192）の対応する文と同じ強さか。仮定の欄に、紙より強い物・紙に無い物・結論と同じ強さの物が、断り無しに残っていないか。

1. **同じ強さか**：192 の定理 L（(L-全)(L-帯)(L-大)）と全運動量（10 節）は、Lean の主な文（`L_all_Ω`・`L_band_Ω`・`L_max_EU_Ω`・`order_total_Ω`）が、仮定の欄も右辺の字も紙と同じ形（どちらも「(R)(N)(Z) の下で」の条件つきの鎖）。187 の定理 A′・P は**同じ強さではない**：Lean の結論は鎖の形（相手に対する `𝓔_n` と、Korn の前の `a(e_m,e_m)`）で紙の結論より弱く、仮定の側は `Core.Rem` が結論と同じ強さ。積んだ文（`crest_budget_Ω`・`crest_budget_direct_Ω`・`crest_total_Ω`）は全部これを通る。
2. **断り無しに残っていないか**：結論と同じ強さの欄 `ConvergenceChain.Core.Rem` の断りは、台帳の頭の注 1 行だけに在る。同じ commit の `formal/README.md`・`ConvergenceChain.lean` の頭・`EnergyChain.lean` の頭は、逆の向きの句「結論に当たる上界は、どの（仮定の）欄にも入っていない」のまま（Major 1）。ほかの、紙より強い欄・紙に無い欄は、読んだ範囲では、どれも断りが在る（下の表）。
3. 直す字は Major 1 に書いた（3 か所）。直れば、読んだ範囲では「成る」。

## 読んだ版
- 対象：`fc347e14105004990a157b8b8575f77b67cffc23`（commit 1 つ。字は全部この版で読んだ）。
- 比べた main：`origin/main` ＝ `c5f42cf845b5a3076148420c3dc0e5844bfcd395`（読んだ時）。差分の基（merge-base）＝ `4df80a906254f9d12cc4b48279c3bf6bc20bc9f2`。
- 機械の検査（`formal/check.py`）は、票が「この commit で別に流して通った」と書く。この通しでは流していない（Lean を組まない・python を流さない）。

## 指摘

### Major 1：結論と同じ強さの仮定 `Core.Rem` の断りが、台帳の注にしか無く、3 か所が逆の句のまま
- 事実（この版の字）：
  - `docs/theory/deps.yaml` 5 行（この差分で足された行）：「収束の鎖の仮定 `ConvergenceChain.Core.Rem` は、結論と同じ強さに当たる（(E2) つきの p = 4 では、継ぎ目の行 (J) を足した物で。…）。A・A′・P・E・局所の収支・全運動量の Lean の主な文は全部これを通るので、Lean で確かめたのは、1 歩の行の和が閉じるという仮定から誤差が閉じる形へつなぐ推論まで。」
  - `formal/CrestFormal/ConvergenceChain.lean` 35〜37 行：「**結論に当たる上界は、どの仮定の欄にも入っていない**（仮定の右辺の `m`・`𝓔_n` は、…）」
  - `formal/README.md` 343 行：「結論に当たる上界（`max𝓔 ≤ Ch^p`・`Στ‖∇e‖² ≤ Ch^{2p}`）は、どの欄にも入っていない。」
  - `formal/CrestFormal/EnergyChain.lean` 23 行：「**結論に当たる上界（`ΣD_num`・`Σ‖w‖²`・`Σ‖ζ′‖²` の上界）は、どの仮定にも入っていない。**」
  - 後ろの 3 つは main にも同じ字で在り、この commit は台帳の注だけを足した。`Core.Rem` の欄の注（582〜594 行）と、191 の Lean の列（24・38 行）にも、同じ強さの断りは無い。
- 自分で確かめた事（文だけから、手で。機械ではない）：`Run.energy_sum` は等式 `𝓔_M² = 𝓔_0² − 2τΣa + ΣJ_n + Σ(S_n + Φ_{n+1} − Φ_n)`。`Core.Rem` は、その最後の和を `½τΣa + ¼Σ‖ζ′‖² + C_F X² + C_M X m + C_e h^θ m² + C_L Σ(τ + b_n)·max𝓔²` で抑える 1 行で、(J) の行（`JRow`）と合わせると、歩の和のエネルギーの不等式そのもの（187 の 3.5 節の定理 A の箱の式の形）。逆に、結論（`𝓔 ≤ K·X`・散逸の和 `≤ K_D·X²`）と (J) の側の大きさが在れば、同じ等式から `Rem` が（結論の定数に依る大きい定数で）出る。だから台帳の注の字は、欄と等式の字に合う。句「結論の字そのものは欄に無い」は字の上では正しいが、読む人には「仮定は結論より弱い」と読める。
- 重大さの訳：票の問いの 3 つめ（結論と同じ強さの物が断り無しに残っていないか）に、文を読む場所（Lean の頭・README）で当たる。決めた限り（台帳）と逆の句が、同じ commit に在る。
- 直す字：
  1. `ConvergenceChain.lean` 35〜37 行の「**結論に当たる上界は、どの仮定の欄にも入っていない**（仮定の右辺の…依らない）。」を次に：
     「**結論の字（`max𝓔 ≤ K·X` と散逸の和の上界）そのものは、どの仮定の欄にも無い。ただし、仮定 `Core.Rem`（歩の和の 1 行）は、結論と同じ強さに当たる**（(E2) つきの `p = 4` では、(J) の行を足した物で。`Run.energy_sum` の等式で、`Rem` と (J) の行は、歩の和のエネルギーの不等式と同じ：台帳 `docs/theory/deps.yaml` の頭の「lean の限り」）。Lean が確かめたのは、1 歩の行の和が閉じるという仮定から、誤差が閉じる形へつなぐ推論までで、1 歩ごとの中身の証明は 187（仮定の右辺の `m`・`𝓔_n` は、その視野の和の中の量で、定数は窓の定数 ε に依らない）。」
  2. `formal/README.md` 343 行の「結論に当たる上界（`max𝓔 ≤ Ch^p`・`Στ‖∇e‖² ≤ Ch^{2p}`）は、どの欄にも入っていない。」を次に：
     「結論の字（`max𝓔 ≤ Ch^p`・`Στ‖∇e‖² ≤ Ch^{2p}`）そのものは、どの欄にも無い。**ただし `Core.Rem` は、結論と同じ強さに当たる**（(E2) つきの `p = 4` では、(J) の行を足した物で：台帳の頭の「lean の限り」）。この節と、これを通る節（局所の収支・全運動量・命題 E・定理 A の系）で確かめたのは、1 歩の行の和が閉じるという仮定から、誤差が閉じる形へつなぐ推論まで。」
  3. `EnergyChain.lean` 23 行の句を次に：
     「**結論の字（`ΣD_num`・`Σ‖w‖²`・`Σ‖ζ′‖²` の上界）そのものは、どの仮定にも無い。ただし、引く `ConvergenceChain.Core.Rem` は、収束の結論と同じ強さに当たる（台帳の頭の「lean の限り」）。**」（この行は、探しで出た 1 行だけを読んだ。前後は開いていない）
  - 足せば尚よい（任意）：`Core.Rem` の欄の注の頭と、191 の 24 行・38 行の Lean の列に、同じ 1 句。

### Minor 1：README の (73) が `L_max_Ω` を「主な文」と書く
- `BudgetChain.L_max_Ω` の仮定 `MaxBoxΩ.R4` は (R4) の最大の列の前の字（`h^{−1/2}(E_n + U_n)` の項が無い）で、192 の 2 節の今の行より強い仮定。`L_max_Ω` の注・191 の 38 行・台帳の `lean` の欄は、主な文を `L_max_EU_Ω` と書く。README の (73) の「証明した事」の列だけが「主な文 `L_all_Ω`・`L_band_Ω`・`L_max_Ω`」（限りの列に「今の字は (83) の `L_max_EU_Ω`」は在る）。
- 直す字（任意）：(73) の頭を「主な文 `L_all_Ω`・`L_band_Ω`（最大の箱の主な文は (83) の `L_max_EU_Ω`。`L_max_Ω` は (R4) の前の字で、紙の今の行より強い仮定）」。

### Minor 2：積んだ主な文の仮定の全部を、同じ走りで満たす例が無い（断りは在る）
- `crest_budget_Ω`・`crest_budget_direct_Ω`・`crest_total_Ω` の仮定（`Core` ∧ `SwRow` ∧ 数え ∧ `R ≤ c_Rh^{p_b}` ∧ `Link` ∧ `LocalAllΩ`／`TotalLinkΩ`）を一緒に満たす例は Lean に無い（README の (80)(86)(98) が「`Link`・`LocalAllΩ`・`TotalLinkΩ` の例は無い」と書く）。空でない例は段ごと：`ConvergenceChain.nonvacuous`・`nonvacuous_win`、`BudgetChain.nonvacuous_Ω`・`exΩ_not_Z3`・`nonvacuous_total_Ω`。
- 収束の側の例は、空間が全部で `G = 0`・`ζ′ = 0`・`R = 0`（`nonvacuous` は `N_替 = 0`、`nonvacuous_win` は `cnt M = M`）。だから (J)・`SwRow`・`GRow`・(T) の欄は自明に成る形でしか試されていない（8 節の注が書く）。積んだ文が空でない事は、Lean では示されていない。

### Minor 3：(N3) は、積んだ主な文でも仮定の欄のまま（断りは在る）
- 192 の系 1 は (N3) を「(2.5) と逆不等式に `G_n` の和を足して成り」と読む。Lean の `crest_budget_Ω`・`crest_budget_R`・`crest_budget_direct_Ω` は `LocalAllΩ.N3` を仮定に持ち、`crest_N3_now`（曲線の行 `Ξ_n ≤ C_Ξh^{−1}(max𝓔 + X) + G_n` と和 `Σ_nτG_n ≤ K_Gh^{p_b−1}` を仮定に足して (N3) を出す）は別の定理で、中に組まれていない。注は「今の証明で言えるのは `q = p_b − 1`：`crest_N3_now`」と書く。

### Minor 4：(E2) なしの積んだ系は、紙の道と違う道（断りは在る）
- 187 の 5.2 節の 2 の「(E2) なし」は `−2⟨ζ′,G⟩ − ‖ζ′‖² ≤ −½‖ζ′‖² + 2‖G‖²` の道で、Lean では `convergence_noE2`（`GRow`、`p = 3.5`）。積んだ (E2) なしの系（`convergence_count_noE2`・`crest_*_noE2`・`crest_total_*_noE2`）はこれを使わず、紙が「3. (E2) の下」の題の下に `N_替` の形で書いた行（`SwRow`、`p = 4`）に数え `N_替 ≤ Ch^{−3}` を入れる道。`ConvergenceChain.lean` の頭の 6 が、2 つの道を分けて書く。
- 紙の側で見たのは、補題 G の和 `C(h⁸ + N_替h^{10})` と (ii) の和 `N_替·Cτ⁴h²`・`Ch⁶·N_替^{1/2}(Σ‖e_n‖²)^{1/2}` が `N_替` の形で在る事まで。(iii) の表が (E2) なしでも同じ形で成る事は確かめていない（言えない事）。

## 紙より強い欄・紙に無い欄・結論と同じ強さの欄（読んだ範囲の全部。断りの有無）
| 欄 | 紙との違い | 断り |
| --- | --- | --- |
| `Core.Rem`（＋ (J) の行：`JRow`、または `SwRow` の 3 行） | **結論と同じ強さ**（歩の和のエネルギーの不等式を、行としてまとめて仮定） | 台帳の頭の注だけ。3 か所は逆の句（Major 1） |
| `MaxBoxΩ.R4`・`LocalMax.R4`（(R4) の最大の列の前の字） | 192 の今の行（`h^{−1/2}(Ξ_n + E_n + U_n)`）より**強い** | 在る（`BudgetChain.lean` の頭、`L_max_Ω` の注、`LocalMax` の注）。README (73) は Minor 1 |
| (Z3)（`AllBoxes`・`Band`・`MaxBox`・`LocalAll`・`LocalMax`・`TotalLink`・`MaxRowsEU` の欄） | 紙では欠番（**紙に無い**）。3 次・2.5 次には余分に強い | 在る（「丸めの和の仮定つき」。主な文は名の終わりが `Ω` で、(Z3) を持たない） |
| (Z2) の最大の列・帯の列（`MaxBoxΩ.Z2`・`LocalMaxΩ.Z2`・`BandΩ.Z2`） | 紙の定理 L の仮定だが、今の入力からは半次下までしか出ない | 在る（「仮定つきの読み」。使わない読みは `*_direct_*`） |
| 数え `N_替 ≤ C_ch^{−2}`・`≤ C_ch^{−3}` を走りの全部に置く形（`convergence_count_*`・`crest_*`） | 紙は帰納の窓の下の文。(E2) の帰結と言えるのは `R ≤ Ch⁴` の時 | 在る（注と、橋 `core_of_win_E2`・`core_of_win_noE2`、窓の形 `convergence_win_*`） |
| `Core.b_sum`（`Σb_n ≤ B`）・`Core.Nsw_small` | 紙は `R ≤ c₀h^{5/2+δ}` と帰納から出す | 在る（窓の中だけで置く形 `InWin`・`CoreRows`） |
| `Link`（`Korn`・`stageL2`・`endL2`） | 4′ 行の `h·max_{k<n}𝓔_k` を、収束の結論で `K·X` と読んだ形（結論の定数が入る） | 在る（欄の注、README (96)。`StageLink.row4` は紙の太字の字：確かめた） |
| `StageLink.Rows.row4c`（段の相手の違い） | 187 に行が無い（**紙に無い**） | 在る（欄の注「段の相手 `c_m` の行は 187 に無い」） |
| `Σ_nΩ_n ≤ C_Ω·R`（系①）、`Σ_nτG_n ≤ K_Gh^{p−1}`、`Σ_nβ_n ≤ K_βh^p`、標本の残りの和、停止の線の和 | 紙は「R の和に在る」「示した物（1 節の上界）」と書く物を、Lean は名前つきの仮定に置く（紙より強くはない） | 在る（注、README (80)(84)(97)(98)、191 の 38・39 行） |
| `Run.e := u + Γ`（紙の `e_n = P_nu_n` と同じ物である事は使わない）、歩の継ぎ目の G の差を 0 と読む | 紙の 5.2 節の 3 の継ぎ目の分（和 `Ch⁹`）を、列の定めに入れた読み | 在る（`Run.e`・`Run.Γ` の注、README (79)(89)）。`SwitchRows.lean` の欄は開いていない |
| 結論の側：`𝓔_n`（相手に対する量）、散逸 `a(e_m,e_m)`（Korn の前） | 紙の結論（`‖u_h − u‖`・`Στ‖∇(u_h − u)‖²`）より**弱い**（相手の近似と Korn は Lean の外） | 在る（README (78)「鎖の形」「Korn の前」） |

断りが足りないのは 1 行め（Major 1）だけ。ほかは、読んだ範囲では名指して書いて在る。

## 紙と照らして合った所（自分で開いて比べた）
- 192 の 2 節の表 (R1)〜(R7)・(N1)〜(N3)・(Z1)(Z2) と `BudgetChain.Base`・`AllBoxesΩ`・`BandΩ`・`MaxRowsEUΩ` の欄：冪と係数の形が同じ（`s` は `s_n + t_n` と読む、と注に在る）。`X_n`・`F`・`F^帯` の定めも同じ。
- 192 の 3 節の (L-全)(L-帯)(L-大)・定数 C と、`L_all_Ω`・`L_band_Ω`・`L_max_EU_Ω`・`Consts.C0`：同じ（最大の定数に `T(K_E + K_U)` が足される事も、紙の注と同じ）。
- 192 の系 1・2 と `order_all_R`・`crest_budget_R_E2`・`crest_budget_R_noE2`：`F ≤ Ch³`・`Ch^{2.5}`、残差 `R ≤ Ch⁴`・`Ch^{3.5}`。
- 192 の系 4 と `L_max_direct_EU_Ω`・`L_max_direct_EU_all`・`L_band_direct_Ω`・`crest_budget_direct_Ω`：前の項 `h^{p−3/2}`・`h^{p−1}`、丸めの項 `h^{−1}Σ_nΩ_n^∞`（または `h^{−2}Σ_nΩ_n`）・`h^{−3/2}Σ_nΩ_n`。
- 192 の 10 節の表・結論と `TotalRows`・`order_total_Ω`・`crest_total_Ω`：行の冪、`S(T) ≤ Ch^p + CΣ_nΩ_n` の形。
- 187 の 2.1 節の P の行・5.1 節の定理 P・5.2 節の (E2) とその帰結と、`Core` の欄（(S)、`R ≤ c₀h^{q+μ}`、(T)、始めの誤差）・`convergence_count_E2`・`convergence_win_E2`（`R ≤ c_Rh⁴`、量化の順 `C_*` → `K` → `C_w` → `h₀`）・`InWin`。
- 187 の 6 節の 4′ 行（差分の字）と `StageLink.Rows.row4`：`C₄(𝓔_n + h·max_{k<n}𝓔_k + h^{4.5} + R)` で同じ。
- 187・191・台帳の差分：187 は「`R ≤ Ch⁴` の時」の断りを 3 か所に足し、4′ 行の Lean の句を今の欄に合わせた物。191 の 38・39 行と台帳の `lean` の欄の名（`L_all_Ω`・`L_band_Ω`・`L_max_EU_Ω`・`L_max_direct_EU_Ω`・`L_max_direct_EU_all`・`L_band_direct_Ω`・`order_all_R`・`order_direct_R`・`nonvacuous_Ω`・`exΩ_not_Z3`・`order_total_Ω`・`order_total_R`・`crest_total_Ω`・`crest_total_R`）は、どれも宣言が在る。

## 自分で確かめた所と、読んだだけの所
- 確かめた（字を開いて、紙と 1 行ずつ比べた。人数は 1 人・1 回）：上の「合った所」と、Major 1 の事実・`Rem` と等式の関係（手の算数）。
- 読んだだけ（比べる紙の行を開いていない）：`SwRow.pairs` と 187 の 5.2 節の 3 の (iii) の表、`Core.Rem` の注が名指す 187 の各行（5 節の表・3.3・3.4・5.1 節）、`Link.Korn` と定理 K、`TotalLinkΩ.gap` と 192 の 9 節、`Σ_nΩ_n ≤ C_Ω·R` の出どころ（192 の 1 節に句「どれも R の和に在る」が 1 行在る事だけ見た）、`totalDefect` の重みと 192 の「÷ 全質量」。

## 読んだ範囲と、読んでいない範囲
- 読んだ（対象の版）：`ConvergenceChain.lean` の頭の注・`Consts`・`Run`・`Core`・`JRow`・`GRow`・`SwRow`・6〜6c 節と 7 節の定理の文・8 節の例の文、`BudgetChain.lean` の 4 節の構造体と 5 節の主な文、`BudgetNow.lean` の `MaxRowsEUΩ` と主な文・例の文、`BudgetNowLink.lean` の全部の文、`BudgetTotal.lean` の `TotalRows`・`order_total_Ω`・`nonvacuous_total_Ω` の文、`BudgetTotalLink.lean` の構造体と `crest_total_Ω` の文、`StageLink.lean` の `row4`・`row4c`、`formal/README.md` の差分。187 の 2.1 節・定理 P・5.2 節の頭〜3 の (iii) の頭、192 の 2・3・10 節、187・191・`deps.md`・`deps.yaml` の差分、191 の 24 行。
- 読んでいない：`SwitchRows.lean`・`RemChain.lean`・`HorizonPartner.lean`・`EqualFluids.lean`・`ResidualLines.lean`・`BoxCount.lean` の中、`EnergyChain.lean`（23 行のほか）、`StageLink.lean` のほかの欄、`BudgetNow.lean` の (Z2) の出どころの構造体、`BudgetTotal.lean` の鎖の部品、192 の 0・1・4〜9・11〜14 節、187 のほかの節、`design/checks` の差分の 4 つの紙、`formal/check.py`、証明の中身。

## 台本と命令（どれも読むだけ。計算なし。作業の木は `origin/main` から作った `v/1000-saishu`）
```
git fetch -q origin main
git diff --stat origin/main...fc347e14105004990a157b8b8575f77b67cffc23
git diff origin/main...fc347e14105004990a157b8b8575f77b67cffc23 -- formal/README.md docs/notes/187_crest_convergence_theorem.md docs/notes/191_crest_theorem_table.md docs/theory/deps.md docs/theory/deps.yaml
git show fc347e14105004990a157b8b8575f77b67cffc23:formal/CrestFormal/<ConvergenceChain|BudgetChain|BudgetNowLink>.lean
git grep --threads=1 -n -E "^(theorem|lemma|structure|def|noncomputable def|abbrev|/-! ##)" fc347e14105004990a157b8b8575f77b67cffc23 -- formal/CrestFormal/<名>.lean
git grep --threads=1 -h -A <行> -F "<見出しか宣言の頭>" fc347e14105004990a157b8b8575f77b67cffc23 -- <path>
git grep --threads=1 -n -F -e "同じ強さ" -e "結論に当たる" -e "1007" fc347e14105004990a157b8b8575f77b67cffc23 -- formal docs/notes/187_crest_convergence_theorem.md docs/notes/191_crest_theorem_table.md docs/theory/deps.yaml docs/theory/deps.md
git grep --threads=1 -n -c -F -e "結論に当たる上界" -e "結論と同じ強さに当たる" origin/main -- formal/README.md formal/CrestFormal/ConvergenceChain.lean formal/CrestFormal/EnergyChain.lean docs/theory/deps.yaml
git merge-base origin/main fc347e14105004990a157b8b8575f77b67cffc23
```
- 失敗 1 回（同じ事は繰り返していない）：187 の長い行に `-o -E` の正規表現（`N_替^{1/2}` の前後を切り出す形）を掛けた探しが 120 秒で終わらず、自分の ID で止めた。代わりに 5.2 節を `-A` で読んだ。

## 言えない事（限り）
- この通しが通っても（Major 1 を直した後も）言えるのは、**「仮定に置いた補題の下で、推論の鎖が機械で確かめられた」まで**。補題と仮定（`Core.Rem`・(J) の行・(T)・(R)(N)(Z)・`Link`・数え・和の仮定）の証明は Lean の外で、紙（187・192）に在る。今の CREST が欄を満たす事も Lean の外。
- 仮定ごとの出どころの全部の点検は、この通しの代わりにしない（上の「読んだだけ」「読んでいない」の行）。
- 機械の検査が通った事・公理の一覧は、自分では見ていない（票の字）。証明の中身が文のとおりかは、この通しでは言えない。
- 紙より強いまま残る欄（名指し）：`MaxBoxΩ.R4`・`LocalMax.R4`（(R4) の最大の列の前の字）、(Z3) の欄（系②）、(Z2) の最大・帯の列。結論と同じ強さのまま残る欄：`Core.Rem`（(J) の行と合わせて）。
- 「読んだ範囲では、断りの無い強い欄はほかに無い」は、開いた欄についての文。開いていないファイルの欄（`SwitchRows.Tab`・`RemChain.Rows`・`HorizonPartner.Partner` ほか）には言えない。
- 187 の 5.2 節の 3 の行が、(E2) なし（`N_替 ≤ Ch^{−3}`）でも同じ形で成る事（Minor 4）、積んだ文の仮定が一緒に成る走りが在る事（Minor 2）は、言えない。
- 確かめた人数は 1 人・1 回（この副）。独立の 2 人目ではない所：台帳の注を先に読んだので、`Core.Rem` の判定は、その注に引かれていないとは言えない（等式と欄の字からの確かめは、自分でした）。
