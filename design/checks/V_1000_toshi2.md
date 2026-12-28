副：V-1000-toshi2
枝：v/1000-toshi2
先に見た物：無し（票と、差分と、版 `fc347e14` の formal・docs/notes の 187・190・191・192・docs/theory/deps.yaml だけ。design/checks・Issue・PR・ほかの枝・git log は開いていない）

読んだ版：`fc347e14105004990a157b8b8575f77b67cffc23`（元は main `4df80a906254f9d12cc4b48279c3bf6bc20bc9f2`）

状態：途中（段 1 の 4 ファイルまで。残り：ConvergenceChain・BudgetNowLink・SwitchRows・StageLink・RemChain・ResidualLines・EnergyChain・EqualFluids・HorizonPartner）

## 1. 段 1（192 の定理 L・系 4・9 節・10 節）

行番号は版 `fc347e14`。「強さ」は、Lean の文の仮定が紙より弱いか強いか。

| Lean（ファイル:行） | 紙（192） | 強さ・量化・1 歩か和か |
| --- | --- | --- |
| `Consts.C0` BudgetChain:356、`C_eq`:362 | 3 節の陽の式（170 行） | 同じ |
| `Base` BudgetChain:452 | 2 節 | 同じ（(N1) は和、(N2) は歩ごと。`Nτ ≤ T` は紙の等号より弱い仮定） |
| `AllBoxesΩ` BudgetChain:480 | 2 節の表の「全部」の列（137〜143 行）、(Z)（156〜158 行） | 同じ。R1〜R7 は 1 歩ごと、(N3)(Z1)(Z2) は和。(Z3) は無い |
| `BandΩ`:518 | 「帯」の列 | 同じ。(Z2) の帯は仮定のまま（注に在る） |
| `MaxBoxΩ`:554 | 「最大」の列 | (R4) は前の字で、紙より強い仮定（注に明記）。今の字は `BudgetNow.MaxRowsEUΩ`:629 で、紙と同じ |
| `AllBoxes`:508・`Band`:548・`MaxBox`:582 | (Z3) は紙で欠番 | 紙に無い仮定を足した系②（注に明記） |
| `core`:593・`L_all_Ω`:846・`L_band_Ω`:890・`L_max_Ω`:940 | 定理 L の (L-全)(L-帯)(L-大) | 結論は同じ。丸めの項は右辺に残る |
| `L_max_EU_Ω` BudgetNow:682 | (L-大)、172 行の注 | 同じ |
| `L_max_direct_EU_Ω`:442・`_all`:456・`L_band_direct_Ω`:251 | 系 4（193・197〜199 行） | 同じ。(R4)(R7) の自分の列と (G3) は仮定 |
| `order_all_R` BudgetChain:977・`order_direct_R` BudgetNow:469 | 系 1・2・4 の次数 | 同じ。`∃ C` が走りの全称の前 |
| `Z2MaxParts` BudgetNow:804・`Z2max_of_parts`:840 | 9 節の (Z2) 最大（433 行） | 同じ。分けは 1 歩ごと、部品は和 |
| `Z2AllParts`:971・`Z2all_of_parts`:996 | 9 節の (Z2) 全部（431 行） | 同じ |
| `BandRowsStaticΩ`:1083・`L_band_static_Ω`:1142 | 9 節の帯の読み | 同じ |
| `TotalRows` BudgetTotal:36・`total_order_Ω`:294・`order_total_Ω`:499・`order_total_R`:530・`order_total`:553 | 10 節の表（515〜521 行）と結論（524〜525 行） | (R4) は逆不等式を当てた形（明記）。`G_n` の和は紙の `Ch^{p−1/2}` より弱い仮定 |
| `crest_total_Ω` BudgetTotalLink:144・`_R`:204・`_R_E2`:229・`_R_noE2`:245 | 10 節＋187 | `∃ C h₀` が走りの全称の前。例は無い（README に明記） |
| 例 `nonvacuous_Ω` BudgetNow:1740・`nonvacuous_total` BudgetTotal:625・`nonvacuous_total_Ω`:695 | — | (R7)（`nonvacuous_total` は (R6)）の欄を等号で使う。`G_n`・`β_n` の和も等号。ほかの行は左辺 0（注に明記） |

ここまで Blocker・Major は 0。
