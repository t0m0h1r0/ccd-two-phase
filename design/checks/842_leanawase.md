副：T-842-leanawase
枝：t/842-leanawase
先に見た物：頼みに名が在る `design/checks/842_leanbun_a.md`（a5e3e48c）・`842_leanbun_b.md`（c46a278a）、紙の 187・192（下の版）、`formal/README.md`、記憶の一覧の見出し

**進み**：済んだファイル（1 ファイルずつの確かめ、どれも終了の値 0）：`ConvergenceChain`・`RemChain`・`SwitchRows`・`EqualFluids`・`HorizonPartner`・`BudgetTotalLink`・`BudgetChain`・`BudgetNow`・`BudgetNowLink`・`BoxCount`・`ResidualLines`・`BudgetTotal`・`GapSup`・`StageLink`。README の表も直した。全部の確かめ：通った（終了の値 0。4 節）。

読んだ版
- Lean の基：133638878f0b746b532aba289959aa6fb69ce84a
- 187：始めは d7ccf4f30be22aad62d4fad6cb0cd05cb143438e、終わりは 9c1a56671c26eaef8abd84d1ba6b1b930ca57554（この版の字に合わせた）
- 192：始めは 0de79ae8e5711d823fdae85b8bebe6bfab69480e、終わりは 4605ee1cd4b4a23192edb968ab5460271731b096（同）

**結論**
1. 一覧の直し（`leanbun_a` の 5 節・`leanbun_b` の 2〜8 節）を、187・192 の今の字で全部入れた。収束の次数（主 4・系 3.5）と、全運動量の次数（主 4・系 3.5）は替わらない。定数 `K`・`K_D`・`h₀` の式も同じ。
2. **局所の収支は、次数を 2 つに分けた**：今の仮定で主 3 次・系 2.5 次（`order_all_now`・`crest_budget_E2`・`_noE2` の `q = p − 1`）、証明の無い仮定 (β₂) の下で主 3.5 次・系 3 次（`order_all_beta2`、`q = p − 1/2`）。前の文の 3.5 次・3 次は (β₂) の側にだけ残る。紙 192 の系 1・2・5 と同じ数で、新しく落ちた次数は無い。
3. `sorry`・自前の公理・`native_decide` は使っていない。結論の字を仮定に入れた所は無い（全部の箱の上界そのものを仮定に置く欄は `BoxCount.R4ab` と `ResidualLines` の `ra_*`・`rb_*`。注に書いた）。

**自分で確かめた所**：書き直した全部の証明を Lean で通した。欄の字と冪は、187・192 の行と 1 行ずつ並べた。
**読んだだけの所**：紙の行の上界そのもの、補題 ν1・命題 ν2・補題 ω・(2.5) の証明、(β₂) の中身。

## 1. 前 → 今（文が替わった物）

| ファイル | 欄・定理 | 前 | 今 | 紙の行 | 次数・定数 |
| --- | --- | --- | --- | --- | --- |
| `ConvergenceChain` | `Core.Rem` の Gronwall の和 | `Σ(τ+b_n)𝓔_n²` | `Σ(τ+b_n)·(max_{k≤n}𝓔_k)²`（`Run.Emx`） | 187 の 3.5・5.2 節の 4 | 替わらない |
| 同 | `horizon_step`・`convergence_run` | 列 `𝓔_k` で Gronwall | 列 `M_k = max_{j≤k}𝓔_j`（`Run.Edm`）。散逸は最大が取られる歩で読む | 6 節の 6′ 行の末 | 結論の文は同じ |
| 同 | `SwRow.lemmaG` | `h⁹ + N_替h^{10}` | `h⁸ + N_替h^{10}` | 5.2 節の補題 G の和 | 替わらない |
| 同 | `SwRow.pairs` の足す項 | `P_F(h⁸ + N_替h^{10})` | `P_F X²` | 同 4（残差の分） | 替わらない |
| 同 | `LocalAll`・`LocalMax`、`crest_budget`・系 2 つ | `F ≤ Ch^{p_b−1/2}`、最大 `h^{p_b−1}` | `F ≤ Ch^q`、最大 `h^{q−1/2}`。系は `q` の 2 つの値を別々に | 192 の 2・3・14 節 | **3 次・2.5 次（今）／3.5 次・3 次（(β₂) の下）** |
| 同 | `crest_N3_now`（新しい） | — | (N3) の `q = p_b − 1` を収束の結論から出す | 192 の (N3) | — |
| `RemChain` | `row`・`sumrow`・`r_row`・`rate_row` | `𝓔_n` | `max_{k≤n}𝓔_k` | 187 の 3.3 節・5 節の表 | 替わらない |
| 同 | 終わりの射影の残り | `Σ‖q′_n‖ ≤ QX` | `‖q′_n‖ ≤ C_qτh·max𝓔 + ω^q_n`、`Σω^q_n ≤ QX` | (Q) 求積の (iii) | `C_e` に `2C_qT` |
| `SwitchRows` | `r2`・`r4`・`r9` の `h⁴` | 各歩 | 列 `ρ_n`、`Στρ_n² ≤ C_ρX²` | 3.3 節の「時間の 2 乗平均で」 | `P_F` の式 |
| 同 | `r4` | 𝓔 の項なし | `+ max_{k≤n}𝓔_k` | 5.2 節の (iii) の 4 行め | `P_M` に `C₄T` |
| 同 | 残差の分 | 無し | 欄 `res`、和 `≤ C_Rh^{4.5}R` | 5.2 節の 4 の末 | `P_F` に `C_R` |
| 同 | `lemmaG_sum9`・`slip9` | 在った | 消した。`swRow_of_tab` は紙の字の滑り `h⁸` だけで出る | 同 | — |
| `EqualFluids` | `theorem_A_sum` の和 | `𝓔_k²` | `(max_{j≤k}𝓔_j)²` | 定理 A | 替わらない |
| `HorizonPartner` | `CoreRest.Rem`、`crest_budget_*_partner` | 上の 2 つの前の形 | 上の 2 つの今の形 | 同 | 上と同じ |
| `BudgetTotalLink` | `curve` | `C_Ξ(𝓔_n + X)` | `C_Ξ(max_{k≤n}𝓔_k + X)` | 5 節の (2.5) | 替わらない |
| `BudgetChain` | (R1) | `C₁h⁸` | `C₁h⁷` | 192 の 2 節 | 余りの行 |
| 同 | (R4) | `C₄τX_n`（最大 `+ h^{7/2}`） | `C₄τ(X_n + Ξ_n + h^{1/2}A_n)`、最大 `C₄τ(X_n + h^{7/2} + h^{−1/2}Ξ_n + A_n)` | 同 | 定理 L の C に `C₄(K_Ξ + T^{1/2}K_A)` |
| 同 | (N3)・`q` | 無し | `Σ_nτΞ_n ≤ K_Ξh^q`、`p − 1 ≤ q ≤ p − 1/2` | 同 | 次数を決める行 |
| 同 | `L_all`・`L_band`・`L_max` | `h^{p−1/2}`・`h^{p−1/2}`・`h^{p−1}` | `h^q`・`h^q`・`h^{q−1/2}` | 定理 L | `q = p − 1/2` で前の冪 |
| 同 | `third_order_all`・`third_order_band` | 系 3 次 | `order_all_now`・`order_all_beta2`・`order_band` に替えた | 系 1・2・5 | 上の結論 2 |
| `BudgetNow` | `L_max_direct`・`L_band_direct`・`order_direct` | `F` を丸ごと読む | (R4) の分だけを自分の列で読む。仮定に (R4) の最大・帯の列が 1 つ足りる | 系 4 | **次数は同じ**（最大 2.5・2、動かない帯 3・2.5）。定数は `2C`・`C/c_𝓑^{1/2} + C` |
| 同 | (Z2) の出どころ | 標本の反復の残りが無い | `C‖ω_n^Γ‖`（最大は `h^{−1/2}` 倍）を足す | 192 の 9 節 | `K_J` に `K_ω` |
| `BoxCount` | (R4-b) の欄 | `Cτh⁴` | `R4ab`：(R4-a)(R4-b) を合わせて `Cτ(h⁴ + Ξ_n + h^{1/2}(A_n + E_n))` | 7 節の表 | `F ≤ Ch^q` |
| 同 | `R5box` | 局所の分だけ | `+ k₅′h·s_n`（局所でない分）、`s` は `s_n + t_n` | 8 節 | `C₅` に `c_𝓔^{1/2}k₅′` |
| `ResidualLines` | `Residual.R` | `‖ω_n^Γ‖` なし | 足した | 187 の 5.1 節の R | 結論は同じ |
| 同 | (R4) の (a)(b)(d)(e) | 曲線の誤差なし | 表の今の字。(a) も 3 つの読みに | 192 の 7 節 | `C₄` の式 |
| `BudgetTotal` | (R1)・(R4) | `h⁸`、`A_n` の項なし | `h⁷`、`+ Cτh^{3/2}A_n` | 10 節 | 主 4・系 3.5 のまま |
| `GapSup` | `thmP_now`（新しい） | — | `ΣJ_n ≤ Kh^{−1/2}(h⁴ + R)` ⇒ `h^{min(3/4, δ/2)}` | 5.1 節の一般の形 | 前の `thmP_form*` は「前の版の形」と注 |

注だけ直した物：`StageLink`（4′ 行の「相手の違い」）、`HorizonPartner`（(P) の強さは (T) と同じ。`∃ C_T` の句は文として空）、`EqualFluids.NoSlip`、`ConvergenceChain`（(T) の行の出どころ、R の中身）、`SwitchRows`（始めの歩、継ぎ目、`D_coer`）、`RemChain` の行の名前。`EnergyChain` は字を触っていない（入力の形が替わったまま通る）。

## 2. 仮定を弱めた向きでない物（全部）

頼みは「仮定を弱める向きだけ」。次は、紙の今の字に合わせるために足した仮定。

| 足した物 | 訳 |
| --- | --- |
| `BudgetChain` の (N3) と `p − 1 ≤ q ≤ p − 1/2` | 192 の 2 節の入力。(R4) の右辺に `Ξ_n` を足した分の受け先。`q = p − 1` は `crest_N3_now` が収束の結論から出す（曲線の誤差の行 `Ξ_n ≤ C_Ξh^{−1}(max𝓔 + X)` は仮定） |
| `L_max_direct`・`L_band_direct` の (R4) の最大・帯の列 | 192 の系 4 と同じ |
| `Z2AllParts`・`Z2MaxParts`・`TotalLink` の、標本の反復の残りの和 | 192 の 9 節の (Z2) の行 |
| `RemChain` の `θ ≤ 1` と `h ≤ 1` | 射影の残りの端の項 `h·max𝓔²` を `h^θ·max𝓔²` で受けるため。θ は小さい方が弱い選びで、`h ≤ h₀ ≤ 1` は鎖が既に使う |
| `BoxCount` の `Ξ_n ≥ 0`、`ResidualLines` の `A_n, Ξ_n ≥ 0` | 記号の定め（ノルム） |
| `swRow_of_tab` の `p = 4` | 足す項を `X²` で読むため。使う側は全部 `p = 4` |

## 3. (β₂) と Issue #892 の注

- (R4-b) の前の字（`Ξ_n` の項なし）は紙の支えが無かった、の注を `ResidualLines` の頭・`Bounds`・`rb_*`、`BoxCount` の頭・`R4ab`、README の (94)(95) に付けた。**今の字には 192 の補題 ν1 の支えが在る**ので、「紙の支えが無い」と書いたのは前の字と (β₂) だけ（頼みの字と違う所）。
- (β₂) は Lean の仮定の文として書いていない。Lean に出るのは帰結の (N3)、`q = p − 1/2` だけで、(β₂) → (N3)（192 の命題 ν2）は紙。`order_all_beta2`・`crest_budget_E2`・`_noE2`・README の (73)(74)(80) にそう書いた。

## 4. 全部の確かめ

`ledger.sh run lean_awase_1227 1 4 -- python3 -I formal/check.py`：**通った**（終了の値 0）。Lean のファイルは commit 3c8430ea36845edfd76b86f319ad4e0f1a75ba40 の物で、その後は README とこのファイルだけを替えた。

| 量 | 前（13363887） | 今 |
| --- | --- | --- |
| 道具の数えの定理（構造体の欄の射影なども含む） | 1291 | 1343 |
| 宣言 | 2886 | 2973 |
| `theorem` と書いた行（`formal/CrestFormal/` の全部） | 762 | 781（足した名 25、消した名 6） |
| 公理 | 3 つだけ | 3 つだけ（`propext`・`Classical.choice`・`Quot.sound`：1324、`propext`・`Quot.sound`：2、無し：17） |

落とす書き方（`sorry`・自前の公理・`native_decide` ほか）0、核での確かめ直しも通った。CPU 1432 秒、メモリの最大 1.27 GB。

- 消した名：`BudgetChain.third_order_all`・`third_order_band`、`ConvergenceChain.budget_all_run`・`budget_max_run`、`SwitchRows.lemmaG_sum9`、`ResidualLines.Step.part_a`。
- 足した名：`BudgetChain` の `order_all_now`・`order_all_beta2`・`order_band`・`Q_split`・`rest_all`・`part4_core`・`Consts.C_drop4`・`abs_le_nrmAll`・`nrmBand_le_nrmAll`・`ex_q`・`ex_N3`・`exJ_N3`、`ConvergenceChain` の `crest_N3_now`・`crest_X`・`allBoxes_of_local`・`maxBox_of_local`・`Run.*` の 5 つ、`GapSup.thmP_now`、`SwitchRows.TabConsts.PF0_nonneg`、`ResidualLines.Step.ya_all`・`ya_max`。

## 5. ほかの文書で直しが要る字（この枝では触っていない）

| 所 | 前 | 今 |
| --- | --- | --- |
| `docs/theory/deps.yaml`（定理 L の行の `lean:`）・そこから作る `deps.md` | `BudgetChain.third_order_all`・`BudgetChain.third_order_band` | `BudgetChain.order_all_now`・`BudgetChain.order_all_beta2`・`BudgetChain.order_band`（(N3) の行に `ConvergenceChain.crest_N3_now`） |
| `docs/notes/191_crest_theorem_table.md` の定理 L の行 | `third_order_all`・`third_order_band` の名 | 同じ |

ほかの Lean の名は、`deps.yaml` に出る物が全部 `formal/` に在る（字の検索で見た）。

## 6. 言えない事・残り

- 今の CREST が仮定を満たす事は、どの行も Lean の外。
- 紙と Lean の字の並べは 1 人（書き手自身）。通し読みの 2 人目は居ない。
- 例は前の物を今の欄に合わせただけで、`Ξ_n > 0` で (R4) が等号になる例は Lean に無い（`h^{p−1}` が仮定からは下げられない事は、Lean では示していない）。`SwitchRows` の 0 でない例、`BudgetTotalLink` の例（`leanbun_b` の 7 節）も入れていない。
- 界面が動く時の帯の箱（192 の系 3）は、`BudgetNow.band_le_all` の 1 行めまで。
- 187 は「直している途中」の札のまま。紙が次に動いた時は、(N3)・(2.5)・(R4) の行を見直す。
- (N3) の行 `Ξ_n ≤ C_Ξh^{−1}(max𝓔 + X)` を `StageLink` の側で組む事（逆不等式から）は、していない。
