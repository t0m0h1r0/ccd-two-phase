副：T-842-lean
枝：t/842-lean-obi-S
先に見た物：記憶の一覧（鎖・帯の箱・3.5 次の方針の句）、基の `formal/`、192 の 2 つの版、下書き 2 本（1 度もコンパイルしていない物）、紙の (R4-b) の穴の知らせ

# 192 の系 3（動く界面の帯の箱）と 10 節（全運動量の欠け）の Lean の鎖

読んだ版：基 `2237f6df`（PR #880 の先頭）。192・191 は main `e2acd5cd64382ac931bd17d4400b67e44445e86f` と PR #885 の `ec48fe34ad128cd237058b61eef2ffbce829f1aa`（食い違う字は後の版に合わせた。10 節の違いは、標本の間の項の字 `‖∂_sξ_n‖` → `‖ξ_{θ,n}‖_{H¹}`）。

**結論**
1. **全運動量の欠けの鎖は通った**：`S(T) ≤ Ch⁴`（主）・`Ch^{3.5}`（系）。ただし **(R4) の行に、紙に足りない字 `Cτ‖ξ_{θ,n}‖_{H¹}` を足した形**で。
2. **系 3（帯の箱）は、紙の (R4-b) が直るまで止めた。** 書いた所までは `design/checks/842_lean_obi_band_stopped.lean.txt` に在る（**1 度もコンパイルしていない**）。
3. Lean が確かめたのは推論の鎖だけ。1 歩の上界・(Z) の線・収束の仮定は紙のまま。今の CREST が仮定を満たす事は Lean の外。

- 自分で確かめた所：下の 1 節の文（2 つのファイルのコンパイル、公理の一覧）。
- 読んだだけの所：10 節の表の 7 行の上界そのもの、(R4-b) の穴（知らせの字のまま。自分では引き直していない）。
- **流していない**：全部の確かめ（`check.py` を引数なし）。`leanchecker` の確かめ直しも、これに入るので未確認。

191 の「一覧の 20・26 番」：今の 191 の 5 節の 20 は別の物（186 の 16.4 節の継ぎ目）で、26 は無い。中身で、191 の 1 節の行 L（帯の箱、界面が動く問題）と行 S（全運動量の欠け）に合わせた。

## 1. 文の一覧と、紙の行との対応

`formal/CrestFormal/BudgetTotal.lean`（`BudgetChain.*`）

| Lean の名 | 紙 | 状態 |
| --- | --- | --- |
| `Run.Stot`・`TotalRows`（`S1`〜`S7`） | 10 節の表の「1 歩の、全部の箱の和」の列 (R1)〜(R7)。`S4` は紙の字 `CτhX_n` に `C_ξτ‖ξ_{θ,n}‖_{H¹}` を足した形（`Cx = 0` で紙の字のまま） | 定義 |
| `total_chain` | 10 節の結論の式、相ごと：`h²·｜Σ_nΣ_eδ｜ ≤ C_a h^{p+1/2} + C₅hΣ(s_n+t_n) + C₆ΣJ_n + C₇ΣΩ_n + C_ξΣτ‖ξ_{θ,n}‖_{H¹}` | 通った |
| `total_order` | 同、(Z1)（2 本）・(Z2)・(Z3)・`‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p` を入れて `h^p` | 通った |
| `total_momentum` | (P2) で付け替え M が消える事 | 通った |
| `totalDefect`・`totalDefect_le` | `S(T) = ｜Σ_nΣ_αΣ_eD｜ ÷ 全質量`、全質量 `= Σ_αρ_α｜Ω_α｜` | 通った |
| **`total_conclusion`** | 10 節の結論の式（`S(T)` の形。`∃ C` が走り・相・箱の全称の前） | 通った |
| **`order_total`** | 10 節の「主（`p = 4`）は `Ch⁴`、系（`p = 3.5`）は `Ch^{3.5}`」。(Z2) は仮定に置かず、9 節の分け（止めた残り・3′ の式・`ξ` の項）から出す | 通った |
| `nonvacuous_total` | 仮定が空でない例（どの k でも `h = 1/(k+1)`、相 2 つ・箱 2 つ） | 通った |

`formal/CrestFormal/BudgetTotalLink.lean`（`ConvergenceChain.*`）

| Lean の名 | 紙 | 状態 |
| --- | --- | --- |
| `LocalBase`・`TotalLink` | 2 節の (G1)(P1)、10 節の行、(P2)(Z1)(Z3)、9 節の (Z2) の分けを、(N1)(N2) を除いて並べた物 | 定義 |
| `crest_inputs` | 9 節の (N1)(N2) の出どころ（187 の結論から）と、`𝓔_n + X ≤ C h^{p_b}` | 通った |
| **`crest_total`**、系 **`crest_total_E2`**・**`crest_total_noE2`** | 収束の鎖とつないで `S(T) ≤ Ch^{p_b}`、`p_b = 5 − κ/2`。`N_替 ≤ C_ch^{−2}`（(E2) の帰結）で 4 次、`N_替 ≤ Ch^{−3}`（条件なし）で 3.5 次 | 通った |

止めた物（`842_lean_obi_band_stopped.lean.txt`。文と証明の下書き、未確認）

| 名 | 紙 | (R4) に依るか |
| --- | --- | --- |
| `cut_count`・`band_count` | 9 節の末、補題 G4 の段 1（`N_帯 ≥ 面積(S)/(4n_ah²)`。平面の測度で） | 依らない |
| `band_le_all_area` | 系 3 の不等式 `F^帯 ≤ (4n_a/面積(S))^{1/2}·F` | 依らない |
| `L_band_moving`・`order_band_moving`・`crest_band_moving`（`_E2`・`_noE2`） | 系 3 の次数（主 3.5・系 3） | **依る**（全部の箱の列の (R4) `C₄τX_n`。今の紙では出ない） |
| `nonvacuous_moving` | 例 | 依らない（例の (R4) の分は 0） |

- **基に在る定理 L の鎖（`L_all`・`third_order_all`・`crest_budget` ほか）も、同じ欄 (R4) `C₄τX_n` を仮定に置く**。推論は正しいまま、仮定の紙の支えが無い。ここでは直していない。
- 全運動量の鎖は、定理 L の (R4) の欄（`AllBoxes`・`LocalAll`）をどこにも使わない。

## 2. 仮定の一覧（全運動量）

| 欄 | 紙 | 札 |
| --- | --- | --- |
| `Base`：`G1`・`horizon`・`P1`・`N1`・`N2E`・`N2U`・`3 ≤ p ≤ 4.5` | 2 節 (G1)(P1)(N1)(N2) | 紙。`BudgetTotalLink` では (N1)(N2) は仮定でなく、段 2 の結論から出す |
| `S1`〜`S3`・`S5`〜`S7` | 10 節の表 | 紙（読んだだけ） |
| **`S4` の `C_ξτ‖ξ_{θ,n}‖_{H¹}`** | **字が無い** | **紙に足りない字**（3 節の 1） |
| `P2`：`Σ_eM_e^n = 0` | 2 節 (P2) | 紙（片の上の等式は `Sliver.sum_M` で証明済み） |
| `Z1`・`Z1t`・`Z3` | 2 節の (Z) の表 | (Z1) は設定、(Z3) は丸めの床（範囲つき） |
| `Z2AllParts`（`parts`・`stop`・`p ≤ 4`） | 9 節の (Z2) 全部の行。`Ξ_n` は `‖ξ_{θ,n}‖_{H¹}` と読む（係数に `m_s^{−1}`） | 紙 |
| 曲線の誤差 | `order_total` では `‖ξ_{θ,n}‖_{H¹} ≤ K_Ξh^p`、`crest_total` では `≤ C_Ξ(𝓔_n + X)`（9 節の `C(h^p + τ² + S_σ)` に当たる） | 紙 |
| `am ≤ ｜Ω_α｜` | **字が無い** | 相の面積の下の限り（3 節の 2） |
| 段 2 の側：`Core`・`SwRow`・数え・`R ≤ c_Rh^{p_b}`・`Link` | 187 | 基の (79)(80) の限りのまま |

- 仮定に結論は無い：`S(T)`・`Stot` の上界は、どの欄にも無い。冪 4・3.5 は、(Z2) の分け（`h⁴` と `h^p`）と曲線の誤差（`h^p`）と、歩の和から出る。
- **余りが 0 の項は 3 つ**：止めた残り（`h⁴`）、(R6) の中の `ξ` の項（`h^p`）、(R4) に足した `ξ` の項（`h^p`）。ほかは 1/2 以上の余り。
- 例 `nonvacuous_total`：`p = 3.5`、付け替え `(1, −1)`（0 でない）、`‖ξ_{θ,n}‖_{H¹} = h^{3.5}`、`t_n > 0`、`S(T) = h^{3.5}` ちょうど（この仮定の組では、冪は上げられない）。限り：欠けは (R6) の分だけで、(R1)〜(R5)・(R7) の行は左辺 0。`ρ_n`・`A_n`・`E_n`・`U_n`・`s_n`・`Ω_n` は 0。`TotalLink` の例は無い。CREST の走りではない。

## 3. 直しの要る字（前 → 今。ここでは直していない）

| # | 所 | 前の字 → 今の字 |
| --- | --- | --- |
| 1 | 192 の 10 節の表の (R4) | `CτhX_n` → `CτhX_n + Cτ‖ξ_{θ,n}‖_{H¹}`。T までの和は `h^{4.5}`・`h⁵` → `h^{3.5}`・`h⁴` |
| 1b | 192 の 10 節の結論、191 の行 S | `S(T) ≤ C(…)` に `+ Στ‖ξ_{θ,n}‖_{H¹}` を足す。「主で 4 次を決めるのは、この 2 つ」に、(R4) の `ξ` の項も足す。次数 4・3.5 は替わらない |
| 2 | 192 の 10 節の定め | 「÷ 全質量」に、全質量 `≥ a_minΣ_αρ_α`（相の面積が下から離れる事）を足す |
| 3 | 191 の行 S | `hΣs_n` → `hΣ(s_n + t_n)`（192 の今の字）。Lean の欄「部品の恒等式だけ」→ `BudgetChain.total_conclusion`・`order_total`、`ConvergenceChain.crest_total`（全部の確かめが通った後に） |
| 4 | `BudgetChain.lean` の注（`Band`・`third_order_band`） | `BudgetTotal.lean` の `L_band_moving`・`order_band_moving` を名指すが、その名はまだ `formal/` に無い → 「系 3 の鎖は止めている」 |
| 5 | `BudgetNow.lean` の `GapRun.Ξ` の注 | `‖∂_sξ_n‖_{L²(Γ)}` → 全部の列では `‖ξ_{θ,n}‖_{H¹}`（係数 `m_s^{−2}` → `m_s^{−1}`） |

## 4. `CrestFormal.lean` と README に足す字

`formal/CrestFormal.lean` の末に（ファイルが 2 つなので 2 行）：

```
import CrestFormal.BudgetTotal
import CrestFormal.BudgetTotalLink
```

足すまで、全部の確かめは「読み込まれていない .lean が在る」で落ちる。

`formal/README.md`（番号は仮。(88)〜(96) は枝 `fleet/1226-lean-all` が仮に使っている）：

| # | Lean の名 | 証明した事 | 限り |
| --- | --- | --- | --- |
| (97) | `BudgetChain.TotalRows`、`total_chain`・`total_order`・`total_momentum`・`totalDefect_le`・**`total_conclusion`**・**`order_total`**・`nonvacuous_total` | 192 の 10 節の鎖：`S(T) ≤ C(h^{p+1/2} + ΣJ_n + ΣΩ_n + hΣ(s_n+t_n) + Στ‖ξ_{θ,n}‖_{H¹})`、主 4 次・系 3.5 次。(Z2) の全部の列は 9 節の分けから出す。例の `S(T)` は `h^{3.5}` ちょうど | 表の 7 行は仮定。**(R4) の行の `ξ` の項は紙に足りない字**。相の面積の下の限りを足した。例は (R6) の分だけ |
| (98) | `ConvergenceChain.LocalBase`・`TotalLink`、`crest_inputs`・**`crest_total`**・**`crest_total_E2`**・**`crest_total_noE2`** | 収束の鎖とつないだ形：`N_替 ≤ C_ch^{−2}` で `S(T) ≤ Ch⁴`、条件なしで `Ch^{3.5}`。(N1)(N2) と曲線の誤差の大きさは段 2 の結論から出す。定理 L の (R4) の欄は使わない | (79)(80) の限りのまま。`‖ξ_{θ,n}‖_{H¹} ≤ C_Ξ(𝓔_n + X)` は仮定。`TotalLink` の例は無い |

## 5. 確かめの記録

- `BudgetTotal.lean`・`BudgetTotalLink.lean`：`check.py run -- lake env lean` で終了の値 0、警告なし、メモリの最大 0.47 GB・0.37 GB。
- コンパイル済みの物：`BudgetChain`・`ConvergenceChain`（とその下）は、ほかのクローンの物（`093e92da` の字）を写した。基 `2237f6df` との差は注だけ（差分で見た）。`BudgetNow` は自分の所で作った。
- `#print axioms`（自分のファイルの外の 1 枚から）：`total_chain`・`total_order`・`total_momentum`・`totalDefect_le`・`total_conclusion`・`order_total`・`nonvacuous_total`・`crest_inputs`・`crest_total`・`crest_total_E2`・`crest_total_noE2` の 11 本とも、`propext`・`Classical.choice`・`Quot.sound` の 3 つだけ。
- 文を先に置いた commit：`53d6275d`（初めの版。系 3 を含む）、`29cdcbac`（(R4) の行に項を足した版）、`1dc361a3`（段 2 とつないだ形）。どれもコンパイルが通る前。`29cdcbac`・`1dc361a3` の後、文は替えていない。初めの版からの替えは、紙の (R4-b) の知らせに依る。
- 似た枝との重なり：`fleet/1226-lean-all` と、手元に在る `fleet/1226-*` の枝の `formal/CrestFormal` を「全運動量・面積(S)・`TotalRows`」で検索し、同じ鎖は無かった（当たったのは `BudgetChain` と `L1/StepD` だけ）。名に `sys3` が付く枝は、送られた物には無い（手元のクローンは main のままで、ファイルは足されていなかった）。

## 6. 言えない事

- 10 節の 7 行の上界が成る事、`Cτ‖ξ_{θ,n}‖_{H¹}` が (R4) の足りない分をちょうど覆う事（知らせの「見込み」の形を仮定に置いただけ）。
- 帯の箱・全部の箱の、今の紙での次数（ここでは引いていない）。
- 下からの限り、符号つきで読んで系を 4 次に上げる事、`h₀`・C の値。
