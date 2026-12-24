# 定理の依存（道具が作る。手で直さない）

元は [deps.yaml](deps.yaml)。作り直し：`python tools/theory/check_deps.py --graph`。赤＝未証明、黄＝1 人、灰＝仮定、緑＝Lean。**台帳に無い仮定・例外は、ここにも出ない。**

## 物理の方程式から

```mermaid
flowchart LR
 n_C_Rspace["C.Rspace<br/>(R) 続く 4 つの配置に共通の空間"]
 n_C_lemmaA["C.lemmaA<br/>補題 A（射影の重みつきの安定）"]
 n_D_P1["D.P1<br/>相ごとの運動量の式"]
 n_D_P2["D.P2<br/>質量の式と非圧縮"]
 n_D_P3["D.P3<br/>界面の運動学の条件"]
 n_D_P4["D.P4<br/>界面の力の釣合い"]
 n_H_E1["H.E1<br/>(E1) 相ごとに滑らかな厳密解・可縮な界面 1 本・周期の一様格子・γ>0"]:::hyp
 n_P_E["P.E<br/>命題 E（射影の数値散逸は消える）【見直し中：ΣD_num の次数は誤り】"]
 n_P_W["P.W<br/>命題 W（弱形式の残りが消える）"]
 n_T_187A["T.187A<br/>定理 A（粘性が同じ。4 次）【見直し中：証明の行の抜け】"]
 n_T_187Ap["T.187Ap<br/>定理 A′（粘性が違う。(E2) で 4 次）【見直し中：証明の行の抜け】"]
 n_T_187B["T.187B<br/>定理 B（粘性が同じ。主の誤差を抜いた残りが 4.5 次）【見直し中：証明の行の抜け】"]
 n_T_ForceDual["T.ForceDual<br/>CREST の力の誤差は離散の発散 0 の双対で h^{3.5}（今の方式、条件つき）"]
 n_T_P["T.P<br/>定理 P（反復・丸めの残差つき）"]
 n_T_T1["T.T1<br/>T1 物理的整合性"]
 n_T_T2["T.T2<br/>T2 CCD の近似"]
 n_T_T4["T.T4<br/>T4 保存（相の質量・全運動量・非圧縮）"]
 n_T_T5["T.T5<br/>T5 エネルギー"]
 n_T_T6["T.T6<br/>T6 安定・頑健（長い時間の一部は 1 人）"]:::one
 n_T_T7["T.T7<br/>T7 収束（元の方程式へ）"]
 n_H_E1 --> n_C_Rspace
 n_H_E1 --> n_C_lemmaA
 n_D_P1 --> n_H_E1
 n_D_P2 --> n_H_E1
 n_D_P3 --> n_H_E1
 n_D_P4 --> n_H_E1
 n_T_P --> n_P_E
 n_H_E1 --> n_P_E
 n_T_P --> n_P_W
 n_H_E1 --> n_P_W
 n_C_Rspace --> n_T_187A
 n_H_E1 --> n_T_187A
 n_C_Rspace --> n_T_187Ap
 n_C_lemmaA --> n_T_187Ap
 n_H_E1 --> n_T_187Ap
 n_C_Rspace --> n_T_187B
 n_H_E1 --> n_T_187B
 n_T_187A --> n_T_ForceDual
 n_T_187Ap --> n_T_ForceDual
 n_H_E1 --> n_T_ForceDual
 n_C_Rspace --> n_T_P
 n_C_lemmaA --> n_T_P
 n_H_E1 --> n_T_P
 n_P_W --> n_T_T1
 n_H_E1 --> n_T_T1
 n_C_Rspace --> n_T_T2
 n_H_E1 --> n_T_T2
 n_H_E1 --> n_T_T4
 n_P_E --> n_T_T5
 n_H_E1 --> n_T_T5
 n_H_E1 --> n_T_T6
 n_T_187A --> n_T_T7
 n_T_187Ap --> n_T_T7
 n_P_W --> n_T_T7
 n_H_E1 --> n_T_T7
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## CCD の基本の式から

```mermaid
flowchart LR
 n_C_A4b["C.A4b<br/>(A4b) 界面から離れた所の移流と粘性の残り"]
 n_C_Rspace["C.Rspace<br/>(R) 続く 4 つの配置に共通の空間"]
 n_D_P5["D.P5<br/>CCD の内部の 2 行"]
 n_P_E["P.E<br/>命題 E（射影の数値散逸は消える）【見直し中：ΣD_num の次数は誤り】"]
 n_P_W["P.W<br/>命題 W（弱形式の残りが消える）"]
 n_T_187A["T.187A<br/>定理 A（粘性が同じ。4 次）【見直し中：証明の行の抜け】"]
 n_T_187Ap["T.187Ap<br/>定理 A′（粘性が違う。(E2) で 4 次）【見直し中：証明の行の抜け】"]
 n_T_187B["T.187B<br/>定理 B（粘性が同じ。主の誤差を抜いた残りが 4.5 次）【見直し中：証明の行の抜け】"]
 n_T_ForceDual["T.ForceDual<br/>CREST の力の誤差は離散の発散 0 の双対で h^{3.5}（今の方式、条件つき）"]
 n_T_P["T.P<br/>定理 P（反復・丸めの残差つき）"]
 n_T_Rapprox["T.Rapprox<br/>定理 R（拘束つきの近似。2 相の右逆）"]
 n_T_T1["T.T1<br/>T1 物理的整合性"]
 n_T_T2["T.T2<br/>T2 CCD の近似"]
 n_T_T5["T.T5<br/>T5 エネルギー"]
 n_T_T7["T.T7<br/>T7 収束（元の方程式へ）"]
 n_D_P5 --> n_C_A4b
 n_T_Rapprox --> n_C_Rspace
 n_D_P5 --> n_C_Rspace
 n_T_P --> n_P_E
 n_T_P --> n_P_W
 n_C_Rspace --> n_T_187A
 n_C_A4b --> n_T_187A
 n_C_Rspace --> n_T_187Ap
 n_C_A4b --> n_T_187Ap
 n_T_Rapprox --> n_T_187Ap
 n_C_Rspace --> n_T_187B
 n_C_A4b --> n_T_187B
 n_T_187A --> n_T_ForceDual
 n_T_187Ap --> n_T_ForceDual
 n_T_Rapprox --> n_T_ForceDual
 n_C_Rspace --> n_T_P
 n_C_A4b --> n_T_P
 n_T_Rapprox --> n_T_P
 n_D_P5 --> n_T_Rapprox
 n_P_W --> n_T_T1
 n_T_Rapprox --> n_T_T2
 n_C_Rspace --> n_T_T2
 n_C_A4b --> n_T_T2
 n_D_P5 --> n_T_T2
 n_P_E --> n_T_T5
 n_T_187A --> n_T_T7
 n_T_187Ap --> n_T_T7
 n_P_W --> n_T_T7
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## 最終の定理から逆向き

```mermaid
flowchart LR
 n_C_A4b["C.A4b<br/>(A4b) 界面から離れた所の移流と粘性の残り"]
 n_C_GridRows["C.GridRows<br/>187 の 5 節の「升目から足したほかの行」（5 行）"]
 n_C_Kc["C.Kc<br/>187 の 5 節の補題 (K-c)（すべりの項の離散の部分積分）"]
 n_C_Nnum["C.Nnum<br/>(N) の帯で q<1 になる数"]
 n_C_R45["C.R45<br/>45° の線の跡の行の下限（保証つきの計算）"]
 n_C_RegA["C.RegA<br/>(E1) の階が 5.5 強で足りるという数え（定理 A の分。(Q) は除く）"]
 n_C_RegB["C.RegB<br/>同じ数え（定理 A′ の粘性が違う所の行と、定理 B の全部の行）"]
 n_C_Rspace["C.Rspace<br/>(R) 続く 4 つの配置に共通の空間"]
 n_C_SlipRow["C.SlipRow<br/>187 の 5 節の補題（予測の曲線のずれ × 節点のすべり）"]
 n_C_Sparts["C.Sparts<br/>186 の (S1)〜(S6)（安定・替わり・整合・Θ の分。(S4) は使わない）"]
 n_C_W1["C.W1<br/>(W1) 重みつきの超近似（結びと M_C・M_T を保つ局所の準補間）"]
 n_C_W2["C.W2<br/>(W2) 密度の跳ぶ楕円型の問題の重みつきの正則"]
 n_C_lemmaA["C.lemmaA<br/>補題 A（射影の重みつきの安定）"]
 n_D_P1["D.P1<br/>相ごとの運動量の式"]
 n_D_P2["D.P2<br/>質量の式と非圧縮"]
 n_D_P3["D.P3<br/>界面の運動学の条件"]
 n_D_P4["D.P4<br/>界面の力の釣合い"]
 n_D_P5["D.P5<br/>CCD の内部の 2 行"]
 n_H_E1["H.E1<br/>(E1) 相ごとに滑らかな厳密解・可縮な界面 1 本・周期の一様格子・γ>0"]:::hyp
 n_H_E1p["H.E1p<br/>(E1′) 4 方向の接点で接触は 3 次まで"]:::hyp
 n_H_E2["H.E2<br/>(E2) 厳密な界面が格子の角を通る回数の条件"]:::hyp
 n_H_N["H.N<br/>(N) 厳密な界面の周の条件"]:::hyp
 n_H_Qquad["H.Qquad<br/>(Q) 求積の残り（Θ の帯の幅 W が到達距離より小さい事を含む）"]:::hyp
 n_H_Qres["H.Qres<br/>(Q) 反復と丸めの残差 R≤Ch⁴"]:::hyp
 n_H_S["H.S<br/>(S) τ≍h²・始めの節点は等間隔・始めの誤差 h⁴"]:::hyp
 n_H_V["H.V<br/>(V) 粘性が同じ、または (E2)"]:::hyp
 n_P_E["P.E<br/>命題 E（射影の数値散逸は消える）【見直し中：ΣD_num の次数は誤り】"]
 n_P_W["P.W<br/>命題 W（弱形式の残りが消える）"]
 n_T_187A["T.187A<br/>定理 A（粘性が同じ。4 次）【見直し中：証明の行の抜け】"]
 n_T_187Ap["T.187Ap<br/>定理 A′（粘性が違う。(E2) で 4 次）【見直し中：証明の行の抜け】"]
 n_T_187B["T.187B<br/>定理 B（粘性が同じ。主の誤差を抜いた残りが 4.5 次）【見直し中：証明の行の抜け】"]
 n_T_K["T.K<br/>定理 K（今の空間の離散 Korn）"]
 n_T_P["T.P<br/>定理 P（反復・丸めの残差つき）"]
 n_T_Rapprox["T.Rapprox<br/>定理 R（拘束つきの近似。2 相の右逆）"]
 n_T_T3["T.T3<br/>T3 段の解の存在・一意と写像"]
 n_T_Theta["T.Theta<br/>Θ の存在（面積を保って像の曲線を重ねる写像）"]
 n_X_Reexam["X.Reexam<br/>見直し中の印を依る物へ届かせる（ΣD_num と密度の違う時の行。#685 8023675442）"]:::open
 n_D_P5 --> n_C_A4b
 n_T_Rapprox --> n_C_Rspace
 n_C_Nnum --> n_C_Rspace
 n_C_R45 --> n_C_Rspace
 n_D_P5 --> n_C_Rspace
 n_H_E1 --> n_C_Rspace
 n_H_E1p --> n_C_Rspace
 n_H_N --> n_C_Rspace
 n_H_S --> n_C_Rspace
 n_C_W1 --> n_C_lemmaA
 n_C_W2 --> n_C_lemmaA
 n_H_N --> n_C_lemmaA
 n_H_E1 --> n_C_lemmaA
 n_D_P1 --> n_H_E1
 n_D_P2 --> n_H_E1
 n_D_P3 --> n_H_E1
 n_D_P4 --> n_H_E1
 n_C_RegA --> n_H_E1
 n_T_P --> n_P_E
 n_H_E1 --> n_P_E
 n_H_V --> n_P_E
 n_H_E1p --> n_P_E
 n_H_N --> n_P_E
 n_H_S --> n_P_E
 n_H_Qquad --> n_P_E
 n_X_Reexam --> n_P_E
 n_T_P --> n_P_W
 n_H_E1 --> n_P_W
 n_H_V --> n_P_W
 n_H_E1p --> n_P_W
 n_H_N --> n_P_W
 n_H_S --> n_P_W
 n_H_Qquad --> n_P_W
 n_C_Rspace --> n_T_187A
 n_C_A4b --> n_T_187A
 n_C_Sparts --> n_T_187A
 n_C_SlipRow --> n_T_187A
 n_C_Kc --> n_T_187A
 n_C_GridRows --> n_T_187A
 n_T_K --> n_T_187A
 n_T_Theta --> n_T_187A
 n_T_T3 --> n_T_187A
 n_H_E1 --> n_T_187A
 n_H_V --> n_T_187A
 n_H_E1p --> n_T_187A
 n_H_N --> n_T_187A
 n_H_S --> n_T_187A
 n_H_Qquad --> n_T_187A
 n_H_Qres --> n_T_187A
 n_X_Reexam --> n_T_187A
 n_C_R45 --> n_T_187A
 n_C_Rspace --> n_T_187Ap
 n_C_A4b --> n_T_187Ap
 n_C_Sparts --> n_T_187Ap
 n_C_SlipRow --> n_T_187Ap
 n_C_Kc --> n_T_187Ap
 n_C_GridRows --> n_T_187Ap
 n_T_K --> n_T_187Ap
 n_T_Theta --> n_T_187Ap
 n_T_T3 --> n_T_187Ap
 n_T_Rapprox --> n_T_187Ap
 n_C_Nnum --> n_T_187Ap
 n_C_lemmaA --> n_T_187Ap
 n_H_E1 --> n_T_187Ap
 n_H_E2 --> n_T_187Ap
 n_H_E1p --> n_T_187Ap
 n_H_N --> n_T_187Ap
 n_H_S --> n_T_187Ap
 n_H_Qquad --> n_T_187Ap
 n_H_Qres --> n_T_187Ap
 n_C_RegB --> n_T_187Ap
 n_X_Reexam --> n_T_187Ap
 n_C_R45 --> n_T_187Ap
 n_C_Rspace --> n_T_187B
 n_C_A4b --> n_T_187B
 n_C_Sparts --> n_T_187B
 n_C_SlipRow --> n_T_187B
 n_C_Kc --> n_T_187B
 n_C_GridRows --> n_T_187B
 n_T_K --> n_T_187B
 n_T_Theta --> n_T_187B
 n_T_T3 --> n_T_187B
 n_H_E1 --> n_T_187B
 n_H_V --> n_T_187B
 n_H_E2 --> n_T_187B
 n_H_E1p --> n_T_187B
 n_H_N --> n_T_187B
 n_H_S --> n_T_187B
 n_H_Qquad --> n_T_187B
 n_H_Qres --> n_T_187B
 n_C_RegB --> n_T_187B
 n_X_Reexam --> n_T_187B
 n_C_R45 --> n_T_187B
 n_C_Rspace --> n_T_P
 n_C_A4b --> n_T_P
 n_C_Sparts --> n_T_P
 n_C_SlipRow --> n_T_P
 n_C_Kc --> n_T_P
 n_C_GridRows --> n_T_P
 n_T_K --> n_T_P
 n_T_Theta --> n_T_P
 n_T_T3 --> n_T_P
 n_T_Rapprox --> n_T_P
 n_C_Nnum --> n_T_P
 n_C_lemmaA --> n_T_P
 n_H_E1 --> n_T_P
 n_H_V --> n_T_P
 n_H_E1p --> n_T_P
 n_H_N --> n_T_P
 n_H_S --> n_T_P
 n_H_Qquad --> n_T_P
 n_C_RegB --> n_T_P
 n_X_Reexam --> n_T_P
 n_C_R45 --> n_T_P
 n_D_P5 --> n_T_Rapprox
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## 未解決（未証明・1 人）の影響の範囲

```mermaid
flowchart LR
 n_P_E["P.E<br/>命題 E（射影の数値散逸は消える）【見直し中：ΣD_num の次数は誤り】"]
 n_P_W["P.W<br/>命題 W（弱形式の残りが消える）"]
 n_T_187A["T.187A<br/>定理 A（粘性が同じ。4 次）【見直し中：証明の行の抜け】"]
 n_T_187Ap["T.187Ap<br/>定理 A′（粘性が違う。(E2) で 4 次）【見直し中：証明の行の抜け】"]
 n_T_187B["T.187B<br/>定理 B（粘性が同じ。主の誤差を抜いた残りが 4.5 次）【見直し中：証明の行の抜け】"]
 n_T_ForceDual["T.ForceDual<br/>CREST の力の誤差は離散の発散 0 の双対で h^{3.5}（今の方式、条件つき）"]
 n_T_P["T.P<br/>定理 P（反復・丸めの残差つき）"]
 n_T_RemapCrest["T.RemapCrest<br/>今の空間で緩めた固定幅の再写像が切れ方・密度比に一様（条件つき。補題は 2 人・ε の上界は 1 人）"]:::one
 n_T_RemapFromE["T.RemapFromE<br/>固定幅の E（m+ᵀE=dᵀ）から厳密な運動量の R が作れる（一般の文）"]:::one
 n_T_RemapLower["T.RemapLower<br/>固定幅の E の局所の下界（一般の文）"]:::one
 n_T_T1["T.T1<br/>T1 物理的整合性"]
 n_T_T5["T.T5<br/>T5 エネルギー"]
 n_T_T6["T.T6<br/>T6 安定・頑健（長い時間の一部は 1 人）"]:::one
 n_T_T7["T.T7<br/>T7 収束（元の方程式へ）"]
 n_X_Reexam["X.Reexam<br/>見直し中の印を依る物へ届かせる（ΣD_num と密度の違う時の行。#685 8023675442）"]:::open
 n_T_P --> n_P_E
 n_X_Reexam --> n_P_E
 n_T_P --> n_P_W
 n_X_Reexam --> n_T_187A
 n_X_Reexam --> n_T_187Ap
 n_X_Reexam --> n_T_187B
 n_T_187A --> n_T_ForceDual
 n_T_187Ap --> n_T_ForceDual
 n_X_Reexam --> n_T_P
 n_P_W --> n_T_T1
 n_P_E --> n_T_T5
 n_X_Reexam --> n_T_T6
 n_T_187A --> n_T_T7
 n_T_187Ap --> n_T_T7
 n_P_W --> n_T_T7
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## 1 人・未証明の物に届く定理（落とさない一覧。仮定の下の数えを通る物も）

| 物 | 水準 | これに（間接も）依る定理 |
| --- | --- | --- |
| T.RemapCrest 今の空間で緩めた固定幅の再写像が切れ方・密度比に一様（条件つき。補題は 2 人・ε の上界は 1 人） | paper1 | — |
| T.RemapFromE 固定幅の E（m+ᵀE=dᵀ）から厳密な運動量の R が作れる（一般の文） | paper1 | — |
| T.RemapLower 固定幅の E の局所の下界（一般の文） | paper1 | — |
| T.T6 T6 安定・頑健（長い時間の一部は 1 人） | paper1 | — |
| X.Reexam 見直し中の印を依る物へ届かせる（ΣD_num と密度の違う時の行。#685 8023675442） | open | P.E、P.W、T.187A、T.187Ap、T.187B、T.ForceDual、T.P、T.T1、T.T5、T.T6、T.T7 |

## 定理ごとの仮定

| ID | 名 | 水準 | 要る仮定（間接も） | 定数の依存 | 実装との対応 |
| --- | --- | --- | --- | --- | --- |
| C.A4b | (A4b) 界面から離れた所の移流と粘性の残り | paper2 | — | 未登録 | 未登録 |
| C.GridRows | 187 の 5 節の「升目から足したほかの行」（5 行） | paper2 | — | 未登録 | 未登録 |
| C.Kc | 187 の 5 節の補題 (K-c)（すべりの項の離散の部分積分） | paper2 | — | 未登録 | 未登録 |
| C.Nnum | (N) の帯で q<1 になる数 | num | — | 未登録 | 未登録 |
| C.R45 | 45° の線の跡の行の下限（保証つきの計算） | num | — | 未登録 | 未登録 |
| C.RegA | (E1) の階が 5.5 強で足りるという数え（定理 A の分。(Q) は除く） | paper2 | — | 未登録 | 未登録 |
| C.RegB | 同じ数え（定理 A′ の粘性が違う所の行と、定理 B の全部の行） | paper2 | — | 未登録 | 未登録 |
| C.Rspace | (R) 続く 4 つの配置に共通の空間 | paper2 | H.E1、H.E1p、H.N、H.S | 未登録 | 未登録 |
| C.SlipRow | 187 の 5 節の補題（予測の曲線のずれ × 節点のすべり） | paper2 | — | 未登録 | 未登録 |
| C.Sparts | 186 の (S1)〜(S6)（安定・替わり・整合・Θ の分。(S4) は使わない） | paper2 | — | 未登録 | 未登録 |
| C.W1 | (W1) 重みつきの超近似（結びと M_C・M_T を保つ局所の準補間） | paper2 | — | 未登録 | 未登録 |
| C.W2 | (W2) 密度の跳ぶ楕円型の問題の重みつきの正則 | paper2 | — | 未登録 | 未登録 |
| C.lemmaA | 補題 A（射影の重みつきの安定） | paper2 | H.E1、H.N | 未登録 | 未登録 |
| P.E | 命題 E（射影の数値散逸は消える）【見直し中：ΣD_num の次数は誤り】 | paper2 | H.E1、H.E1p、H.N、H.Qquad、H.S、H.V | 未登録 | 未登録 |
| P.W | 命題 W（弱形式の残りが消える） | paper2 | H.E1、H.E1p、H.N、H.Qquad、H.S、H.V | 未登録 | 未登録 |
| T.187A | 定理 A（粘性が同じ。4 次）【見直し中：証明の行の抜け】 | paper2 | H.E1、H.E1p、H.N、H.Qquad、H.Qres、H.S、H.V | C に密度比は入らない・1/ν_min（187 §6） | 残差の線は τh⁴（ノルムは 187 §5.1）：#685 8021010075 の 2・5・7 節。今の固定の線は h→0 で満たさない |
| T.187Ap | 定理 A′（粘性が違う。(E2) で 4 次）【見直し中：証明の行の抜け】 | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qquad、H.Qres、H.S | a・ε^s/τ²・K₁・(E2) の定数。密度比は入らない（187 §5.2） | 残差の線は τh⁴：#685 8021010075 の 2 節。粘性比 100 の換算は、行列の重みだけ替えた数 |
| T.187B | 定理 B（粘性が同じ。主の誤差を抜いた残りが 4.5 次）【見直し中：証明の行の抜け】 | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qquad、H.Qres、H.S、H.V | 未登録 | 残差の線は τh^{4.5}：#685 8021010075 の 2・5 節（Θ は 8020187993 の②の表）。今の固定の線は h→0 で満たさない |
| T.D | 定理 D（1 歩の質量・全運動量・エネルギー） | paper2 | — | 未登録 | 未登録 |
| T.Floor | 毎歩同じ残差が保つ寄生流は拘束つき最小問題の解で大きさは残差÷τ（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.ForceDual | CREST の力の誤差は離散の発散 0 の双対で h^{3.5}（今の方式、条件つき） | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.ForceSplit | 発散 0 の場に効く界面の力は定数の圧力を引いた H^{-1/2}(Γ) の距離（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.K | 定理 K（今の空間の離散 Korn） | paper2 | — | 未登録 | 粘性の行列の則と点数：#685 8020312193 の 1・2 節（厳密な a との一般固有値の測りは無い） |
| T.KornSharp | 粘性の重みつき Korn の後ろの項の最良の係数（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.LaplaceSplit | 円では平均の圧力差は力の一定の分だけ・寄生流は残りだけを読む（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.MidpointLoad | 中点則の源への応答は勾配の大きさだけでは ν と歩の数の両方に一様な界が出ない（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.NoPersist | CREST で時間で繰り返す解は段の速度 y_m が一様（今の方式） | paper2 | — | 未登録 | 未登録 |
| T.NoPersistYn | 時間で繰り返す解は y_n も 0（表が替わらない時。今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.NoSteady | 界面が止まった 2 相の定常の流れは接線の力だけが保てる（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.P | 定理 P（反復・丸めの残差つき） | paper2 | H.E1、H.E1p、H.N、H.Qquad、H.S、H.V | 未登録 | 各残差 → 台本の止め方・換算：#685 8021010075 の 2 節の表の全部の行（κ と、前に付く物は 8021042700 の 1・2 節） |
| T.Parasitic | 不等間隔の円の標本から始めた寄生流は C√γh⁶（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.PhysRatio | 線形の 2 相 Stokes の応答の物性比への依り方（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.Rapprox | 定理 R（拘束つきの近似。2 相の右逆） | paper2 | — | 未登録 | 拘束の行の残り → κ の換算：#685 8021042700 の 1 節（9 配置の数） |
| T.RemapCrest | 今の空間で緩めた固定幅の再写像が切れ方・密度比に一様（条件つき。補題は 2 人・ε の上界は 1 人） | paper1 | — | 未登録 | 未登録 |
| T.RemapFromE | 固定幅の E（m+ᵀE=dᵀ）から厳密な運動量の R が作れる（一般の文） | paper1 | — | 未登録 | 未登録 |
| T.RemapLower | 固定幅の E の局所の下界（一般の文） | paper1 | — | 未登録 | 未登録 |
| T.RemapMomentum | 運動量を厳密にする時の場の替わりの下界 |D_c|/√Σm（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.RemapRelaxed | (1+ε+Cη²) に緩めた固定幅の再写像（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.RemapWidth | 局所に安定な基底では固定幅の縮小の再写像が在る ⇔ G+≼G-（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.RestA | 静止・一様な並進は全部の歩で厳密な解（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.RestB | その静止の歩は面積の式の小さい根で一意（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.RestPressure | 厳密な静止でも後処理の圧力の誤差は H^{4.5}・点の跳びは H⁴（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.Rresid | 定理 R（反復の残差は増幅されない。13 節） | lean | — | 未登録 | 未登録 |
| T.StartRecover | 静止から放した問題の正の時刻の誤差 C(τ²t^{-3/4}+h^{4.5}t^{-5/4})（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.StartRecoverSharp | 同じ仮定で τ≤t≤T の全部で C(h⁴+τ²)t^{-3/4}（定理 3′。一般の文） | paper2 | — | 未登録 | 未登録 |
| T.T1 | T1 物理的整合性 | paper2 | H.E1、H.E1p、H.N、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T2 | T2 CCD の近似 | paper2 | H.E1、H.E1p、H.N、H.S | 未登録 | 未登録 |
| T.T3 | T3 段の解の存在・一意と写像 | paper2 | — | 未登録 | 未登録 |
| T.T4 | T4 保存（相の質量・全運動量・非圧縮） | paper2 | H.E1、H.E1p、H.N、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T5 | T5 エネルギー | paper2 | H.E1、H.E1p、H.N、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T6 | T6 安定・頑健（長い時間の一部は 1 人） | paper1 | H.E1、H.E1p、H.N、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T7 | T7 収束（元の方程式へ） | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.Theta | Θ の存在（面積を保って像の曲線を重ねる写像） | paper2 | — | 未登録 | 標本 1024 点・止め 1e-12・3 回・帯 0.08：#685 8021010075 の 2 節の Θ の 2 行、隙間の測りは 8020187993 |
| T.VirialID | ½‖y_n‖²+Στa+ΣD_num＝½‖y₀‖²+2A(P(c₀)−P(c_n))（今の方式） | paper2 | — | 未登録 | 未登録 |
| X.Reexam | 見直し中の印を依る物へ届かせる（ΣD_num と密度の違う時の行。#685 8023675442） | open | — | 未登録 | 未登録 |
