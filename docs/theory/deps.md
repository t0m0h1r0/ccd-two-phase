# 定理の依存（道具が作る。手で直さない）

元は [deps.yaml](deps.yaml)。作り直し：`python tools/theory/check_deps.py --graph`。赤＝未証明、黄＝1 人、灰＝仮定、緑＝Lean。**台帳に無い仮定・例外は、ここにも出ない。**

## 物理の方程式から

```mermaid
flowchart LR
 n_C_Gamma["C.Gamma<br/>補題 Γ（γ>0 と法線の応力の条件から、界面は L²(0,T;H^{6.5+δ})∩C([0,T];H^{6+δ})）"]
 n_C_Jinf["C.Jinf<br/>補題 J∞（Θ の隙間の最大の和。Σh^{-1}‖j_n‖∞≤C は定理 P のほかの仮定から出る）"]
 n_C_Kstab["C.Kstab<br/>補題 K（K* の L² の安定と、曲線の空間の逆の不等式。h → 0 の文）"]
 n_C_KstarD["C.KstarD<br/>補題 K の右辺に足し物が在る形（設計の枝の補題 A の d の行。C.lemmaA とは別の物）"]
 n_C_LemmaN["C.LemmaN<br/>補題 N（比べる相手の節点の速度 K*_X̂v の ∂_s の有界と時間の替わり。h → 0 の文）"]
 n_C_LemmaNp["C.LemmaNp<br/>補題 N⁺（節点の速度の法線の成分の、微分 2 つ。h → 0 の文）"]
 n_C_LemmaNpThree["C.LemmaNpThree<br/>補題 N⁺ の (N⁺3)（節点の速度と、点ごとの相手の差の ∂_s が L² で h^{7/2}。h → 0 の文）"]:::one
 n_C_LipDD["C.LipDD<br/>補題 Δ（K* の答えの、曲線の誤差による分の、続く 2 本の曲線の間の差。h → 0 の文）と、η の分けの表"]
 n_C_LipG["C.LipG<br/>補題 L・系 L′（1 歩の隙間の主の項は曲線に H¹ で Lipschitz。h → 0 の文）"]
 n_C_NuDecay["C.NuDecay<br/>命題 ν2（(β₂) の下で、曲線の誤差の 2 階の微分の時間の和は h^{p−1/2} 以下。表面張力と粘性の釣り合い）"]
 n_C_NuGap["C.NuGap<br/>補題 ν1（隙間の中の曲線の誤差の分の微分は、曲線の誤差の 2 階の微分と H¹ で抑わる。h → 0 の文）"]
 n_C_Rspace["C.Rspace<br/>(R) 続く 4 つの配置に共通の空間"]
 n_C_Sparts["C.Sparts<br/>186 の (S1)〜(S6)（安定・替わり・整合・Θ の分。(S4) は使わない）"]
 n_C_lemmaA["C.lemmaA<br/>補題 A（射影の重みつきの安定）"]
 n_D_P1["D.P1<br/>相ごとの運動量の式"]
 n_D_P2["D.P2<br/>質量の式と非圧縮"]
 n_D_P3["D.P3<br/>界面の運動学の条件"]
 n_D_P4["D.P4<br/>界面の力の釣合い"]
 n_D_R4["D.R4<br/>第 21 版の作り（道 4′・再写像の分割なし・重なりの点。作りの紙の候補で採用ではない。(M3) は未判定。c_P・Z_m・M_C・M_T・相の札・粘性・P⁺ の空間・τ は今の方式のまま）"]
 n_D_W["D.W<br/>弱形式 (W)"]
 n_D_iiM["D.iiM<br/>方式の定義：1 歩 (ii-M)（速度の空間・K*・5 段）"]
 n_H_E1["H.E1<br/>(E1) 相ごとに滑らかな厳密解・可縮な界面 1 本・周期の一様格子・γ>0（体積力と法線の荷重は空間の階つきで時間に連続：ユーザーが採った。#145 8103170482）"]:::hyp
 n_P_A2["P.A2<br/>命題 A″（密度か粘性が違う。(E2) なしで、段の値の時間の 2 乗平均と、各時刻の界面のずれの H^{−1/2} が C(h⁴ + m_s^{−1}h^{3.5})。標本の間を含む Σ_n‖j_n‖ ≤ Ch⁴ を足せば Ch⁴）"]
 n_P_E["P.E<br/>命題 E（射影の数値散逸の時間の和は τ³ で消える）"]
 n_P_W["P.W<br/>命題 W（時間で積んだ弱形式の残りと ‖∇·u_h‖_{H^{−1}} が消える）"]
 n_P_WXi["P.WXi<br/>命題 WΞ（定理 B の (W, Ξ) の問題の解の階：先験的な限り・一意・存在。τ に一様）"]
 n_T_187A["T.187A<br/>定理 A（密度も粘性も同じ。各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次）"]
 n_T_187Ap["T.187Ap<br/>定理 A′（密度か粘性が違う。(E2) で、各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次）"]
 n_T_187Ap35["T.187Ap35<br/>定理 A′ の (E2) を置かない列（密度か粘性が違う。各時刻 3.5 次）"]
 n_T_187B["T.187B<br/>定理 B（本線の外。密度も粘性も同じ。主の誤差を抜いた残りは 4 次まで。4.5 次は言わない：hyps の b1〜b5・b7〜b10 は、言えていない 4.5 次の条件の並び）"]:::one
 n_T_APosterioriEq["T.APosterioriEq<br/>密度も粘性も同じ時の条件つきの事後の不等式（187 に替わる物でない別の文の候補）：(H1)〜(H4) の持ち上げと滑らかな本当の解が在れば、相対エネルギー E は exp(∫A)·(E(0)+∫Res) で抑わる。(N0)・近さ・h の条件は入らない（全体は D2 1 人。行 4・5・6・8 だけ 2 人）"]:::one
 n_T_D["T.D<br/>定理 D（1 歩の質量・全運動量・エネルギー）"]
 n_T_Floor["T.Floor<br/>毎歩同じ残差が保つ寄生流は拘束つき最小問題の解で大きさは残差÷τ（今の方式、条件つき）"]
 n_T_ForceDual["T.ForceDual<br/>CREST の力の誤差は離散の発散 0 の双対で h^{3.5}（今の方式、条件つき）"]
 n_T_InfSupMixed["T.InfSupMixed<br/>結びの空間の混合の問題（圧力 2 つ＋M_C・M_T）の下界 β は h・切れ方・密度比・粘性比に依らず在り、余りは (1,1,−1,0) の 1 次元。積率 0 の試しに限っても圧力の側は同じ（今の方式、条件つき）"]
 n_T_K["T.K<br/>定理 K（今の空間の離散 Korn）"]
 n_T_L842["T.L842<br/>定理 L（局所の収支の整合。付け替えを除いた欠けの T までの和の 2 乗平均。今の仮定で言える次数。主：(E2) の下で全部の箱と動く帯は h³ 以下、動かない帯は h^{2.5}、最大の箱は h²。系：(E2) が無くても全部の箱と動く帯は h^{2.5} 以下、動かない帯は h²、最大の箱は h^{1.5}。右辺に残る丸めの項を除けば、動かない帯は h³・h^{2.5}、最大の箱は h^{2.5}・h²。主張の主 3.5 次・系 3 次には、証明の無い条件が 1 つ要る〔(β₂)〕。ほかに、3.5 次（系 3 次）で消えると読むには Σ_nΩ_n ≤ Ch^{p+1/2}〔丸めの床が在るので格子の幅の範囲つき。証明は無い〕が要る：T.L842b。条件つき）"]
 n_T_L842b["T.L842b<br/>定理 L の主張の次数（証明の無い条件 (β₂) の下。右辺に残る丸めの項 h^{−1}Σ_nΩ_n などを除いた数。ほかに、3.5 次（系 3 次）で消えると読むには Σ_nΩ_n ≤ Ch^{p+1/2}〔丸めの床が在るので格子の幅の範囲つき。証明は無い〕が要る。主：(E2) の下で全部の箱は h^{3.5}、帯の箱は界面が動く問題で h^{3.5}・動かない時 h³、最大の箱は h^{2.5}。系：全部の箱は h³、帯は h³・h^{2.5}、最大は h²。条件つき）"]
 n_T_MixedEq["T.MixedEq<br/>今の方式の段は、相ごとの圧力と界面の応力を乗数に持つ混合の問題と解を替えずに同値で、乗数は在り余りは圧力の定数の 1 次元（今の方式、条件つき。終わりの射影が同じ形である事は D11 1 人：x5）"]
 n_T_MultConv["T.MultConv<br/>密度か粘性が違う時、段と終わりの乗数の和は厳密の圧力と界面の応力へ、圧力の L²・応力の H^{-1/2} の時間の 2 乗平均で h^{3−δ}。段の乗数だけでは決まったずれ 2τπ̂（h²）が残る（今の方式、条件つき。M_C・M_T の近似の次数と面積の直しの行は見ていない）"]
 n_T_NoPersist["T.NoPersist<br/>CREST で時間で繰り返す解は段の速度 y_m が一様（今の方式）"]
 n_T_NoPersistYn["T.NoPersistYn<br/>界面が止まった（並進でない）時間で繰り返す解は y_n も 0（表が替わらない時。今の方式、条件つき）"]
 n_T_P["T.P<br/>定理 P（反復・丸めの残差つき。各時刻の最大の 𝓔 と段の勾配の時間の 2 乗平均）"]
 n_T_Parasitic["T.Parasitic<br/>不等間隔の円の標本から始めた寄生流は C√γh⁶（今の方式、条件つき）"]
 n_T_R4C2["T.R4C2<br/>塊から小片への延長の定数 C₂ は h と切れ方に一様（有界だけ。値は出ない）"]
 n_T_R4Cons["T.R4Cons<br/>道 4′ の段でエネルギー・全運動量・面積・q の等式が成る（λ・δ′・弁なし。紙の候補）"]
 n_T_R4CountOnce["T.R4CountOnce<br/>道 4′ で圧力と表面張力を二重に数えない：弧の共通の応力を T̂n と書くと T_Ln＝T̂n＋w_L G・T_Hn＝T̂n−w_H G で、相の小片の収支は「片側の値・源なし」か「共通の値・弧の源 f_C」のどちらか 1 つ（混ぜると w_α G が 2 回入る）。段と終わりの式の和では γ の項は 1 つ（和の式は D4・C の 2 人、弧の読みは D4・D6 の 2 人）"]
 n_T_R4Energy["T.R4Energy<br/>M4 1 歩で E_{n+1}＝E_n−τa(y_m,y_m)−𝒟・𝒟≥0（全運動量も厳密）"]
 n_T_R4EnergyParts["T.R4EnergyParts<br/>M4 の内訳 2𝒟＝‖(1−P₀)z‖²_n＋(‖P₀z‖²_n−‖RP₀z‖²_{n+1})＋‖(1−P⁺)RP₀z‖²_{n+1}"]
 n_T_R4EtaBlock["T.R4EtaBlock<br/>塊の多項式 q_a を点の旧い位置 η の多項式に取れば (b) は写像 Φ の形に依らず成り塊が欠けない"]
 n_T_R4GateRows["T.R4GateRows<br/>道 4′ の歩ごとの門の形で、段の質量の行列・Gram の下からの一様は G3（塊ごとの一般固有値の定め）の量から出て、#2 の行の因子は G13（切れたセルでは多項式をセルの全体で読む）の量で抑えられ、本当の誤差の sup を別に使わない（切れた K の sup には延長の定数 C₂ が残る。紙の候補・条件つき）"]
 n_T_R4K1["T.R4K1<br/>K1 質量はセル×相ごとの共有の面の流束で厳密に収支する（重なりの点）"]
 n_T_R4K2["T.R4K2<br/>K2 運動量の収支が共有の面の流束の等式で余りなしに成る（射影の流束は P₀ の 1 組・Λ_p（則の外れは q の道に含む））"]
 n_T_R4K2End["T.R4K2End<br/>終わりの射影 P⁺ が替えるセル×相の小片 K の運動量は、弧の項つきで面の流束の和に等しい：−Σ_{ξ∈K}ω n(ξ)＝τ∮_{∂K}T′ν（T′＝−P̂′I＋Σ_a H′_a。格子の面でも弧でも値は 1 つで、セルで足すと弧の項は消える）"]
 n_T_R4K3["T.R4K3<br/>K3 一様な流れでは射影・継ぎ目の流束が 0 で運びは U·F^m_e（運びと質量が同じ q・Λ_p。M_e は検査だけ）"]
 n_T_R4K4["T.R4K4<br/>K4 P₀z を面の近くで読んでよければ流束の読む幅は固定（塊 3 段分と基底の台と 1 回の動き）"]
 n_T_R4K5["T.R4K5<br/>K5 射影の流束の流出を引いて読めば応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} ℓ（𝓔 が q 次を仮定に置く）"]
 n_T_R4K5Hei["T.R4K5Hei<br/>再写像を丙 R̂＝S₀Ŝ_mR₀ に替えた形でも、K5 の射影の流出を引いた応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} L_f（条件つき）"]
 n_T_R4K5R0["T.R4K5R0<br/>再写像を甲 R₀・乙 S₀R₀ に替えた形でも、K5 の射影の流出を引いた応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} L_f（条件つき）"]
 n_T_R4LineC["T.R4LineC<br/>h≤h₀ で、q4 が成り直前の歩と今の歩の誤差の限りが在る歩では、その歩の線 (c) Σθ_K≤1/8・Σθ⁰_K≤1/8 が成る"]
 n_T_R4M3Cond["T.R4M3Cond<br/>(M3) の条件つきの 1 本（読み。(M3) は未判定で、採用でも成立でもない）：道 4′ の甲 R₀・乙 S₀R₀・丙 R̂ の列で、条件 あ1〜あ5・い1〜い5・(う) は下の仮定の一覧の下で 1 行ずつ引け（あ5 は作りの句のみ。い4 の 𝒢_n≤0 は甲・乙で失う）、見た 13 組の中に両方を満たす作りが無い組は見つからない"]
 n_T_R4MassQuad["T.R4MassQuad<br/>中点則の写像では弧・小片・重なりの面積と質量の流束が閉じた式で出て収支は丸めで成る"]
 n_T_R4NoSeam["T.R4NoSeam<br/>歩の終わりのノルムと次の歩の始めのノルムは同じ数で継ぎ目の外れ ε_n は 0"]
 n_T_R4Order["T.R4Order<br/>道 4′ の段の解と継ぎ目は時刻 n の仮定だけで決まり帰納の順は循環しない（順の 1〜5。紙の候補）"]
 n_T_R4OverlapPoints["T.R4OverlapPoints<br/>新しい点を重なりの点の全部に取れば新しい側の係数は 0 で固定幅の再写像の縮小が通る（(b) は旧い小片だけ）"]
 n_T_R4PointsQ["T.R4PointsQ<br/>点の集まりを重なりの点に替えても (Q)(i)(iii) は今と同じ冪以上で成り段と終わりの質量の行列の整合と結びの Gram の一様が成る"]
 n_T_R4Rate["T.R4Rate<br/>第 21 版（分割なし・重なりの点）の次数（紙の候補・条件つき・残差 0）。(H1)〜(H5) の下で定数 C₁ と h₀>0 が在り、h≤h₀・Nτ≤T なら、各歩で T.R4Step の球の中の段の解を取った数値解は max_{n≤N}𝓔_n＋(Σ_{n<N}τ‖∇e_m‖²)^{1/2}≤C₁h^q（q は密度も粘性も同じか (E2) の下で 4、どちらかが違い (E2) が無い時 3.5。時間は 2 次：τ≍h² なので h⁴＋τ² と同じ。𝓔 は 187 の 1 節、速度のノルムはその時刻の点 Q_n の和）。使う格子では h≤h₀ を確かめる手が無い（使う格子に当たるとは言えない）"]
 n_T_R4RateRes["T.R4RateRes<br/>第 21 版の次数（残差つき。条件つき・紙の候補。残差 0 の文 T.R4Rate とは別の文）。(H1)〜(H6)（(H1) の「残差 0」を外す）の下で定数 C と h₀>0 が在り、h≤h₀・Nτ≤T で、歩 0〜N−1 の全部と始めの状態で門「枝の余裕」が通り q4 が成り、線 (S1)〜(S6) が成るなら、各歩で Φ(S̃_n;T̃_n,θ̃) が T.R4Step の球の中にただ 1 つ定まり、max_{n≤N}𝓔(S̃_n)＋(Σ_{n<N}τ‖∇e♮_m‖²)^{1/2}≤C(h^q＋R)（q は密度も粘性も同じか (E2) の下で 4、どちらかが違い (E2) が無い時 3.5。𝓔(S̃_n) は計算された状態の誤差（Q̃_n の点の和、c̃_n）、左辺の散逸は厳密な 1 歩の段の物）。使う格子では h≤h₀ を確かめる手が無い（使う格子に当たるとは言えない）"]
 n_T_R4Remap["T.R4Remap<br/>固定幅の再写像 R の縮小（代数。‖Rv‖≤‖v‖・一様な場・相ごとの全運動量）"]
 n_T_R4Rest["T.R4Rest<br/>道 4′ の静止の平衡：y_n＝V（一様。0 を含む）で各滴が離散の停留点（∇L_Q＝p_i∇A_i。等間隔の円はこれ）なら y_{n+1}＝V・c_{n+1}＝c_n＋τV が 1 歩の厳密な解（全部の歩で。滴ごとの p_i が違ってもよい）。V＝0・滴 1 つで τ≤c₁h((ρ_L+ρ_H)R/γ)^{1/2} ならほかの解は無い"]
 n_T_R4Step["T.R4Step<br/>道 4′ の段の解は予測の曲線のまわりの球（H¹・半径 h²）の中にただ 1 つ（紙の候補）"]
 n_T_R4ThinSlice["T.R4ThinSlice<br/>新しい片の逆像で (c′) の Σg_n≤C_g に足りる条件は、厚い片は片ごとの定数（はさみ：面積の差が小さい多項式の片の定数の 2 倍）、薄い片は面積の小ささ×絶対の外れで受けて、C₀h²≤c と C₂′(h⁵+h²|e_m|_∞)≤c（条件つき）"]
 n_T_RestA["T.RestA<br/>静止・一様な並進は全部の歩で厳密な解（今の方式、条件つき）"]
 n_T_RestB["T.RestB<br/>その静止の歩は面積の式の小さい根で一意（今の方式、条件つき）"]
 n_T_RestPressure["T.RestPressure<br/>厳密な静止でも後処理の圧力の誤差は定数 1 つを除いて H^{4.5}・点の跳びは H⁴（今の方式、条件つき）"]
 n_T_S842["T.S842<br/>全運動量の欠け S（停止の線 τh⁴ の版。主：(E2) の下で S ≤ Ch⁴。系：S ≤ Ch^{3.5}。条件つき）"]
 n_T_SeamCounter["T.SeamCounter<br/>LT-9 今の継ぎ目では h^{-2} の先に一様な 4 次が無い反例 σ=c²h⁶K（条件付き）"]
 n_T_SeamIdentity["T.SeamIdentity<br/>LT-1 継ぎ目の全運動量の欠けの等式と「速度か形」の下からの評価（今の方式）"]
 n_T_SeamUpper["T.SeamUpper<br/>LT-10 今の継ぎ目の欠けの上界 σ≤Ch⁶（大きさ。条件付き）"]
 n_T_T1["T.T1<br/>T1 物理的整合性"]
 n_T_T2["T.T2<br/>T2 CCD の近似"]
 n_T_T3["T.T3<br/>T3 段の解の存在・一意と写像"]
 n_T_T4["T.T4<br/>T4 保存（相の質量・全運動量・非圧縮）"]
 n_T_T5["T.T5<br/>T5 エネルギー"]
 n_T_T6["T.T6<br/>T6 安定・頑健（長い時間の一部は 1 人）"]:::one
 n_T_T7["T.T7<br/>T7 収束（元の方程式へ）"]
 n_T_Theta["T.Theta<br/>Θ の存在（面積を保って像の曲線を重ねる写像）"]
 n_T_VirialID["T.VirialID<br/>½‖y_n‖²+Στa+ΣD_num＝½‖y₀‖²+2A(P(c₀)−P(c_n))（今の方式）"]
 n_H_E1 --> n_C_Gamma
 n_C_LipG --> n_C_Jinf
 n_H_E1 --> n_C_Jinf
 n_D_iiM --> n_C_Kstab
 n_C_Kstab --> n_C_KstarD
 n_C_Kstab --> n_C_LemmaN
 n_C_KstarD --> n_C_LemmaN
 n_C_LemmaN --> n_C_LemmaNp
 n_C_Kstab --> n_C_LemmaNp
 n_C_LemmaNp --> n_C_LemmaNpThree
 n_C_LipG --> n_C_LipDD
 n_C_LemmaN --> n_C_LipDD
 n_C_Kstab --> n_C_LipG
 n_C_KstarD --> n_C_LipG
 n_T_P --> n_C_NuDecay
 n_C_NuGap --> n_C_NuDecay
 n_C_Kstab --> n_C_NuDecay
 n_C_LemmaN --> n_C_NuDecay
 n_H_E1 --> n_C_NuDecay
 n_C_LipG --> n_C_NuGap
 n_C_LemmaN --> n_C_NuGap
 n_H_E1 --> n_C_Rspace
 n_C_LemmaN --> n_C_Sparts
 n_D_iiM --> n_C_Sparts
 n_H_E1 --> n_C_lemmaA
 n_D_W --> n_D_R4
 n_D_iiM --> n_D_R4
 n_D_P1 --> n_D_W
 n_D_P4 --> n_D_W
 n_D_W --> n_D_iiM
 n_D_P1 --> n_H_E1
 n_D_P2 --> n_H_E1
 n_D_P3 --> n_H_E1
 n_D_P4 --> n_H_E1
 n_T_187Ap35 --> n_P_A2
 n_H_E1 --> n_P_A2
 n_T_P --> n_P_E
 n_H_E1 --> n_P_E
 n_T_P --> n_P_W
 n_H_E1 --> n_P_W
 n_H_E1 --> n_P_WXi
 n_C_Gamma --> n_T_187A
 n_C_Rspace --> n_T_187A
 n_C_Sparts --> n_T_187A
 n_T_K --> n_T_187A
 n_C_LipG --> n_T_187A
 n_C_LemmaN --> n_T_187A
 n_C_LemmaNp --> n_T_187A
 n_C_LipDD --> n_T_187A
 n_T_Theta --> n_T_187A
 n_T_T3 --> n_T_187A
 n_H_E1 --> n_T_187A
 n_C_Gamma --> n_T_187Ap
 n_C_Rspace --> n_T_187Ap
 n_C_Sparts --> n_T_187Ap
 n_T_K --> n_T_187Ap
 n_C_LipG --> n_T_187Ap
 n_C_LemmaN --> n_T_187Ap
 n_C_LemmaNp --> n_T_187Ap
 n_C_LipDD --> n_T_187Ap
 n_T_Theta --> n_T_187Ap
 n_T_T3 --> n_T_187Ap
 n_C_lemmaA --> n_T_187Ap
 n_H_E1 --> n_T_187Ap
 n_C_Gamma --> n_T_187Ap35
 n_C_Rspace --> n_T_187Ap35
 n_C_Sparts --> n_T_187Ap35
 n_T_K --> n_T_187Ap35
 n_C_LipG --> n_T_187Ap35
 n_C_LemmaN --> n_T_187Ap35
 n_C_LemmaNp --> n_T_187Ap35
 n_C_LipDD --> n_T_187Ap35
 n_T_Theta --> n_T_187Ap35
 n_T_T3 --> n_T_187Ap35
 n_H_E1 --> n_T_187Ap35
 n_C_Gamma --> n_T_187B
 n_C_Rspace --> n_T_187B
 n_C_Sparts --> n_T_187B
 n_T_K --> n_T_187B
 n_C_LipG --> n_T_187B
 n_C_LemmaN --> n_T_187B
 n_C_LemmaNp --> n_T_187B
 n_C_LipDD --> n_T_187B
 n_C_LemmaNpThree --> n_T_187B
 n_T_Theta --> n_T_187B
 n_T_T3 --> n_T_187B
 n_P_WXi --> n_T_187B
 n_H_E1 --> n_T_187B
 n_D_W --> n_T_APosterioriEq
 n_D_P2 --> n_T_APosterioriEq
 n_D_P3 --> n_T_APosterioriEq
 n_D_iiM --> n_T_D
 n_D_iiM --> n_T_Floor
 n_T_187A --> n_T_ForceDual
 n_T_187Ap --> n_T_ForceDual
 n_H_E1 --> n_T_ForceDual
 n_T_MixedEq --> n_T_InfSupMixed
 n_D_iiM --> n_T_InfSupMixed
 n_H_E1 --> n_T_InfSupMixed
 n_D_iiM --> n_T_K
 n_T_P --> n_T_L842
 n_C_NuGap --> n_T_L842
 n_H_E1 --> n_T_L842
 n_T_L842 --> n_T_L842b
 n_C_NuDecay --> n_T_L842b
 n_T_P --> n_T_L842b
 n_H_E1 --> n_T_L842b
 n_D_iiM --> n_T_MixedEq
 n_H_E1 --> n_T_MixedEq
 n_T_InfSupMixed --> n_T_MultConv
 n_T_187Ap --> n_T_MultConv
 n_D_iiM --> n_T_MultConv
 n_T_D --> n_T_NoPersist
 n_D_iiM --> n_T_NoPersistYn
 n_C_Gamma --> n_T_P
 n_C_Rspace --> n_T_P
 n_C_Sparts --> n_T_P
 n_T_K --> n_T_P
 n_C_LipG --> n_T_P
 n_C_LemmaN --> n_T_P
 n_C_LemmaNp --> n_T_P
 n_C_LipDD --> n_T_P
 n_C_Jinf --> n_T_P
 n_T_Theta --> n_T_P
 n_T_T3 --> n_T_P
 n_C_lemmaA --> n_T_P
 n_H_E1 --> n_T_P
 n_D_iiM --> n_T_Parasitic
 n_D_R4 --> n_T_R4C2
 n_D_R4 --> n_T_R4Cons
 n_D_R4 --> n_T_R4CountOnce
 n_T_R4Cons --> n_T_R4Energy
 n_T_R4Remap --> n_T_R4Energy
 n_D_R4 --> n_T_R4Energy
 n_T_R4Energy --> n_T_R4EnergyParts
 n_D_R4 --> n_T_R4EnergyParts
 n_D_R4 --> n_T_R4EtaBlock
 n_T_R4C2 --> n_T_R4GateRows
 n_D_R4 --> n_T_R4GateRows
 n_D_R4 --> n_T_R4K1
 n_D_R4 --> n_T_R4K2
 n_D_R4 --> n_T_R4K2End
 n_T_R4K2 --> n_T_R4K2End
 n_T_R4K1 --> n_T_R4K3
 n_T_R4K2 --> n_T_R4K3
 n_D_R4 --> n_T_R4K3
 n_T_R4K2 --> n_T_R4K4
 n_D_R4 --> n_T_R4K4
 n_T_R4K2 --> n_T_R4K5
 n_T_R4PointsQ --> n_T_R4K5
 n_D_R4 --> n_T_R4K5
 n_T_R4K5 --> n_T_R4K5Hei
 n_D_R4 --> n_T_R4K5Hei
 n_T_R4K5 --> n_T_R4K5R0
 n_D_R4 --> n_T_R4K5R0
 n_T_R4C2 --> n_T_R4LineC
 n_T_R4PointsQ --> n_T_R4LineC
 n_D_R4 --> n_T_R4LineC
 n_T_R4K4 --> n_T_R4M3Cond
 n_T_R4K1 --> n_T_R4M3Cond
 n_T_R4K2 --> n_T_R4M3Cond
 n_T_R4K3 --> n_T_R4M3Cond
 n_T_R4K5 --> n_T_R4M3Cond
 n_T_R4K5R0 --> n_T_R4M3Cond
 n_T_R4K5Hei --> n_T_R4M3Cond
 n_T_R4Cons --> n_T_R4M3Cond
 n_T_R4CountOnce --> n_T_R4M3Cond
 n_T_R4Rest --> n_T_R4M3Cond
 n_T_R4K2End --> n_T_R4M3Cond
 n_T_R4Energy --> n_T_R4M3Cond
 n_T_R4EnergyParts --> n_T_R4M3Cond
 n_D_R4 --> n_T_R4M3Cond
 n_H_E1 --> n_T_R4M3Cond
 n_D_R4 --> n_T_R4MassQuad
 n_D_R4 --> n_T_R4NoSeam
 n_T_R4Step --> n_T_R4Order
 n_T_R4PointsQ --> n_T_R4Order
 n_D_R4 --> n_T_R4Order
 n_T_R4Remap --> n_T_R4OverlapPoints
 n_D_R4 --> n_T_R4OverlapPoints
 n_D_R4 --> n_T_R4PointsQ
 n_T_R4Step --> n_T_R4Rate
 n_T_R4Order --> n_T_R4Rate
 n_T_R4Remap --> n_T_R4Rate
 n_T_R4LineC --> n_T_R4Rate
 n_T_R4PointsQ --> n_T_R4Rate
 n_T_R4OverlapPoints --> n_T_R4Rate
 n_T_R4EtaBlock --> n_T_R4Rate
 n_T_R4NoSeam --> n_T_R4Rate
 n_H_E1 --> n_T_R4Rate
 n_D_R4 --> n_T_R4Rate
 n_T_R4Step --> n_T_R4RateRes
 n_T_R4Order --> n_T_R4RateRes
 n_T_R4Remap --> n_T_R4RateRes
 n_T_R4LineC --> n_T_R4RateRes
 n_T_R4PointsQ --> n_T_R4RateRes
 n_T_R4OverlapPoints --> n_T_R4RateRes
 n_T_R4EtaBlock --> n_T_R4RateRes
 n_T_R4NoSeam --> n_T_R4RateRes
 n_H_E1 --> n_T_R4RateRes
 n_D_R4 --> n_T_R4RateRes
 n_D_R4 --> n_T_R4Remap
 n_D_R4 --> n_T_R4Rest
 n_D_R4 --> n_T_R4Step
 n_D_R4 --> n_T_R4ThinSlice
 n_D_iiM --> n_T_RestA
 n_D_iiM --> n_T_RestB
 n_T_RestA --> n_T_RestPressure
 n_D_iiM --> n_T_RestPressure
 n_T_P --> n_T_S842
 n_C_NuGap --> n_T_S842
 n_H_E1 --> n_T_S842
 n_T_SeamIdentity --> n_T_SeamCounter
 n_T_T4 --> n_T_SeamIdentity
 n_T_SeamIdentity --> n_T_SeamUpper
 n_H_E1 --> n_T_SeamUpper
 n_P_W --> n_T_T1
 n_C_Sparts --> n_T_T1
 n_H_E1 --> n_T_T1
 n_C_Rspace --> n_T_T2
 n_H_E1 --> n_T_T2
 n_D_iiM --> n_T_T3
 n_T_T3 --> n_T_T4
 n_T_D --> n_T_T4
 n_T_Theta --> n_T_T4
 n_H_E1 --> n_T_T4
 n_T_T3 --> n_T_T5
 n_T_D --> n_T_T5
 n_T_Theta --> n_T_T5
 n_P_E --> n_T_T5
 n_H_E1 --> n_T_T5
 n_T_T3 --> n_T_T6
 n_T_D --> n_T_T6
 n_T_Theta --> n_T_T6
 n_C_Sparts --> n_T_T6
 n_H_E1 --> n_T_T6
 n_T_187A --> n_T_T7
 n_T_187Ap --> n_T_T7
 n_P_W --> n_T_T7
 n_H_E1 --> n_T_T7
 n_D_iiM --> n_T_Theta
 n_T_D --> n_T_VirialID
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## CCD の基本の式から

```mermaid
flowchart LR
 n_C_A4b["C.A4b<br/>(A4b) 界面から離れた所の移流と粘性の残り"]
 n_C_Jinf["C.Jinf<br/>補題 J∞（Θ の隙間の最大の和。Σh^{-1}‖j_n‖∞≤C は定理 P のほかの仮定から出る）"]
 n_C_Kstab["C.Kstab<br/>補題 K（K* の L² の安定と、曲線の空間の逆の不等式。h → 0 の文）"]
 n_C_KstarD["C.KstarD<br/>補題 K の右辺に足し物が在る形（設計の枝の補題 A の d の行。C.lemmaA とは別の物）"]
 n_C_LemmaN["C.LemmaN<br/>補題 N（比べる相手の節点の速度 K*_X̂v の ∂_s の有界と時間の替わり。h → 0 の文）"]
 n_C_LemmaNp["C.LemmaNp<br/>補題 N⁺（節点の速度の法線の成分の、微分 2 つ。h → 0 の文）"]
 n_C_LemmaNpThree["C.LemmaNpThree<br/>補題 N⁺ の (N⁺3)（節点の速度と、点ごとの相手の差の ∂_s が L² で h^{7/2}。h → 0 の文）"]:::one
 n_C_LipDD["C.LipDD<br/>補題 Δ（K* の答えの、曲線の誤差による分の、続く 2 本の曲線の間の差。h → 0 の文）と、η の分けの表"]
 n_C_LipG["C.LipG<br/>補題 L・系 L′（1 歩の隙間の主の項は曲線に H¹ で Lipschitz。h → 0 の文）"]
 n_C_NuDecay["C.NuDecay<br/>命題 ν2（(β₂) の下で、曲線の誤差の 2 階の微分の時間の和は h^{p−1/2} 以下。表面張力と粘性の釣り合い）"]
 n_C_NuGap["C.NuGap<br/>補題 ν1（隙間の中の曲線の誤差の分の微分は、曲線の誤差の 2 階の微分と H¹ で抑わる。h → 0 の文）"]
 n_C_Rspace["C.Rspace<br/>(R) 続く 4 つの配置に共通の空間"]
 n_C_Sparts["C.Sparts<br/>186 の (S1)〜(S6)（安定・替わり・整合・Θ の分。(S4) は使わない）"]
 n_D_P5["D.P5<br/>CCD の内部の 2 行"]
 n_D_R4["D.R4<br/>第 21 版の作り（道 4′・再写像の分割なし・重なりの点。作りの紙の候補で採用ではない。(M3) は未判定。c_P・Z_m・M_C・M_T・相の札・粘性・P⁺ の空間・τ は今の方式のまま）"]
 n_D_iiM["D.iiM<br/>方式の定義：1 歩 (ii-M)（速度の空間・K*・5 段）"]
 n_P_A2["P.A2<br/>命題 A″（密度か粘性が違う。(E2) なしで、段の値の時間の 2 乗平均と、各時刻の界面のずれの H^{−1/2} が C(h⁴ + m_s^{−1}h^{3.5})。標本の間を含む Σ_n‖j_n‖ ≤ Ch⁴ を足せば Ch⁴）"]
 n_P_E["P.E<br/>命題 E（射影の数値散逸の時間の和は τ³ で消える）"]
 n_P_W["P.W<br/>命題 W（時間で積んだ弱形式の残りと ‖∇·u_h‖_{H^{−1}} が消える）"]
 n_T_187A["T.187A<br/>定理 A（密度も粘性も同じ。各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次）"]
 n_T_187Ap["T.187Ap<br/>定理 A′（密度か粘性が違う。(E2) で、各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次）"]
 n_T_187Ap35["T.187Ap35<br/>定理 A′ の (E2) を置かない列（密度か粘性が違う。各時刻 3.5 次）"]
 n_T_187B["T.187B<br/>定理 B（本線の外。密度も粘性も同じ。主の誤差を抜いた残りは 4 次まで。4.5 次は言わない：hyps の b1〜b5・b7〜b10 は、言えていない 4.5 次の条件の並び）"]:::one
 n_T_D["T.D<br/>定理 D（1 歩の質量・全運動量・エネルギー）"]
 n_T_Floor["T.Floor<br/>毎歩同じ残差が保つ寄生流は拘束つき最小問題の解で大きさは残差÷τ（今の方式、条件つき）"]
 n_T_ForceDual["T.ForceDual<br/>CREST の力の誤差は離散の発散 0 の双対で h^{3.5}（今の方式、条件つき）"]
 n_T_InfSupMixed["T.InfSupMixed<br/>結びの空間の混合の問題（圧力 2 つ＋M_C・M_T）の下界 β は h・切れ方・密度比・粘性比に依らず在り、余りは (1,1,−1,0) の 1 次元。積率 0 の試しに限っても圧力の側は同じ（今の方式、条件つき）"]
 n_T_K["T.K<br/>定理 K（今の空間の離散 Korn）"]
 n_T_L842["T.L842<br/>定理 L（局所の収支の整合。付け替えを除いた欠けの T までの和の 2 乗平均。今の仮定で言える次数。主：(E2) の下で全部の箱と動く帯は h³ 以下、動かない帯は h^{2.5}、最大の箱は h²。系：(E2) が無くても全部の箱と動く帯は h^{2.5} 以下、動かない帯は h²、最大の箱は h^{1.5}。右辺に残る丸めの項を除けば、動かない帯は h³・h^{2.5}、最大の箱は h^{2.5}・h²。主張の主 3.5 次・系 3 次には、証明の無い条件が 1 つ要る〔(β₂)〕。ほかに、3.5 次（系 3 次）で消えると読むには Σ_nΩ_n ≤ Ch^{p+1/2}〔丸めの床が在るので格子の幅の範囲つき。証明は無い〕が要る：T.L842b。条件つき）"]
 n_T_L842b["T.L842b<br/>定理 L の主張の次数（証明の無い条件 (β₂) の下。右辺に残る丸めの項 h^{−1}Σ_nΩ_n などを除いた数。ほかに、3.5 次（系 3 次）で消えると読むには Σ_nΩ_n ≤ Ch^{p+1/2}〔丸めの床が在るので格子の幅の範囲つき。証明は無い〕が要る。主：(E2) の下で全部の箱は h^{3.5}、帯の箱は界面が動く問題で h^{3.5}・動かない時 h³、最大の箱は h^{2.5}。系：全部の箱は h³、帯は h³・h^{2.5}、最大は h²。条件つき）"]
 n_T_MixedEq["T.MixedEq<br/>今の方式の段は、相ごとの圧力と界面の応力を乗数に持つ混合の問題と解を替えずに同値で、乗数は在り余りは圧力の定数の 1 次元（今の方式、条件つき。終わりの射影が同じ形である事は D11 1 人：x5）"]
 n_T_MultConv["T.MultConv<br/>密度か粘性が違う時、段と終わりの乗数の和は厳密の圧力と界面の応力へ、圧力の L²・応力の H^{-1/2} の時間の 2 乗平均で h^{3−δ}。段の乗数だけでは決まったずれ 2τπ̂（h²）が残る（今の方式、条件つき。M_C・M_T の近似の次数と面積の直しの行は見ていない）"]
 n_T_NoPersist["T.NoPersist<br/>CREST で時間で繰り返す解は段の速度 y_m が一様（今の方式）"]
 n_T_NoPersistYn["T.NoPersistYn<br/>界面が止まった（並進でない）時間で繰り返す解は y_n も 0（表が替わらない時。今の方式、条件つき）"]
 n_T_P["T.P<br/>定理 P（反復・丸めの残差つき。各時刻の最大の 𝓔 と段の勾配の時間の 2 乗平均）"]
 n_T_Parasitic["T.Parasitic<br/>不等間隔の円の標本から始めた寄生流は C√γh⁶（今の方式、条件つき）"]
 n_T_R4C2["T.R4C2<br/>塊から小片への延長の定数 C₂ は h と切れ方に一様（有界だけ。値は出ない）"]
 n_T_R4Cons["T.R4Cons<br/>道 4′ の段でエネルギー・全運動量・面積・q の等式が成る（λ・δ′・弁なし。紙の候補）"]
 n_T_R4CountOnce["T.R4CountOnce<br/>道 4′ で圧力と表面張力を二重に数えない：弧の共通の応力を T̂n と書くと T_Ln＝T̂n＋w_L G・T_Hn＝T̂n−w_H G で、相の小片の収支は「片側の値・源なし」か「共通の値・弧の源 f_C」のどちらか 1 つ（混ぜると w_α G が 2 回入る）。段と終わりの式の和では γ の項は 1 つ（和の式は D4・C の 2 人、弧の読みは D4・D6 の 2 人）"]
 n_T_R4Energy["T.R4Energy<br/>M4 1 歩で E_{n+1}＝E_n−τa(y_m,y_m)−𝒟・𝒟≥0（全運動量も厳密）"]
 n_T_R4EnergyParts["T.R4EnergyParts<br/>M4 の内訳 2𝒟＝‖(1−P₀)z‖²_n＋(‖P₀z‖²_n−‖RP₀z‖²_{n+1})＋‖(1−P⁺)RP₀z‖²_{n+1}"]
 n_T_R4EtaBlock["T.R4EtaBlock<br/>塊の多項式 q_a を点の旧い位置 η の多項式に取れば (b) は写像 Φ の形に依らず成り塊が欠けない"]
 n_T_R4GateRows["T.R4GateRows<br/>道 4′ の歩ごとの門の形で、段の質量の行列・Gram の下からの一様は G3（塊ごとの一般固有値の定め）の量から出て、#2 の行の因子は G13（切れたセルでは多項式をセルの全体で読む）の量で抑えられ、本当の誤差の sup を別に使わない（切れた K の sup には延長の定数 C₂ が残る。紙の候補・条件つき）"]
 n_T_R4K1["T.R4K1<br/>K1 質量はセル×相ごとの共有の面の流束で厳密に収支する（重なりの点）"]
 n_T_R4K2["T.R4K2<br/>K2 運動量の収支が共有の面の流束の等式で余りなしに成る（射影の流束は P₀ の 1 組・Λ_p（則の外れは q の道に含む））"]
 n_T_R4K2End["T.R4K2End<br/>終わりの射影 P⁺ が替えるセル×相の小片 K の運動量は、弧の項つきで面の流束の和に等しい：−Σ_{ξ∈K}ω n(ξ)＝τ∮_{∂K}T′ν（T′＝−P̂′I＋Σ_a H′_a。格子の面でも弧でも値は 1 つで、セルで足すと弧の項は消える）"]
 n_T_R4K3["T.R4K3<br/>K3 一様な流れでは射影・継ぎ目の流束が 0 で運びは U·F^m_e（運びと質量が同じ q・Λ_p。M_e は検査だけ）"]
 n_T_R4K4["T.R4K4<br/>K4 P₀z を面の近くで読んでよければ流束の読む幅は固定（塊 3 段分と基底の台と 1 回の動き）"]
 n_T_R4K5["T.R4K5<br/>K5 射影の流束の流出を引いて読めば応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} ℓ（𝓔 が q 次を仮定に置く）"]
 n_T_R4K5Hei["T.R4K5Hei<br/>再写像を丙 R̂＝S₀Ŝ_mR₀ に替えた形でも、K5 の射影の流出を引いた応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} L_f（条件つき）"]
 n_T_R4K5R0["T.R4K5R0<br/>再写像を甲 R₀・乙 S₀R₀ に替えた形でも、K5 の射影の流出を引いた応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} L_f（条件つき）"]
 n_T_R4LineC["T.R4LineC<br/>h≤h₀ で、q4 が成り直前の歩と今の歩の誤差の限りが在る歩では、その歩の線 (c) Σθ_K≤1/8・Σθ⁰_K≤1/8 が成る"]
 n_T_R4M3Cond["T.R4M3Cond<br/>(M3) の条件つきの 1 本（読み。(M3) は未判定で、採用でも成立でもない）：道 4′ の甲 R₀・乙 S₀R₀・丙 R̂ の列で、条件 あ1〜あ5・い1〜い5・(う) は下の仮定の一覧の下で 1 行ずつ引け（あ5 は作りの句のみ。い4 の 𝒢_n≤0 は甲・乙で失う）、見た 13 組の中に両方を満たす作りが無い組は見つからない"]
 n_T_R4MassQuad["T.R4MassQuad<br/>中点則の写像では弧・小片・重なりの面積と質量の流束が閉じた式で出て収支は丸めで成る"]
 n_T_R4NoSeam["T.R4NoSeam<br/>歩の終わりのノルムと次の歩の始めのノルムは同じ数で継ぎ目の外れ ε_n は 0"]
 n_T_R4Order["T.R4Order<br/>道 4′ の段の解と継ぎ目は時刻 n の仮定だけで決まり帰納の順は循環しない（順の 1〜5。紙の候補）"]
 n_T_R4OverlapPoints["T.R4OverlapPoints<br/>新しい点を重なりの点の全部に取れば新しい側の係数は 0 で固定幅の再写像の縮小が通る（(b) は旧い小片だけ）"]
 n_T_R4PointsQ["T.R4PointsQ<br/>点の集まりを重なりの点に替えても (Q)(i)(iii) は今と同じ冪以上で成り段と終わりの質量の行列の整合と結びの Gram の一様が成る"]
 n_T_R4Rate["T.R4Rate<br/>第 21 版（分割なし・重なりの点）の次数（紙の候補・条件つき・残差 0）。(H1)〜(H5) の下で定数 C₁ と h₀>0 が在り、h≤h₀・Nτ≤T なら、各歩で T.R4Step の球の中の段の解を取った数値解は max_{n≤N}𝓔_n＋(Σ_{n<N}τ‖∇e_m‖²)^{1/2}≤C₁h^q（q は密度も粘性も同じか (E2) の下で 4、どちらかが違い (E2) が無い時 3.5。時間は 2 次：τ≍h² なので h⁴＋τ² と同じ。𝓔 は 187 の 1 節、速度のノルムはその時刻の点 Q_n の和）。使う格子では h≤h₀ を確かめる手が無い（使う格子に当たるとは言えない）"]
 n_T_R4RateRes["T.R4RateRes<br/>第 21 版の次数（残差つき。条件つき・紙の候補。残差 0 の文 T.R4Rate とは別の文）。(H1)〜(H6)（(H1) の「残差 0」を外す）の下で定数 C と h₀>0 が在り、h≤h₀・Nτ≤T で、歩 0〜N−1 の全部と始めの状態で門「枝の余裕」が通り q4 が成り、線 (S1)〜(S6) が成るなら、各歩で Φ(S̃_n;T̃_n,θ̃) が T.R4Step の球の中にただ 1 つ定まり、max_{n≤N}𝓔(S̃_n)＋(Σ_{n<N}τ‖∇e♮_m‖²)^{1/2}≤C(h^q＋R)（q は密度も粘性も同じか (E2) の下で 4、どちらかが違い (E2) が無い時 3.5。𝓔(S̃_n) は計算された状態の誤差（Q̃_n の点の和、c̃_n）、左辺の散逸は厳密な 1 歩の段の物）。使う格子では h≤h₀ を確かめる手が無い（使う格子に当たるとは言えない）"]
 n_T_R4Remap["T.R4Remap<br/>固定幅の再写像 R の縮小（代数。‖Rv‖≤‖v‖・一様な場・相ごとの全運動量）"]
 n_T_R4Rest["T.R4Rest<br/>道 4′ の静止の平衡：y_n＝V（一様。0 を含む）で各滴が離散の停留点（∇L_Q＝p_i∇A_i。等間隔の円はこれ）なら y_{n+1}＝V・c_{n+1}＝c_n＋τV が 1 歩の厳密な解（全部の歩で。滴ごとの p_i が違ってもよい）。V＝0・滴 1 つで τ≤c₁h((ρ_L+ρ_H)R/γ)^{1/2} ならほかの解は無い"]
 n_T_R4Step["T.R4Step<br/>道 4′ の段の解は予測の曲線のまわりの球（H¹・半径 h²）の中にただ 1 つ（紙の候補）"]
 n_T_R4ThinSlice["T.R4ThinSlice<br/>新しい片の逆像で (c′) の Σg_n≤C_g に足りる条件は、厚い片は片ごとの定数（はさみ：面積の差が小さい多項式の片の定数の 2 倍）、薄い片は面積の小ささ×絶対の外れで受けて、C₀h²≤c と C₂′(h⁵+h²|e_m|_∞)≤c（条件つき）"]
 n_T_Rapprox["T.Rapprox<br/>定理 R（拘束つきの近似。2 相の右逆）"]
 n_T_RestA["T.RestA<br/>静止・一様な並進は全部の歩で厳密な解（今の方式、条件つき）"]
 n_T_RestB["T.RestB<br/>その静止の歩は面積の式の小さい根で一意（今の方式、条件つき）"]
 n_T_RestPressure["T.RestPressure<br/>厳密な静止でも後処理の圧力の誤差は定数 1 つを除いて H^{4.5}・点の跳びは H⁴（今の方式、条件つき）"]
 n_T_S842["T.S842<br/>全運動量の欠け S（停止の線 τh⁴ の版。主：(E2) の下で S ≤ Ch⁴。系：S ≤ Ch^{3.5}。条件つき）"]
 n_T_SeamCounter["T.SeamCounter<br/>LT-9 今の継ぎ目では h^{-2} の先に一様な 4 次が無い反例 σ=c²h⁶K（条件付き）"]
 n_T_SeamIdentity["T.SeamIdentity<br/>LT-1 継ぎ目の全運動量の欠けの等式と「速度か形」の下からの評価（今の方式）"]
 n_T_SeamUpper["T.SeamUpper<br/>LT-10 今の継ぎ目の欠けの上界 σ≤Ch⁶（大きさ。条件付き）"]
 n_T_T1["T.T1<br/>T1 物理的整合性"]
 n_T_T2["T.T2<br/>T2 CCD の近似"]
 n_T_T3["T.T3<br/>T3 段の解の存在・一意と写像"]
 n_T_T4["T.T4<br/>T4 保存（相の質量・全運動量・非圧縮）"]
 n_T_T5["T.T5<br/>T5 エネルギー"]
 n_T_T6["T.T6<br/>T6 安定・頑健（長い時間の一部は 1 人）"]:::one
 n_T_T7["T.T7<br/>T7 収束（元の方程式へ）"]
 n_T_Theta["T.Theta<br/>Θ の存在（面積を保って像の曲線を重ねる写像）"]
 n_T_VirialID["T.VirialID<br/>½‖y_n‖²+Στa+ΣD_num＝½‖y₀‖²+2A(P(c₀)−P(c_n))（今の方式）"]
 n_D_P5 --> n_C_A4b
 n_C_LipG --> n_C_Jinf
 n_D_iiM --> n_C_Kstab
 n_C_Kstab --> n_C_KstarD
 n_C_Kstab --> n_C_LemmaN
 n_C_KstarD --> n_C_LemmaN
 n_C_LemmaN --> n_C_LemmaNp
 n_C_Kstab --> n_C_LemmaNp
 n_C_LemmaNp --> n_C_LemmaNpThree
 n_C_LipG --> n_C_LipDD
 n_C_LemmaN --> n_C_LipDD
 n_C_Kstab --> n_C_LipG
 n_C_KstarD --> n_C_LipG
 n_T_P --> n_C_NuDecay
 n_C_NuGap --> n_C_NuDecay
 n_C_Kstab --> n_C_NuDecay
 n_C_LemmaN --> n_C_NuDecay
 n_C_LipG --> n_C_NuGap
 n_C_LemmaN --> n_C_NuGap
 n_T_Rapprox --> n_C_Rspace
 n_D_P5 --> n_C_Rspace
 n_C_LemmaN --> n_C_Sparts
 n_D_iiM --> n_C_Sparts
 n_D_iiM --> n_D_R4
 n_D_P5 --> n_D_iiM
 n_T_187Ap35 --> n_P_A2
 n_T_P --> n_P_E
 n_T_P --> n_P_W
 n_C_Rspace --> n_T_187A
 n_C_A4b --> n_T_187A
 n_C_Sparts --> n_T_187A
 n_T_K --> n_T_187A
 n_C_LipG --> n_T_187A
 n_C_LemmaN --> n_T_187A
 n_C_LemmaNp --> n_T_187A
 n_C_LipDD --> n_T_187A
 n_T_Theta --> n_T_187A
 n_T_T3 --> n_T_187A
 n_C_Rspace --> n_T_187Ap
 n_C_A4b --> n_T_187Ap
 n_C_Sparts --> n_T_187Ap
 n_T_K --> n_T_187Ap
 n_C_LipG --> n_T_187Ap
 n_C_LemmaN --> n_T_187Ap
 n_C_LemmaNp --> n_T_187Ap
 n_C_LipDD --> n_T_187Ap
 n_T_Theta --> n_T_187Ap
 n_T_T3 --> n_T_187Ap
 n_T_Rapprox --> n_T_187Ap
 n_C_Rspace --> n_T_187Ap35
 n_C_A4b --> n_T_187Ap35
 n_C_Sparts --> n_T_187Ap35
 n_T_K --> n_T_187Ap35
 n_C_LipG --> n_T_187Ap35
 n_C_LemmaN --> n_T_187Ap35
 n_C_LemmaNp --> n_T_187Ap35
 n_C_LipDD --> n_T_187Ap35
 n_T_Theta --> n_T_187Ap35
 n_T_T3 --> n_T_187Ap35
 n_T_Rapprox --> n_T_187Ap35
 n_C_Rspace --> n_T_187B
 n_C_A4b --> n_T_187B
 n_C_Sparts --> n_T_187B
 n_T_K --> n_T_187B
 n_C_LipG --> n_T_187B
 n_C_LemmaN --> n_T_187B
 n_C_LemmaNp --> n_T_187B
 n_C_LipDD --> n_T_187B
 n_C_LemmaNpThree --> n_T_187B
 n_T_Theta --> n_T_187B
 n_T_T3 --> n_T_187B
 n_D_iiM --> n_T_D
 n_D_iiM --> n_T_Floor
 n_T_187A --> n_T_ForceDual
 n_T_187Ap --> n_T_ForceDual
 n_T_Rapprox --> n_T_ForceDual
 n_T_MixedEq --> n_T_InfSupMixed
 n_T_Rapprox --> n_T_InfSupMixed
 n_D_iiM --> n_T_InfSupMixed
 n_D_iiM --> n_T_K
 n_T_P --> n_T_L842
 n_C_NuGap --> n_T_L842
 n_T_L842 --> n_T_L842b
 n_C_NuDecay --> n_T_L842b
 n_T_P --> n_T_L842b
 n_T_Rapprox --> n_T_MixedEq
 n_D_iiM --> n_T_MixedEq
 n_T_InfSupMixed --> n_T_MultConv
 n_T_187Ap --> n_T_MultConv
 n_D_iiM --> n_T_MultConv
 n_T_D --> n_T_NoPersist
 n_D_iiM --> n_T_NoPersistYn
 n_C_Rspace --> n_T_P
 n_C_A4b --> n_T_P
 n_C_Sparts --> n_T_P
 n_T_K --> n_T_P
 n_C_LipG --> n_T_P
 n_C_LemmaN --> n_T_P
 n_C_LemmaNp --> n_T_P
 n_C_LipDD --> n_T_P
 n_C_Jinf --> n_T_P
 n_T_Theta --> n_T_P
 n_T_T3 --> n_T_P
 n_T_Rapprox --> n_T_P
 n_D_iiM --> n_T_Parasitic
 n_D_R4 --> n_T_R4C2
 n_D_R4 --> n_T_R4Cons
 n_D_R4 --> n_T_R4CountOnce
 n_T_R4Cons --> n_T_R4Energy
 n_T_R4Remap --> n_T_R4Energy
 n_D_R4 --> n_T_R4Energy
 n_T_R4Energy --> n_T_R4EnergyParts
 n_D_R4 --> n_T_R4EnergyParts
 n_D_R4 --> n_T_R4EtaBlock
 n_T_R4C2 --> n_T_R4GateRows
 n_D_R4 --> n_T_R4GateRows
 n_D_R4 --> n_T_R4K1
 n_D_R4 --> n_T_R4K2
 n_D_R4 --> n_T_R4K2End
 n_T_R4K2 --> n_T_R4K2End
 n_T_R4K1 --> n_T_R4K3
 n_T_R4K2 --> n_T_R4K3
 n_D_R4 --> n_T_R4K3
 n_T_R4K2 --> n_T_R4K4
 n_D_R4 --> n_T_R4K4
 n_T_R4K2 --> n_T_R4K5
 n_T_R4PointsQ --> n_T_R4K5
 n_D_R4 --> n_T_R4K5
 n_T_R4K5 --> n_T_R4K5Hei
 n_D_R4 --> n_T_R4K5Hei
 n_T_R4K5 --> n_T_R4K5R0
 n_D_R4 --> n_T_R4K5R0
 n_T_R4C2 --> n_T_R4LineC
 n_T_R4PointsQ --> n_T_R4LineC
 n_D_R4 --> n_T_R4LineC
 n_T_R4K4 --> n_T_R4M3Cond
 n_T_R4K1 --> n_T_R4M3Cond
 n_T_R4K2 --> n_T_R4M3Cond
 n_T_R4K3 --> n_T_R4M3Cond
 n_T_R4K5 --> n_T_R4M3Cond
 n_T_R4K5R0 --> n_T_R4M3Cond
 n_T_R4K5Hei --> n_T_R4M3Cond
 n_T_R4Cons --> n_T_R4M3Cond
 n_T_R4CountOnce --> n_T_R4M3Cond
 n_T_R4Rest --> n_T_R4M3Cond
 n_T_R4K2End --> n_T_R4M3Cond
 n_T_R4Energy --> n_T_R4M3Cond
 n_T_R4EnergyParts --> n_T_R4M3Cond
 n_D_R4 --> n_T_R4M3Cond
 n_D_R4 --> n_T_R4MassQuad
 n_D_R4 --> n_T_R4NoSeam
 n_T_R4Step --> n_T_R4Order
 n_T_R4PointsQ --> n_T_R4Order
 n_D_R4 --> n_T_R4Order
 n_T_R4Remap --> n_T_R4OverlapPoints
 n_D_R4 --> n_T_R4OverlapPoints
 n_D_R4 --> n_T_R4PointsQ
 n_T_R4Step --> n_T_R4Rate
 n_T_R4Order --> n_T_R4Rate
 n_T_R4Remap --> n_T_R4Rate
 n_T_R4LineC --> n_T_R4Rate
 n_T_R4PointsQ --> n_T_R4Rate
 n_T_R4OverlapPoints --> n_T_R4Rate
 n_T_R4EtaBlock --> n_T_R4Rate
 n_T_R4NoSeam --> n_T_R4Rate
 n_D_R4 --> n_T_R4Rate
 n_T_R4Step --> n_T_R4RateRes
 n_T_R4Order --> n_T_R4RateRes
 n_T_R4Remap --> n_T_R4RateRes
 n_T_R4LineC --> n_T_R4RateRes
 n_T_R4PointsQ --> n_T_R4RateRes
 n_T_R4OverlapPoints --> n_T_R4RateRes
 n_T_R4EtaBlock --> n_T_R4RateRes
 n_T_R4NoSeam --> n_T_R4RateRes
 n_D_R4 --> n_T_R4RateRes
 n_D_R4 --> n_T_R4Remap
 n_D_R4 --> n_T_R4Rest
 n_D_R4 --> n_T_R4Step
 n_D_R4 --> n_T_R4ThinSlice
 n_D_P5 --> n_T_Rapprox
 n_D_iiM --> n_T_RestA
 n_D_iiM --> n_T_RestB
 n_T_RestA --> n_T_RestPressure
 n_D_iiM --> n_T_RestPressure
 n_T_P --> n_T_S842
 n_C_NuGap --> n_T_S842
 n_T_SeamIdentity --> n_T_SeamCounter
 n_T_T4 --> n_T_SeamIdentity
 n_T_SeamIdentity --> n_T_SeamUpper
 n_P_W --> n_T_T1
 n_C_Sparts --> n_T_T1
 n_T_Rapprox --> n_T_T2
 n_C_Rspace --> n_T_T2
 n_C_A4b --> n_T_T2
 n_D_P5 --> n_T_T2
 n_D_iiM --> n_T_T3
 n_T_T3 --> n_T_T4
 n_T_D --> n_T_T4
 n_T_Theta --> n_T_T4
 n_T_T3 --> n_T_T5
 n_T_D --> n_T_T5
 n_T_Theta --> n_T_T5
 n_P_E --> n_T_T5
 n_T_T3 --> n_T_T6
 n_T_D --> n_T_T6
 n_T_Theta --> n_T_T6
 n_C_Sparts --> n_T_T6
 n_T_187A --> n_T_T7
 n_T_187Ap --> n_T_T7
 n_P_W --> n_T_T7
 n_D_iiM --> n_T_Theta
 n_T_D --> n_T_VirialID
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## 最終の定理から逆向き

```mermaid
flowchart LR
 n_C_A4b["C.A4b<br/>(A4b) 界面から離れた所の移流と粘性の残り"]
 n_C_Gamma["C.Gamma<br/>補題 Γ（γ>0 と法線の応力の条件から、界面は L²(0,T;H^{6.5+δ})∩C([0,T];H^{6+δ})）"]
 n_C_GridRows["C.GridRows<br/>187 の 5 節の「升目から足したほかの行」（5 行）"]
 n_C_Jinf["C.Jinf<br/>補題 J∞（Θ の隙間の最大の和。Σh^{-1}‖j_n‖∞≤C は定理 P のほかの仮定から出る）"]
 n_C_Kc["C.Kc<br/>187 の 5 節の補題 (K-c)（すべりの項の離散の部分積分）"]
 n_C_Kstab["C.Kstab<br/>補題 K（K* の L² の安定と、曲線の空間の逆の不等式。h → 0 の文）"]
 n_C_KstarD["C.KstarD<br/>補題 K の右辺に足し物が在る形（設計の枝の補題 A の d の行。C.lemmaA とは別の物）"]
 n_C_LemmaN["C.LemmaN<br/>補題 N（比べる相手の節点の速度 K*_X̂v の ∂_s の有界と時間の替わり。h → 0 の文）"]
 n_C_LemmaNp["C.LemmaNp<br/>補題 N⁺（節点の速度の法線の成分の、微分 2 つ。h → 0 の文）"]
 n_C_LemmaNpThree["C.LemmaNpThree<br/>補題 N⁺ の (N⁺3)（節点の速度と、点ごとの相手の差の ∂_s が L² で h^{7/2}。h → 0 の文）"]:::one
 n_C_LipDD["C.LipDD<br/>補題 Δ（K* の答えの、曲線の誤差による分の、続く 2 本の曲線の間の差。h → 0 の文）と、η の分けの表"]
 n_C_LipG["C.LipG<br/>補題 L・系 L′（1 歩の隙間の主の項は曲線に H¹ で Lipschitz。h → 0 の文）"]
 n_C_Nnum["C.Nnum<br/>(N) の帯で q<1 になる数"]
 n_C_OmegaGap["C.OmegaGap<br/>補題 ω（像の曲線の標本の反復の残り ω_n^Γ は、Θ を通って C‖ω_n^Γ‖_{L²(Γ)} で入る。h → 0 の文）"]
 n_C_R45["C.R45<br/>45° の線の跡の行の下限（保証つきの計算）"]
 n_C_RegA["C.RegA<br/>(E1) の階が 5.5 強で足りるという数え（定理 A の分。(Q) は除く）"]
 n_C_RegB["C.RegB<br/>同じ数え（定理 A′ の粘性が違う所の行と、定理 B の全部の行）"]
 n_C_Rspace["C.Rspace<br/>(R) 続く 4 つの配置に共通の空間"]
 n_C_SlipRow["C.SlipRow<br/>187 の 5 節の補題（予測の曲線のずれ × 節点のすべり。η のうち、速度の誤差の分 η^e の行）"]
 n_C_Sparts["C.Sparts<br/>186 の (S1)〜(S6)（安定・替わり・整合・Θ の分。(S4) は使わない）"]
 n_C_W1["C.W1<br/>(W1) 重みつきの超近似（結びと M_C・M_T を保つ局所の準補間）"]
 n_C_W2["C.W2<br/>(W2) 密度の跳ぶ楕円型の問題の重みつきの正則"]
 n_C_lemmaA["C.lemmaA<br/>補題 A（射影の重みつきの安定）"]
 n_D_P1["D.P1<br/>相ごとの運動量の式"]
 n_D_P2["D.P2<br/>質量の式と非圧縮"]
 n_D_P3["D.P3<br/>界面の運動学の条件"]
 n_D_P4["D.P4<br/>界面の力の釣合い"]
 n_D_P5["D.P5<br/>CCD の内部の 2 行"]
 n_D_W["D.W<br/>弱形式 (W)"]
 n_D_iiM["D.iiM<br/>方式の定義：1 歩 (ii-M)（速度の空間・K*・5 段）"]
 n_H_E1["H.E1<br/>(E1) 相ごとに滑らかな厳密解・可縮な界面 1 本・周期の一様格子・γ>0（体積力と法線の荷重は空間の階つきで時間に連続：ユーザーが採った。#145 8103170482）"]:::hyp
 n_H_E1p["H.E1p<br/>(E1′) 4 方向の接点で接触は 3 次まで"]:::hyp
 n_H_E2["H.E2<br/>(E2) 厳密な界面が格子の角を通る回数の条件"]:::hyp
 n_H_E2p["H.E2p<br/>(E2)⁺ 段の表に在って始めにも終わりにも無い結びが在る歩の数が C/h 以下（定理の仮定ではない。定理 B の、言えていない 4.5 次の条件の並びの①）"]:::hyp
 n_H_N["H.N<br/>(N) 厳密な界面の周の条件"]:::hyp
 n_H_Qmass["H.Qmass<br/>(Q) 質量の点の和が、結びの空間の上でセルごとに L² と C(h+τ/h) まで同じ（2026-12-26 に書き出した。ユーザーが採った：#145 8103170482。当てる場は、新しい配置の結びを満たす離散の場だけ。台本で照らして確定：885_daihon2）"]:::hyp
 n_H_Qquad["H.Qquad<br/>(Q) 求積の残り（Θ の帯の幅 W が到達距離より小さい事を含む）"]:::hyp
 n_H_Qres["H.Qres<br/>(Q) 反復と丸めの残差 R≤Ch⁴（R は曲線の式の残差の接線の分の和と、像の曲線の標本の反復の残りの界面の上の大きさ〔標本の値の 2 乗平均〕の和を含む）"]:::hyp
 n_H_S["H.S<br/>(S) τ≍h²・始めの節点は等間隔・始めの誤差 h⁴"]:::hyp
 n_H_V["H.V<br/>(V) 密度も粘性も同じ、または (E2)"]:::hyp
 n_P_E["P.E<br/>命題 E（射影の数値散逸の時間の和は τ³ で消える）"]
 n_P_W["P.W<br/>命題 W（時間で積んだ弱形式の残りと ‖∇·u_h‖_{H^{−1}} が消える）"]
 n_P_WXi["P.WXi<br/>命題 WΞ（定理 B の (W, Ξ) の問題の解の階：先験的な限り・一意・存在。τ に一様）"]
 n_T_187A["T.187A<br/>定理 A（密度も粘性も同じ。各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次）"]
 n_T_187Ap["T.187Ap<br/>定理 A′（密度か粘性が違う。(E2) で、各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次）"]
 n_T_187B["T.187B<br/>定理 B（本線の外。密度も粘性も同じ。主の誤差を抜いた残りは 4 次まで。4.5 次は言わない：hyps の b1〜b5・b7〜b10 は、言えていない 4.5 次の条件の並び）"]:::one
 n_T_K["T.K<br/>定理 K（今の空間の離散 Korn）"]
 n_T_P["T.P<br/>定理 P（反復・丸めの残差つき。各時刻の最大の 𝓔 と段の勾配の時間の 2 乗平均）"]
 n_T_Rapprox["T.Rapprox<br/>定理 R（拘束つきの近似。2 相の右逆）"]
 n_T_T3["T.T3<br/>T3 段の解の存在・一意と写像"]
 n_T_Theta["T.Theta<br/>Θ の存在（面積を保って像の曲線を重ねる写像）"]
 n_D_P5 --> n_C_A4b
 n_H_E1 --> n_C_Gamma
 n_C_LipG --> n_C_Jinf
 n_H_E1 --> n_C_Jinf
 n_D_iiM --> n_C_Kstab
 n_C_Kstab --> n_C_KstarD
 n_C_Kstab --> n_C_LemmaN
 n_C_KstarD --> n_C_LemmaN
 n_C_LemmaN --> n_C_LemmaNp
 n_C_Kstab --> n_C_LemmaNp
 n_C_LemmaNp --> n_C_LemmaNpThree
 n_C_LipG --> n_C_LipDD
 n_C_LemmaN --> n_C_LipDD
 n_C_Kstab --> n_C_LipG
 n_C_KstarD --> n_C_LipG
 n_T_Rapprox --> n_C_Rspace
 n_C_Nnum --> n_C_Rspace
 n_C_R45 --> n_C_Rspace
 n_D_P5 --> n_C_Rspace
 n_H_E1 --> n_C_Rspace
 n_H_E1p --> n_C_Rspace
 n_H_N --> n_C_Rspace
 n_H_S --> n_C_Rspace
 n_C_LemmaN --> n_C_Sparts
 n_D_iiM --> n_C_Sparts
 n_C_W1 --> n_C_lemmaA
 n_C_W2 --> n_C_lemmaA
 n_H_N --> n_C_lemmaA
 n_H_E1 --> n_C_lemmaA
 n_D_P1 --> n_D_W
 n_D_P4 --> n_D_W
 n_D_W --> n_D_iiM
 n_D_P5 --> n_D_iiM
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
 n_H_Qmass --> n_P_E
 n_T_P --> n_P_W
 n_H_E1 --> n_P_W
 n_H_V --> n_P_W
 n_H_E1p --> n_P_W
 n_H_N --> n_P_W
 n_H_S --> n_P_W
 n_H_Qquad --> n_P_W
 n_H_Qmass --> n_P_W
 n_H_E1 --> n_P_WXi
 n_H_V --> n_P_WXi
 n_C_Gamma --> n_T_187A
 n_C_Rspace --> n_T_187A
 n_C_A4b --> n_T_187A
 n_C_Sparts --> n_T_187A
 n_C_SlipRow --> n_T_187A
 n_C_Kc --> n_T_187A
 n_C_GridRows --> n_T_187A
 n_T_K --> n_T_187A
 n_C_LipG --> n_T_187A
 n_C_LemmaN --> n_T_187A
 n_C_LemmaNp --> n_T_187A
 n_C_LipDD --> n_T_187A
 n_C_OmegaGap --> n_T_187A
 n_T_Theta --> n_T_187A
 n_T_T3 --> n_T_187A
 n_H_E1 --> n_T_187A
 n_H_V --> n_T_187A
 n_H_E1p --> n_T_187A
 n_H_N --> n_T_187A
 n_H_S --> n_T_187A
 n_H_Qquad --> n_T_187A
 n_H_Qmass --> n_T_187A
 n_H_Qres --> n_T_187A
 n_C_R45 --> n_T_187A
 n_C_Gamma --> n_T_187Ap
 n_C_Rspace --> n_T_187Ap
 n_C_A4b --> n_T_187Ap
 n_C_Sparts --> n_T_187Ap
 n_C_SlipRow --> n_T_187Ap
 n_C_Kc --> n_T_187Ap
 n_C_GridRows --> n_T_187Ap
 n_T_K --> n_T_187Ap
 n_C_LipG --> n_T_187Ap
 n_C_LemmaN --> n_T_187Ap
 n_C_LemmaNp --> n_T_187Ap
 n_C_LipDD --> n_T_187Ap
 n_C_OmegaGap --> n_T_187Ap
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
 n_H_Qmass --> n_T_187Ap
 n_H_Qres --> n_T_187Ap
 n_C_RegB --> n_T_187Ap
 n_C_R45 --> n_T_187Ap
 n_C_Gamma --> n_T_187B
 n_C_Rspace --> n_T_187B
 n_C_A4b --> n_T_187B
 n_C_Sparts --> n_T_187B
 n_C_SlipRow --> n_T_187B
 n_C_Kc --> n_T_187B
 n_C_GridRows --> n_T_187B
 n_T_K --> n_T_187B
 n_C_LipG --> n_T_187B
 n_C_LemmaN --> n_T_187B
 n_C_LemmaNp --> n_T_187B
 n_C_LipDD --> n_T_187B
 n_C_OmegaGap --> n_T_187B
 n_C_LemmaNpThree --> n_T_187B
 n_T_Theta --> n_T_187B
 n_T_T3 --> n_T_187B
 n_P_WXi --> n_T_187B
 n_H_E1 --> n_T_187B
 n_H_V --> n_T_187B
 n_H_E2 --> n_T_187B
 n_H_E2p --> n_T_187B
 n_H_E1p --> n_T_187B
 n_H_N --> n_T_187B
 n_H_S --> n_T_187B
 n_H_Qquad --> n_T_187B
 n_H_Qmass --> n_T_187B
 n_H_Qres --> n_T_187B
 n_C_RegB --> n_T_187B
 n_C_R45 --> n_T_187B
 n_D_iiM --> n_T_K
 n_C_Gamma --> n_T_P
 n_C_Rspace --> n_T_P
 n_C_A4b --> n_T_P
 n_C_Sparts --> n_T_P
 n_C_SlipRow --> n_T_P
 n_C_Kc --> n_T_P
 n_C_GridRows --> n_T_P
 n_T_K --> n_T_P
 n_C_LipG --> n_T_P
 n_C_LemmaN --> n_T_P
 n_C_LemmaNp --> n_T_P
 n_C_LipDD --> n_T_P
 n_C_OmegaGap --> n_T_P
 n_C_Jinf --> n_T_P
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
 n_H_Qmass --> n_T_P
 n_C_RegB --> n_T_P
 n_C_R45 --> n_T_P
 n_D_P5 --> n_T_Rapprox
 n_D_iiM --> n_T_T3
 n_D_iiM --> n_T_Theta
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## 未解決（未証明・1 人）の影響の範囲

```mermaid
flowchart LR
 n_C_KnotRes["C.KnotRes<br/>補題 Z（結びの外れ z。計算が持つ場の誤差は、結びを満たす補助の場 y − z の誤差と ChR の内で同じ。h → 0 の文）"]:::one
 n_C_LemmaNpThree["C.LemmaNpThree<br/>補題 N⁺ の (N⁺3)（節点の速度と、点ごとの相手の差の ∂_s が L² で h^{7/2}。h → 0 の文）"]:::one
 n_C_NuDecay["C.NuDecay<br/>命題 ν2（(β₂) の下で、曲線の誤差の 2 階の微分の時間の和は h^{p−1/2} 以下。表面張力と粘性の釣り合い）"]
 n_C_SampleTop["C.SampleTop<br/>補題 ω の (ω3)(ω4) と補題 ω′ の (ω4′)（Θ の後の隙間の分け。残差の分 j_n^ω と、残差が 0 でも在る標本の点の食い違いの分 j_n^頂。h → 0 の文）"]:::one
 n_C_StepMap["C.StepMap<br/>補題 U・系 U′（重ね直しの写し 1 回が全単射で、一番上の成分を除いて面積を保つ。標本の隙間の最大 A に M²A→0）と、系 U′ が引く (ω4) の「始め」（|c₀|≤Cβ。補題 U を使わない）。h → 0 の文"]:::one
 n_C_ThetaRes["C.ThetaRes<br/>補題 ω′（重ね直しの写しの中の残り ω_n^Θ は、Θ を通って C‖ω_n^Θ‖ で入る。h → 0 の文）"]:::one
 n_H_beta2["H.beta2<br/>(β₂) 続く 2 つの段の結びの表の両方に入る、L² で有界で、場に線形な写しが在る（局所の収支の主張の次数 3.5・3 だけが使う。(iv)〔表が同じ場所では 187 の 4.2 節の写しと同じ〕は主の 3.5 だけ。証明は無い。Issue"]:::open
 n_T_187B["T.187B<br/>定理 B（本線の外。密度も粘性も同じ。主の誤差を抜いた残りは 4 次まで。4.5 次は言わない：hyps の b1〜b5・b7〜b10 は、言えていない 4.5 次の条件の並び）"]:::one
 n_T_APosterioriEq["T.APosterioriEq<br/>密度も粘性も同じ時の条件つきの事後の不等式（187 に替わる物でない別の文の候補）：(H1)〜(H4) の持ち上げと滑らかな本当の解が在れば、相対エネルギー E は exp(∫A)·(E(0)+∫Res) で抑わる。(N0)・近さ・h の条件は入らない（全体は D2 1 人。行 4・5・6・8 だけ 2 人）"]:::one
 n_T_L842b["T.L842b<br/>定理 L の主張の次数（証明の無い条件 (β₂) の下。右辺に残る丸めの項 h^{−1}Σ_nΩ_n などを除いた数。ほかに、3.5 次（系 3 次）で消えると読むには Σ_nΩ_n ≤ Ch^{p+1/2}〔丸めの床が在るので格子の幅の範囲つき。証明は無い〕が要る。主：(E2) の下で全部の箱は h^{3.5}、帯の箱は界面が動く問題で h^{3.5}・動かない時 h³、最大の箱は h^{2.5}。系：全部の箱は h³、帯は h³・h^{2.5}、最大は h²。条件つき）"]
 n_T_M3MinimalPairs["T.M3MinimalPairs<br/>同じ定理 1 の (a)(c)（流束と全運動量の同値、両立しない極小の 2 つ組）"]:::one
 n_T_M3PressureUniform["T.M3PressureUniform<br/>定理 2 の (i) 場所に依らない規則では速度だけの固定幅の流束は作れない"]:::one
 n_T_RemapCrest["T.RemapCrest<br/>今の空間で緩めた固定幅の再写像が切れ方・密度比に一様（条件つき。補題は 2 人・ε の上界は 1 人）"]:::one
 n_T_RemapPairFlux["T.RemapPairFlux<br/>D7.L8u 受け渡しの組で書け X(U)=U·m なら流束は F(U)=U·F_m"]:::one
 n_T_StuckRecover["T.StuckRecover<br/>同じ歩の列で P_m y は中点法で進み y_m は正の時刻に回復する（D8-3 の回復の分）"]:::one
 n_T_T6["T.T6<br/>T6 安定・頑健（長い時間の一部は 1 人）"]:::one
 n_X_Reexam["X.Reexam<br/>見直し中の印を依る物へ届かせる（ΣD_num と密度の違う時の行。#685 8023675442）。2026-12-24 に、引く所を数え直して外した（どの項の needs にも無い）"]:::open
 n_H_beta2 --> n_C_NuDecay
 n_C_StepMap --> n_C_SampleTop
 n_C_ThetaRes --> n_C_SampleTop
 n_C_StepMap --> n_C_ThetaRes
 n_C_LemmaNpThree --> n_T_187B
 n_C_NuDecay --> n_T_L842b
 n_H_beta2 --> n_T_L842b
 classDef open fill:#f8d0d0,color:#000
 classDef one fill:#fff3c4,color:#000
 classDef hyp fill:#e0e0e0,color:#000
 classDef lean fill:#d5f0d5,color:#000
```

## 1 人・未証明の物に届く定理（落とさない一覧。仮定の下の数えを通る物も）

| 物 | 水準 | これに（間接も）依る定理 |
| --- | --- | --- |
| C.KnotRes 補題 Z（結びの外れ z。計算が持つ場の誤差は、結びを満たす補助の場 y − z の誤差と ChR の内で同じ。h → 0 の文） | paper1 | — |
| C.LemmaNpThree 補題 N⁺ の (N⁺3)（節点の速度と、点ごとの相手の差の ∂_s が L² で h^{7/2}。h → 0 の文） | paper1 | T.187B |
| C.SampleTop 補題 ω の (ω3)(ω4) と補題 ω′ の (ω4′)（Θ の後の隙間の分け。残差の分 j_n^ω と、残差が 0 でも在る標本の点の食い違いの分 j_n^頂。h → 0 の文） | paper1 | — |
| C.StepMap 補題 U・系 U′（重ね直しの写し 1 回が全単射で、一番上の成分を除いて面積を保つ。標本の隙間の最大 A に M²A→0）と、系 U′ が引く (ω4) の「始め」（|c₀|≤Cβ。補題 U を使わない）。h → 0 の文 | paper1 | C.SampleTop、C.ThetaRes |
| C.ThetaRes 補題 ω′（重ね直しの写しの中の残り ω_n^Θ は、Θ を通って C‖ω_n^Θ‖ で入る。h → 0 の文） | paper1 | C.SampleTop |
| H.beta2 (β₂) 続く 2 つの段の結びの表の両方に入る、L² で有界で、場に線形な写しが在る（局所の収支の主張の次数 3.5・3 だけが使う。(iv)〔表が同じ場所では 187 の 4.2 節の写しと同じ〕は主の 3.5 だけ。証明は無い。Issue | open | C.NuDecay、T.L842b |
| T.187B 定理 B（本線の外。密度も粘性も同じ。主の誤差を抜いた残りは 4 次まで。4.5 次は言わない：hyps の b1〜b5・b7〜b10 は、言えていない 4.5 次の条件の並び） | paper1 | — |
| T.APosterioriEq 密度も粘性も同じ時の条件つきの事後の不等式（187 に替わる物でない別の文の候補）：(H1)〜(H4) の持ち上げと滑らかな本当の解が在れば、相対エネルギー E は exp(∫A)·(E(0)+∫Res) で抑わる。(N0)・近さ・h の条件は入らない（全体は D2 1 人。行 4・5・6・8 だけ 2 人） | paper1 | — |
| T.M3MinimalPairs 同じ定理 1 の (a)(c)（流束と全運動量の同値、両立しない極小の 2 つ組） | paper1 | — |
| T.M3PressureUniform 定理 2 の (i) 場所に依らない規則では速度だけの固定幅の流束は作れない | paper1 | — |
| T.RemapCrest 今の空間で緩めた固定幅の再写像が切れ方・密度比に一様（条件つき。補題は 2 人・ε の上界は 1 人） | paper1 | — |
| T.RemapPairFlux D7.L8u 受け渡しの組で書け X(U)=U·m なら流束は F(U)=U·F_m | paper1 | — |
| T.StuckRecover 同じ歩の列で P_m y は中点法で進み y_m は正の時刻に回復する（D8-3 の回復の分） | paper1 | — |
| T.T6 T6 安定・頑健（長い時間の一部は 1 人） | paper1 | — |
| X.Reexam 見直し中の印を依る物へ届かせる（ΣD_num と密度の違う時の行。#685 8023675442）。2026-12-24 に、引く所を数え直して外した（どの項の needs にも無い） | open | — |

## 定理ごとの仮定

| ID | 名 | 水準 | 要る仮定（間接も） | 定数の依存 | 実装との対応 |
| --- | --- | --- | --- | --- | --- |
| C.A4b | (A4b) 界面から離れた所の移流と粘性の残り | paper2 | — | 未登録 | 未登録 |
| C.Gamma | 補題 Γ（γ>0 と法線の応力の条件から、界面は L²(0,T;H^{6.5+δ})∩C([0,T];H^{6+δ})） | paper2 | H.E1 | 未登録 | 187 の 2.0 節の【出 2】の①。5 節の頭の運び、定理 B の力・運び、命題 WΞ の仮定 1 が使う。②（運びの整合の中の、X̂ と厳密な曲線の差の分）は 1 人 |
| C.GridRows | 187 の 5 節の「升目から足したほかの行」（5 行） | paper2 | — | 未登録 | 未登録 |
| C.Jinf | 補題 J∞（Θ の隙間の最大の和。Σh^{-1}‖j_n‖∞≤C は定理 P のほかの仮定から出る） | paper2 | H.E1 | 未登録 | 187 の 5.1 節。和は 187 の 6 節の 4′ 行と逆不等式で読む（4′ 行は台帳に項が無い）。192 の (Z2) の最大の列は、これでは出ない（仮定のまま） |
| C.Kc | 187 の 5 節の補題 (K-c)（すべりの項の離散の部分積分） | paper2 | — | 未登録 | 未登録 |
| C.KnotRes | 補題 Z（結びの外れ z。計算が持つ場の誤差は、結びを満たす補助の場 y − z の誤差と ChR の内で同じ。h → 0 の文） | paper1 | — | 未登録 | 187 の 5.1 節。S(z) を R に足す訳（12-28。#145 8132297037 の 1b）。定理の相手は計算が持つ場。1 人（S(z) の形は V 検証の 1 人と合う）。通しはまだ。T.P が使うが、1 人なので uses には入れていない。z の線も記録も無い |
| C.Kstab | 補題 K（K* の L² の安定と、曲線の空間の逆の不等式。h → 0 の文） | paper2 | — | 未登録 | (a)(f)(g) の定数の行は 1 人（C は引き直していない）。境は今の格子（節点 16〜96）に掛からない。証明の行は 187 の 5 節（枝 design/842-local-balance の 4.6d.3 を写した） |
| C.KstarD | 補題 K の右辺に足し物が在る形（設計の枝の補題 A の d の行。C.lemmaA とは別の物） | paper2 | — | 未登録 | 引くのは比べる相手と d の行だけ（同じ節の仮定 (a3) は成らない） |
| C.L842G | 補題 G（(R4-g)：中点が隣のセルに落ちる分は、1 歩・1 箱 Cτ(h⁷ + h‖e_m‖) 以下） | paper2 | — | 未登録 | 未登録 |
| C.L842G4 | 補題 G4（(G4)：帯の箱の一様さ。厳密解が 1 つなら c_m は h に依らない） | paper2 | — | 未登録 | 未登録 |
| C.LemmaN | 補題 N（比べる相手の節点の速度 K*_X̂v の ∂_s の有界と時間の替わり。h → 0 の文） | paper2 | — | 未登録 | h→0 の文：補題 K の境は今の格子（節点 16〜96）に掛からない。今の格子での定数は数えていない。(N-Q) の作り（Q̃ の式と 8/15）は C の物で D1 は引き直していない。鍵は C 8090935398・8090939986（独立でない）。証明の行は 187 の 5 節（枝 design/842-local-balance の design/842_lemma_N.md の 1〜5 節を写した）。補題 θ の組の通しの確かめは済んでいない |
| C.LemmaNp | 補題 N⁺（節点の速度の法線の成分の、微分 2 つ。h → 0 の文） | paper2 | — | 未登録 | 187 の 5 節。η の滑らかな分の H² の大きさ（T.187A・T.187Ap・T.P・T.187B と 5.3 節）。(N⁺3) は 1 人で、別の項 C.LemmaNpThree |
| C.LemmaNpThree | 補題 N⁺ の (N⁺3)（節点の速度と、点ごとの相手の差の ∂_s が L² で h^{7/2}。h → 0 の文） | paper1 | — | 未登録 | 187 の 5 節の補題 N⁺ の終わりの行。間隔の式 (2.5e) の滑らかな残り τh^{7/2}。使うのは定理 B の①と 5.3 節だけ（A・A′・P は C.LemmaN の (N2) で足りる） |
| C.LipDD | 補題 Δ（K* の答えの、曲線の誤差による分の、続く 2 本の曲線の間の差。h → 0 の文）と、η の分けの表 | paper2 | — | 未登録 | 187 の 5 節。落ちの指摘は design/checks/885_toshi_atama.md の F1。照らしは曲線だけの模型（格子の値の列で育たない）。T.187A・T.187Ap・T.P・T.187B と 5.3 節が使う |
| C.LipG | 補題 L・系 L′（1 歩の隙間の主の項は曲線に H¹ で Lipschitz。h → 0 の文） | paper2 | — | 未登録 | 今の格子での定数は模型の数だけ。系 L′ の逆不等式の定数は c₂₁＝3.142（倍精度の値。保証つきでない）。証明の行は 187 の 5 節（枝 design/842-local-balance の 9.3・9.4 節を写した）。補題 θ の組の通しの確かめは済んでいない |
| C.Nnum | (N) の帯で q<1 になる数 | num | — | 未登録 | 直線の数の和は [2.346, 3.066] の全部で ≤ .6533 < 1/√2（別の作りの 3 本の一番緩い側。#842 8108517559）。使うのは大小だけ。箱が全部を覆い、丸めは倍精度＋許しが主。覆わない所：曲線への極限、定理 R、平行な線の替わり 4 回以上（仮定で除く）。1 本目の台本の帯ごとの前の値は消した（187 の 7 節） |
| C.NuDecay | 命題 ν2（(β₂) の下で、曲線の誤差の 2 階の微分の時間の和は h^{p−1/2} 以下。表面張力と粘性の釣り合い） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V、H.beta2 | 未登録 | 192 の 14.3 節。補題 ν3・ν4 を含む。2 人のうち、補題 ν4 の π = 0 の行（1 の分割をいつも使う形）・(β₂) の (iv) を使う行・187 の直しに合わせた行は独立でない、分割の後の相ごとの定数の大きさの句は 1 人（192 の 14.1 節の札）。188 の補題 b・c と P2 の足し合わせの表、187 の補題 A・L4・Q・J∞ と (K-t) も引く（台帳に項が無い物は uses に無い） |
| C.NuGap | 補題 ν1（隙間の中の曲線の誤差の分の微分は、曲線の誤差の 2 階の微分と H¹ で抑わる。h → 0 の文） | paper2 | — | 未登録 | 192 の 7 節の末。187 の補題 L の系 L′ より細かい形。(R4-b) が使う |
| C.OmegaGap | 補題 ω（像の曲線の標本の反復の残り ω_n^Γ は、Θ を通って C‖ω_n^Γ‖_{L²(Γ)} で入る。h → 0 の文） | paper2 | — | 未登録 | 187 の 5.1 節。R に足す項の訳。今の版の停止の線（最後の変化 8.9e-16、固定）は標本の呼び出しにも掛かるが、門の記録は歩の点の側だけ。T.P が使う。この項は (ω1)(ω2) まで。(ω2) は ω_n^Θ = 0 の時の文（在る時は (ω2′)＝C.ThetaRes。2027-01-02 に条件の字を足した。#1408 の 8301595254）。Θ の後の隙間の分け (ω3)(ω4) と補題 ω′ の (ω4′) は 2026-12-28 に替えた字で、別の項 C.SampleTop。証明の M²A→0 は系 U′（C.StepMap。1 人なので uses に入れていない）を通す |
| C.R45 | 45° の線の跡の行の下限（保証つきの計算） | num | — | 未登録 | 45° の線、r は [2.346, 3.066] の全部で、角度つきの下限 ≥ .3073 > 0、s₀ ≥ .3376、ρ₁ ≤ .8747（別の作りの 3 本の一番緩い側。#842 8108517559）。使うのは正だけ。箱が全部を覆い、丸めは倍精度＋許しが主。覆わない所：曲線への極限、45° 以外の向きの (R)（187 の 3 節の③・7 節） |
| C.RegA | (E1) の階が 5.5 強で足りるという数え（定理 A の分。(Q) は除く） | paper2 | — | 未登録 | 未登録 |
| C.RegB | 同じ数え（定理 A′ の粘性が違う所の行と、定理 B の全部の行） | paper2 | — | 未登録 | 未登録 |
| C.Rspace | (R) 続く 4 つの配置に共通の空間 | paper2 | H.E1、H.E1p、H.N、H.S | 未登録 | 未登録 |
| C.SampleTop | 補題 ω の (ω3)(ω4) と補題 ω′ の (ω4′)（Θ の後の隙間の分け。残差の分 j_n^ω と、残差が 0 でも在る標本の点の食い違いの分 j_n^頂。h → 0 の文） | paper1 | — | 未登録 | 187 の 5.1 節（補題 ω′ の (ω3′)(ω4)(ω4′)）。12-28 に替えた字・足した字。(ω3)(ω4) は、書き手 1 人と、指摘を出した V 検証の 1 人が引いて成る（#918 の 8133877444。独立ではない）。(ω4′) は V 検証の別の 1 人が先に導いて同じ形（8134497340）。その後に足した句（粘性が違う時の r(ξ)・R ほか）は 1 人なので、水準は 1 人のまま。T.187A・T.187Ap・T.187Ap35・T.P の証明と、192 の (Z2) が (ω3)(ω4) を使い、P.A2 の行 11 が (ω4′) を、C.Jinf の受け方（定理 P の一般の形）が (ω4) を使うが、1 人なので、どの uses にも入れていない |
| C.SlipRow | 187 の 5 節の補題（予測の曲線のずれ × 節点のすべり。η のうち、速度の誤差の分 η^e の行） | paper2 | — | 未登録 | η のほかの分（流れ × 曲線の誤差 ほか）は、187 の 5 節の「η の分け」の表（C.LipDD・C.LemmaNp。1 人） |
| C.Sparts | 186 の (S1)〜(S6)（安定・替わり・整合・Θ の分。(S4) は使わない） | paper2 | — | 未登録 | 未登録 |
| C.StepMap | 補題 U・系 U′（重ね直しの写し 1 回が全単射で、一番上の成分を除いて面積を保つ。標本の隙間の最大 A に M²A→0）と、系 U′ が引く (ω4) の「始め」（|c₀|≤Cβ。補題 U を使わない）。h → 0 の文 | paper1 | — | 未登録 | 187 の 5.1 節。12-28 に台帳へ足した項（前は無かった）。確かめは 4 回と #918 の通し・最終の通し（187 の補題 U の頭の行）。T.187A・T.187Ap・T.187Ap35・T.P と C.OmegaGap の証明が使うが、1 人の札なので uses に入れていない。系 U′ の証明の 4 は補題 ω の (ω1)（C.OmegaGap）も引く。証明の段の順は (ω1) → 「始め」→ 系 U′ → 補題 ω の (ω2) → C.ThetaRes → C.SampleTop で、段の輪は無い。ただし C.OmegaGap とこの項を互いの uses に入れると、項の輪になる（入れる時は (ω1) を別の項に分ける） |
| C.ThetaRes | 補題 ω′（重ね直しの写しの中の残り ω_n^Θ は、Θ を通って C‖ω_n^Θ‖ で入る。h → 0 の文） | paper1 | — | 未登録 | 187 の 5.1 節。R に足す項の訳（12-28）。導出 T 理論 1 人、V 検証の 1 人が引き直して成るが、今の形の通しはまだ。T.P が使うが、1 人なので uses には入れていない。丸めの無い算術では、写しの中のほかの差（切り捨て・近似）を 0 と置けば、R の側へ後から出る（同じ節の命題 ω′。1 人） |
| C.W1 | (W1) 重みつきの超近似（結びと M_C・M_T を保つ局所の準補間） | paper2 | — | 未登録 | 未登録 |
| C.W2 | (W2) 密度の跳ぶ楕円型の問題の重みつきの正則 | paper2 | — | 未登録 | 未登録 |
| C.lemmaA | 補題 A（射影の重みつきの安定） | paper2 | H.E1、H.N | 未登録 | 札は直している途中（密度が違う時の、箱を横切る一様な流れの扱い。文と冪は同じ。直した証明は 187 の 5.2 節に入った。最終の通しでは、この補題は読んだだけ。残り：2 人〔C・E〕の確かめ。#842 8099459480） |
| P.A2 | 命題 A″（密度か粘性が違う。(E2) なしで、段の値の時間の 2 乗平均と、各時刻の界面のずれの H^{−1/2} が C(h⁴ + m_s^{−1}h^{3.5})。標本の間を含む Σ_n‖j_n‖ ≤ Ch⁴ を足せば Ch⁴） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S | C_D ~ exp(CγT/μ_min) が終わりの Gronwall に入り 2 重の指数。1/√γ（行 18）。C と h₀ の m_s への依り方は 187 §5.2 の 5 の文と⑤ | 札は見直し中（行 11。#842 8088845916。12-28 に足した j_n^頂 の句は C.SampleTop の (ω4′) に依り、1 人の札なので uses に入れていない。行 11・15・7・22 の足しは、V 検証の補いを T 理論が引き直した物で、字の確かめはまだ）。ほかの行は引き直しが付いた（読んだだけ：15・24、7 の一部）。一覧は #685 8026938667 の 6 節。通し読みは D1 と C #842 8082243149（独立でない）。数は恒等式と 1 次元の模型だけ。入力は T.187Ap35（(E2) を置かない列） |
| P.E | 命題 E（射影の数値散逸の時間の和は τ³ で消える） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.S、H.V | ½・¼ は h・τ・切れ方・密度比・粘性に依らない。右辺の C は P と同じ依り方で、2 乗なので e^{2CT}（186 §16.4、D6 8020994839）。ΣD_num の先頭は 2τ³∫‖ρ^{-1/2}∇π̂‖²dt で、指数は付かず、厳密解だけで決まる（密度の重みは ρ^{-1/2}） | T.P を引くので、札は T.P の札（187 の 0 節）が戻るまで待つ |
| P.W | 命題 W（時間で積んだ弱形式の残りと ‖∇·u_h‖_{H^{−1}} が消える） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.S、H.V | 運動量の行は P の C のままで、密度比は入らない（段の κ_n の前だけは P と同じ (1+ν_max τ/h²)^{1/2}。C の文で、粘性比を固定し、厳密解の相ごとの微分が密度比に依らず有界な時。h₀ には密度比が入る）。ほかに √γ\|Γ\|^{1/2}・1/√γ・(μ_max T)^{1/2}・厳密解の微分。重みなしで読む ‖∇·u_h‖_{H^{-1}} と相の輸送には √r が付く（186 §16.3、D6 8020994839 の 1 人） | T.P を引くので、札は T.P の札（187 の 0 節）が戻るまで待つ |
| P.WXi | 命題 WΞ（定理 B の (W, Ξ) の問題の解の階：先験的な限り・一意・存在。τ に一様） | paper2 | H.E1、H.V | 未登録 | 文と証明 #685 8027476868・8027785362、確かめ D4 8027571228・8027828642。源の規則と形は 8027589061・8027721131・D4 8027782762。最大正則性の文献は開いていない（引用に依らない証明） |
| T.187A | 定理 A（密度も粘性も同じ。各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | C に密度比は入らない（残差の在る列の、段の κ_n の前だけは (1+ν_max τ/h²)^{1/2}：187 §6 の F10）・1/ν_min（187 §6） | 定理の札は外れた（187 の 0 節の限りつき。#918 の 8137131280・8137147326。その字が main に入った時から）。この台帳の印「直している途中」は、公開の図の文（docs/crest_theorems.md）と試験（tests/test_theory_deps.py）を一緒に替える票まで残す。残差の線は τh⁴（ノルムは 187 §5.1）：#685 8021010075 の 2・5・7 節。今の固定の線は h→0 で満たすとは言えない。12-26 の #885 の直しの補題（C.LemmaNp・C.LipDD・C.OmegaGap）は 2 人になったので uses に入れた（C.OmegaGap は (ω1)(ω2) だけ。Θ の後の隙間の分け C.SampleTop は 1 人なので入れていない）。ほかに 1 人で足した行（187 の直しの履歴。どれも h の余りが在るか R の内）が残る |
| T.187Ap | 定理 A′（密度か粘性が違う。(E2) で、各時刻の速度の L²・界面の H¹ と、段の勾配の時間の 2 乗平均が 4 次） | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qmass、H.Qquad、H.Qres、H.S | a・ε^s/τ²・K₁・(E2) の定数。密度比は入らない（残差の在る列の、段の κ_n の前だけは (1+ν_max τ/h²)^{1/2}：187 §6 の F10。187 §5.2） | 定理の札は外れた（187 の 0 節の限りつき。#918 の 8137131280・8137147326。その字が main に入った時から）。この台帳の印「直している途中」は、公開の図の文（docs/crest_theorems.md）と試験（tests/test_theory_deps.py）を一緒に替える票まで残す。残差の線は τh⁴：#685 8021010075 の 2 節。粘性比 100 の換算は、行列の重みだけ替えた数。12-26 の #885 の直しの補題（C.LemmaNp・C.LipDD・C.OmegaGap）は 2 人になったので uses に入れた（C.OmegaGap は (ω1)(ω2) だけ。Θ の後の隙間の分け C.SampleTop は 1 人なので入れていない）。ほかに 1 人で足した行（187 の直しの履歴。どれも h の余りが在るか R の内）が残る |
| T.187Ap35 | 定理 A′ の (E2) を置かない列（密度か粘性が違う。各時刻 3.5 次） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S | T.187Ap と同じ（(E2) の定数を除く） | 定理の札は外れた（187 の 0 節の限りつき。#918 の 8137131280・8137147326。その字が main に入った時から）。この台帳の印「直している途中」は、公開の図の文（docs/crest_theorems.md）と試験（tests/test_theory_deps.py）を一緒に替える票まで残す。定理 A′ と同じ証明で、G の行だけを ‖G‖² で受ける（187 §5.2 の 4 の「(E2) なし」の行）。‖G‖ ≤ Ch^{4.5} は射影の縮小だけから出るので、補題 A は使わない（187 §2.1 の表・§5.2 の 2）。12-26 の #885 の直しの補題（C.LemmaNp・C.LipDD・C.OmegaGap）は 2 人になったので uses に入れた（C.OmegaGap は (ω1)(ω2) だけ。Θ の後の隙間の分け C.SampleTop は 1 人なので入れていない）。ほかに 1 人で足した行（187 の直しの履歴。どれも h の余りが在るか R の内）が残る |
| T.187B | 定理 B（本線の外。密度も粘性も同じ。主の誤差を抜いた残りは 4 次まで。4.5 次は言わない：hyps の b1〜b5・b7〜b10 は、言えていない 4.5 次の条件の並び） | paper1（narrowed） | H.E1、H.E1p、H.E2、H.E2p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 密度も粘性も同じ時の文なので、密度比・粘性比は現れない。1/ν・γ・T（e^{C(1+T)T}）・\|Γ\|・曲率・(E2) の C_*^{1/2}（187 §6 の表）。ほかに (E2)⁺ の数の定数と、(W,Ξ) の解の大きさ M（命題 WΞ）に依る。M の ν・γ・T への冪と (E2)⁺ の冪は数えていない。ν→0・T→∞ に一様とは言わない | 札は直している途中（2026-12-26。①②に足した行と (N⁺3) が 1 人なので、水準も 1 人に下げた）。残差の線は τh^{4.5}：#685 8021010075 の 2・5 節（Θ は 8020187993 の②の表）。今の固定の線は h→0 で満たすとは言えない。12-26 の #885 の直しの補題（C.LemmaNp・C.LipDD・C.OmegaGap）は 2 人になったので uses に入れた（C.OmegaGap は (ω1)(ω2) だけ。Θ の後の隙間の分け C.SampleTop は 1 人なので入れていない）。ほかに 1 人で足した行（187 の直しの履歴。どれも h の余りが在るか R の内）が残る。最終の通しは、5.4 節の通しの表を引き直していない |
| T.APosterioriEq | 密度も粘性も同じ時の条件つきの事後の不等式（187 に替わる物でない別の文の候補）：(H1)〜(H4) の持ち上げと滑らかな本当の解が在れば、相対エネルギー E は exp(∫A)·(E(0)+∫Res) で抑わる。(N0)・近さ・h の条件は入らない（全体は D2 1 人。行 4・5・6・8 だけ 2 人） | paper1 | — | 未登録 | 未登録 |
| T.D | 定理 D（1 歩の質量・全運動量・エネルギー） | paper2 | — | 未登録 | (a) の質量は、写像が面積を保つという仮定 H1 の下で。H1 の Φ の側は 186 の 5.2 節の 4（書き手 1 人。独立・通し・最終は V 検証 8118672650。書いた条件の下の文。(使1)〜(使7) が出るのを見たのは 187 の τ ≍ h² まで。走りで成る事は言わない）。Θ の側は、187 の 5.1 節の補題 U の十分条件（書き手 1 人。定数の値は無い）の下でだけ全単射と言え、その下でも三角補間の一番上の成分と像の隙間の分だけ H1 をちょうどには満たさない。方式の式の上で厳密な質量は、曲線の囲む面積で数えた物（Spurious.area_exact：面積の条件の式が成る時の恒等式。実装では Θ の残り・標本・丸めの大きさだけ替わる）。列 T（密度比 100・粘性比 1）の数値の曲線で（記録の読みは 1 人 8019287447。186 の 5.1 節の表） W·κ_max が 1 を超えた（格子 24 の終わりの 5 歩〔最大 1.12〕、格子 36 の最後の 1 歩〔1.008〕。W·κ_max<1 は要るが足りない）。(τ/2)L は記録に無い（未確認） |
| T.Doubling | 定理 4（倍化）E(2s)≤E(s)²+C(σ+σ*)（D8-5。一般の文） | paper2 | — | 未登録 | 未登録 |
| T.Floor | 毎歩同じ残差が保つ寄生流は拘束つき最小問題の解で大きさは残差÷τ（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.FluxCutLower | D7.L9 面の質量の流束の切り口の下界（連結成分ごとに質量が合う事が要る） | paper2 | — | 未登録 | 未登録 |
| T.ForceDual | CREST の力の誤差は離散の発散 0 の双対で h^{3.5}（今の方式、条件つき） | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.ForceSplit | 発散 0 の場に効く界面の力は定数の圧力を引いた H^{-1/2}(Γ) の距離（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.GapFixEnergy | D7.L9e 隙間を埋める直しの継ぎ目のエネルギー（片側の値・両側の平均の行） | paper2 | — | 未登録 | 未登録 |
| T.InfSupMixed | 結びの空間の混合の問題（圧力 2 つ＋M_C・M_T）の下界 β は h・切れ方・密度比・粘性比に依らず在り、余りは (1,1,−1,0) の 1 次元。積率 0 の試しに限っても圧力の側は同じ（今の方式、条件つき） | paper2 | H.E1、H.N | 未登録 | 未登録 |
| T.K | 定理 K（今の空間の離散 Korn） | paper2 | — | 未登録 | 粘性の行列の則と点数：#685 8020312193 の 1・2 節（厳密な a との一般固有値の測りは無い） |
| T.K5Flux | K5 段と終わりの応力の流束の和は厳密の応力へ h^{q−2−δ}（和の荷重の等式。後処理の読み） | paper2 | — | 未登録 | 未登録 |
| T.KornSharp | 粘性の重みつき Korn の後ろの項の最良の係数（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.KornUnweighted | 補題 K′（重みの無い Korn。軽い相が内の時に、定数の表の L7 を外す） | paper2 | — | 未登録 | 未登録 |
| T.L842 | 定理 L（局所の収支の整合。付け替えを除いた欠けの T までの和の 2 乗平均。今の仮定で言える次数。主：(E2) の下で全部の箱と動く帯は h³ 以下、動かない帯は h^{2.5}、最大の箱は h²。系：(E2) が無くても全部の箱と動く帯は h^{2.5} 以下、動かない帯は h²、最大の箱は h^{1.5}。右辺に残る丸めの項を除けば、動かない帯は h³・h^{2.5}、最大の箱は h^{2.5}・h²。主張の主 3.5 次・系 3 次には、証明の無い条件が 1 つ要る〔(β₂)〕。ほかに、3.5 次（系 3 次）で消えると読むには Σ_nΩ_n ≤ Ch^{p+1/2}〔丸めの床が在るので格子の幅の範囲つき。証明は無い〕が要る：T.L842b。条件つき） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 点の写しの残りの和 Σ_nΩ_n は、仮定（前の (Z3)）でなく定理の右辺に残る（丸めの項）。全部の箱・動く帯の 3・2.5 は R ≤ Ch^p で足りる。動かない帯 2.5／2・最大の箱 2／1.5 は、丸めの項も R ≤ Ch^p だけで読んだ数（192 の 0 節・0.1 節）。Lean の鎖の主な文（名の終わりが Ω）も、丸めの項を右辺に残した形。R ≤ Ch^p だけで読んだ系は終わりが R、(Z3) を仮定する系（丸めの和の仮定つき）は前の名のまま。動く帯の次数（192 の系 3）は Lean に無い（紙だけ、L0）。(R7) は、運んだ点が自由度の在るセルに落ちる事を使う（192 の 8 節）。主張の字（#145 8081410168：主 3.5・系 3）は替えていない。入力の 187 の行（定理 A′・P）の札は外れた（187 の 0 節の限りつき。T.P の impl）。像の曲線の標本の残りの受け先は 187 の補題 ω（C.OmegaGap。T.P を通して入る）。直しの一覧は design/checks/842_192ji.md・842_192ji2.md・842_z3.md |
| T.L842b | 定理 L の主張の次数（証明の無い条件 (β₂) の下。右辺に残る丸めの項 h^{−1}Σ_nΩ_n などを除いた数。ほかに、3.5 次（系 3 次）で消えると読むには Σ_nΩ_n ≤ Ch^{p+1/2}〔丸めの床が在るので格子の幅の範囲つき。証明は無い〕が要る。主：(E2) の下で全部の箱は h^{3.5}、帯の箱は界面が動く問題で h^{3.5}・動かない時 h³、最大の箱は h^{2.5}。系：全部の箱は h³、帯は h³・h^{2.5}、最大は h²。条件つき） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V、H.beta2 | 未登録 | 192 の 14.1 節の系 5。(β₂) は証明が無い。結論は F ≤ C(h^{p−1/2} + h^{−1}Σ_nΩ_n)。倍精度の走りで次数と読めるのは h ≥ h_床 の範囲だけ（C_主・h₀ の数は無い）。人数の札は C.NuDecay の impl と同じ |
| T.LaplaceSplit | 円では平均の圧力差は力の一定の分だけ・寄生流は残りだけを読む（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.M3Minimal | 継ぎ目の条件の定理 1 の (b)(d)（U と E から P、場を替える最小の量の式。一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.M3MinimalPairs | 同じ定理 1 の (a)(c)（流束と全運動量の同値、両立しない極小の 2 つ組） | paper1 | — | 未登録 | 未登録 |
| T.M3Pressure | 定理 2 の (ii)(iii) 速度だけを読む固定幅の流束では応力の精度が出ない（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.M3PressureUniform | 定理 2 の (i) 場所に依らない規則では速度だけの固定幅の流束は作れない | paper1 | — | 未登録 | 未登録 |
| T.M3Quadrature | 定理 3 固定の点の則では継ぎ目の欠けの主の項 τ³h²K が則に依らない（次数の文） | paper2 | — | 未登録 | 未登録 |
| T.MidpointLoad | 中点則の源への応答は勾配の大きさだけでは ν と歩の数の両方に一様な界が出ない（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.MixedEq | 今の方式の段は、相ごとの圧力と界面の応力を乗数に持つ混合の問題と解を替えずに同値で、乗数は在り余りは圧力の定数の 1 次元（今の方式、条件つき。終わりの射影が同じ形である事は D11 1 人：x5） | paper2 | H.E1、H.N | 未登録 | 未登録 |
| T.MultConv | 密度か粘性が違う時、段と終わりの乗数の和は厳密の圧力と界面の応力へ、圧力の L²・応力の H^{-1/2} の時間の 2 乗平均で h^{3−δ}。段の乗数だけでは決まったずれ 2τπ̂（h²）が残る（今の方式、条件つき。M_C・M_T の近似の次数と面積の直しの行は見ていない） | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qmass、H.Qquad、H.Qres、H.S | 未登録 | 未登録 |
| T.NoPersist | CREST で時間で繰り返す解は段の速度 y_m が一様（今の方式） | paper2 | — | 未登録 | 未登録 |
| T.NoPersistYn | 界面が止まった（並進でない）時間で繰り返す解は y_n も 0（表が替わらない時。今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.NoRecoverWide | 命題 7（τ=c₁h では回復しない。固定の空間・熱型の下界）（D8-7） | paper2 | — | 未登録 | 未登録 |
| T.NoSteady | 界面が止まった 2 相の定常の流れは接線の力だけが保てる（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.P | 定理 P（反復・丸めの残差つき。各時刻の最大の 𝓔 と段の勾配の時間の 2 乗平均） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.S、H.V | C₁₈₇ と同じ（ρ の重みのノルムで密度比は入らない（C の文で、粘性比を固定し、厳密解の相ごとの微分が密度比に依らず有界な時。h₀ には密度比が入る）・1/ν_min・e^{C(1+T)T}：187 §6）。重みなしの L² では軽い相に √r。R の各項の前の物は #685 8020994839 の結論 2（κ_n に 1+(ν_max τ/h²)^{1/2}、j_n^止 の前と標本の間の分の率に帯の幅の W^{1/2}+\|Γ\|W^{-1/2}：D6 1 人）。条件 R≤c₀h^{5/2+δ} の c₀ は h₀ の側で、密度比に依る | 定理の札は外れた（187 の 0 節の限りつき。#918 の 8137131280・8137147326。その字が main に入った時から）。この台帳の印「直している途中」は、公開の図の文（docs/crest_theorems.md）と試験（tests/test_theory_deps.py）を一緒に替える票まで残す。各残差 → 台本の止め方・換算：#685 8021010075 の 2 節の表の全部の行（κ と、前に付く物は 8021042700 の 1・2 節）。12-26 の #885 の直しの補題（C.LemmaNp・C.LipDD・C.OmegaGap）は 2 人になったので uses に入れた（C.OmegaGap は (ω1)(ω2) だけ。Θ の後の隙間の分け C.SampleTop は 1 人なので入れていない）。ほかに 1 人で足した行（187 の直しの履歴。どれも h の余りが在るか R の内）が残る。p7 の R に、写しの中の残り ω_n^Θ と結びの外れの和 S(z) を足した（12-28 の決め：#145 8132297037）。訳の補題 2 つ（C.ThetaRes・C.KnotRes）は 1 人なので、まだ uses に入れていない |
| T.Parasitic | 不等間隔の円の標本から始めた寄生流は C√γh⁶（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.PhysRatio | 線形の 2 相 Stokes の応答の物性比への依り方（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.PhysRatioTension | 同じ依り方の γ>0 の上界 ‖u(t)‖≤C(1+κ_*^{1/4})‖u₀‖（定理 2″。一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.R4C2 | 塊から小片への延長の定数 C₂ は h と切れ方に一様（有界だけ。値は出ない） | paper2 | — | 未登録 | 未登録 |
| T.R4Cons | 道 4′ の段でエネルギー・全運動量・面積・q の等式が成る（λ・δ′・弁なし。紙の候補） | paper2 | — | 未登録 | 未登録 |
| T.R4CountOnce | 道 4′ で圧力と表面張力を二重に数えない：弧の共通の応力を T̂n と書くと T_Ln＝T̂n＋w_L G・T_Hn＝T̂n−w_H G で、相の小片の収支は「片側の値・源なし」か「共通の値・弧の源 f_C」のどちらか 1 つ（混ぜると w_α G が 2 回入る）。段と終わりの式の和では γ の項は 1 つ（和の式は D4・C の 2 人、弧の読みは D4・D6 の 2 人） | paper2 | — | 未登録 | 未登録 |
| T.R4Energy | M4 1 歩で E_{n+1}＝E_n−τa(y_m,y_m)−𝒟・𝒟≥0（全運動量も厳密） | paper2 | — | 未登録 | 未登録 |
| T.R4EnergyParts | M4 の内訳 2𝒟＝‖(1−P₀)z‖²_n＋(‖P₀z‖²_n−‖RP₀z‖²_{n+1})＋‖(1−P⁺)RP₀z‖²_{n+1} | paper2 | — | 未登録 | 未登録 |
| T.R4EtaBlock | 塊の多項式 q_a を点の旧い位置 η の多項式に取れば (b) は写像 Φ の形に依らず成り塊が欠けない | paper2 | — | 未登録 | 未登録 |
| T.R4GateRows | 道 4′ の歩ごとの門の形で、段の質量の行列・Gram の下からの一様は G3（塊ごとの一般固有値の定め）の量から出て、#2 の行の因子は G13（切れたセルでは多項式をセルの全体で読む）の量で抑えられ、本当の誤差の sup を別に使わない（切れた K の sup には延長の定数 C₂ が残る。紙の候補・条件つき） | paper2 | — | 未登録 | 未登録 |
| T.R4K1 | K1 質量はセル×相ごとの共有の面の流束で厳密に収支する（重なりの点） | paper2 | — | 未登録 | 未登録 |
| T.R4K2 | K2 運動量の収支が共有の面の流束の等式で余りなしに成る（射影の流束は P₀ の 1 組・Λ_p（則の外れは q の道に含む）） | paper2 | — | 未登録 | 未登録 |
| T.R4K2End | 終わりの射影 P⁺ が替えるセル×相の小片 K の運動量は、弧の項つきで面の流束の和に等しい：−Σ_{ξ∈K}ω n(ξ)＝τ∮_{∂K}T′ν（T′＝−P̂′I＋Σ_a H′_a。格子の面でも弧でも値は 1 つで、セルで足すと弧の項は消える） | paper2 | — | 未登録 | 未登録 |
| T.R4K3 | K3 一様な流れでは射影・継ぎ目の流束が 0 で運びは U·F^m_e（運びと質量が同じ q・Λ_p。M_e は検査だけ） | paper2 | — | 未登録 | 未登録 |
| T.R4K4 | K4 P₀z を面の近くで読んでよければ流束の読む幅は固定（塊 3 段分と基底の台と 1 回の動き） | paper2 | — | 未登録 | 未登録 |
| T.R4K5 | K5 射影の流束の流出を引いて読めば応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} ℓ（𝓔 が q 次を仮定に置く） | paper2 | — | 未登録 | 未登録 |
| T.R4K5Hei | 再写像を丙 R̂＝S₀Ŝ_mR₀ に替えた形でも、K5 の射影の流出を引いた応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} L_f（条件つき） | paper2 | — | 未登録 | 未登録 |
| T.R4K5R0 | 再写像を甲 R₀・乙 S₀R₀ に替えた形でも、K5 の射影の流出を引いた応力の 1 歩ごとの面の誤差は C_δ h^{q−2−δ} L_f（条件つき） | paper2 | — | 未登録 | 未登録 |
| T.R4LineC | h≤h₀ で、q4 が成り直前の歩と今の歩の誤差の限りが在る歩では、その歩の線 (c) Σθ_K≤1/8・Σθ⁰_K≤1/8 が成る | paper2 | — | 未登録 | 未登録 |
| T.R4M3Cond | (M3) の条件つきの 1 本（読み。(M3) は未判定で、採用でも成立でもない）：道 4′ の甲 R₀・乙 S₀R₀・丙 R̂ の列で、条件 あ1〜あ5・い1〜い5・(う) は下の仮定の一覧の下で 1 行ずつ引け（あ5 は作りの句のみ。い4 の 𝒢_n≤0 は甲・乙で失う）、見た 13 組の中に両方を満たす作りが無い組は見つからない | paper2 | H.E1、H.E1p、H.N | 未登録 | 未登録 |
| T.R4MassQuad | 中点則の写像では弧・小片・重なりの面積と質量の流束が閉じた式で出て収支は丸めで成る | paper2 | — | 未登録 | 作りの句（D4 8032955871、D4 1 人。等式の仮定ではない）：面積の式の S は K の中の点を原点に取って計算する・門は新しいセルごとの和＝新しい相の面積で見る（旧い K ごとの和は S が誤っていても合う） |
| T.R4NoSeam | 歩の終わりのノルムと次の歩の始めのノルムは同じ数で継ぎ目の外れ ε_n は 0 | paper2 | — | 未登録 | 未登録 |
| T.R4Order | 道 4′ の段の解と継ぎ目は時刻 n の仮定だけで決まり帰納の順は循環しない（順の 1〜5。紙の候補） | paper2 | H.N | 未登録 | 未登録 |
| T.R4OverlapPoints | 新しい点を重なりの点の全部に取れば新しい側の係数は 0 で固定幅の再写像の縮小が通る（(b) は旧い小片だけ） | paper2 | — | 未登録 | 未登録 |
| T.R4PointsQ | 点の集まりを重なりの点に替えても (Q)(i)(iii) は今と同じ冪以上で成り段と終わりの質量の行列の整合と結びの Gram の一様が成る | paper2 | — | 未登録 | 未登録 |
| T.R4Rate | 第 21 版（分割なし・重なりの点）の次数（紙の候補・条件つき・残差 0）。(H1)〜(H5) の下で定数 C₁ と h₀>0 が在り、h≤h₀・Nτ≤T なら、各歩で T.R4Step の球の中の段の解を取った数値解は max_{n≤N}𝓔_n＋(Σ_{n<N}τ‖∇e_m‖²)^{1/2}≤C₁h^q（q は密度も粘性も同じか (E2) の下で 4、どちらかが違い (E2) が無い時 3.5。時間は 2 次：τ≍h² なので h⁴＋τ² と同じ。𝓔 は 187 の 1 節、速度のノルムはその時刻の点 Q_n の和）。使う格子では h≤h₀ を確かめる手が無い（使う格子に当たるとは言えない） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.S | C₁ は h・歩の数・切れ方（一番小さい片の面積、一番短い辺）・帰納の定数 K・C₂・密度比 r（ν_α を固定。D4・D6 の 2 人）に依らない。C₁ に入る：厳密解の大きさ・T（e^{CT}）・σ＝τ/h²・ν_min・ν_max・γ・(N) の数・曲率（冪は 187 の 6 節の表、第 21 版で数え直していない）・c_W・a₀/W・C10 の点の数の定数・C_s・(E2) の C_*。順は C₁→K:＝2C₁→h₀＝h₀(K, C₂′, …)。h₀ に入る：C₂′C_sh²≤1・C*(C_sh⁴＋CKh^q)≤1/8・C₂′Kh^{5/2}≤c（q＝3.5 は C₂′Kh³≤c と Kh）・Kh^{2−δ}（(K-c) の仮定 3）・h²√r≤c（(E2) の無い 3.5 次の列は Kh^{1.5}√r≤c。D6 8034869242、1 人）・q4 の条件（線の傾きの Ch² と弧の傾きの積＜1、hκ≤1/6）・A4 の門（Kh^{2.5}・√r・界面の到達距離・作りの数）・上の C₁ に入る量。余りの小さい所は 187 の 6 節の曲率の弧長の微分 CKh^{1.5}（h₀ の一覧の行 6）と行 32 の h^{−1/2}𝓔≤Ch²（q＝4 で Kh^{1.5}、3.5 次は Kh）（D6 8036228729、1 人） | 未登録 |
| T.R4RateRes | 第 21 版の次数（残差つき。条件つき・紙の候補。残差 0 の文 T.R4Rate とは別の文）。(H1)〜(H6)（(H1) の「残差 0」を外す）の下で定数 C と h₀>0 が在り、h≤h₀・Nτ≤T で、歩 0〜N−1 の全部と始めの状態で門「枝の余裕」が通り q4 が成り、線 (S1)〜(S6) が成るなら、各歩で Φ(S̃_n;T̃_n,θ̃) が T.R4Step の球の中にただ 1 つ定まり、max_{n≤N}𝓔(S̃_n)＋(Σ_{n<N}τ‖∇e♮_m‖²)^{1/2}≤C(h^q＋R)（q は密度も粘性も同じか (E2) の下で 4、どちらかが違い (E2) が無い時 3.5。𝓔(S̃_n) は計算された状態の誤差（Q̃_n の点の和、c̃_n）、左辺の散逸は厳密な 1 歩の段の物）。使う格子では h≤h₀ を確かめる手が無い（使う格子に当たるとは言えない） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.S | C は C_Q（e^{CC_Q}）と C_θ に依り、h₀ も C_θ に依る。C は h・歩の数・切れ方・K・C₂・密度比に依らない | 未登録 |
| T.R4Remap | 固定幅の再写像 R の縮小（代数。‖Rv‖≤‖v‖・一様な場・相ごとの全運動量） | paper2 | — | 未登録 | 未登録 |
| T.R4Rest | 道 4′ の静止の平衡：y_n＝V（一様。0 を含む）で各滴が離散の停留点（∇L_Q＝p_i∇A_i。等間隔の円はこれ）なら y_{n+1}＝V・c_{n+1}＝c_n＋τV が 1 歩の厳密な解（全部の歩で。滴ごとの p_i が違ってもよい）。V＝0・滴 1 つで τ≤c₁h((ρ_L+ρ_H)R/γ)^{1/2} ならほかの解は無い | paper2 | — | 未登録 | 未登録 |
| T.R4Step | 道 4′ の段の解は予測の曲線のまわりの球（H¹・半径 h²）の中にただ 1 つ（紙の候補） | paper2 | H.N | 未登録 | 未登録 |
| T.R4ThinSlice | 新しい片の逆像で (c′) の Σg_n≤C_g に足りる条件は、厚い片は片ごとの定数（はさみ：面積の差が小さい多項式の片の定数の 2 倍）、薄い片は面積の小ささ×絶対の外れで受けて、C₀h²≤c と C₂′(h⁵+h²|e_m|_∞)≤c（条件つき） | paper2 | — | 未登録 | 未登録 |
| T.Rapprox | 定理 R（拘束つきの近似。2 相の右逆） | paper2 | — | 未登録 | 拘束の行の残り → κ の換算：#685 8021042700 の 1 節（9 配置の数） |
| T.RemapCrest | 今の空間で緩めた固定幅の再写像が切れ方・密度比に一様（条件つき。補題は 2 人・ε の上界は 1 人） | paper1 | — | 未登録 | 未登録 |
| T.RemapFold | D7.L8 相ごとに運動量が厳密な固定幅の替わりは共有の面の固定幅の流束に畳める（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.RemapFromE | 固定幅の E（m+ᵀE=dᵀ）から厳密な運動量の R が作れる（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.RemapLower | 固定幅の E の局所の下界（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.RemapMomentum | 運動量を厳密にする時の場の替わりの下界 |D_c|/√Σm（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.RemapPairFlux | D7.L8u 受け渡しの組で書け X(U)=U·m なら流束は F(U)=U·F_m | paper1 | — | 未登録 | 未登録 |
| T.RemapRelaxed | (1+ε+Cη²) に緩めた固定幅の再写像（一般の文） | paper2 | — | 未登録 | 未登録 |
| T.RemapWidth | 局所に安定な基底では固定幅の縮小の再写像が在る ⇔ G+≼G-（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.RestA | 静止・一様な並進は全部の歩で厳密な解（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.RestB | その静止の歩は面積の式の小さい根で一意（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.RestPressure | 厳密な静止でも後処理の圧力の誤差は定数 1 つを除いて H^{4.5}・点の跳びは H⁴（今の方式、条件つき） | paper2 | — | 未登録 | 未登録 |
| T.RoughRecover | 定理 5（決まった動きの界面・熱型）荒い始めの値でも正の時刻で 4 次（D8-6。一般の文） | paper2 | — | 未登録 | 未登録 |
| T.Rresid | 定理 R（反復の残差は増幅されない。13 節） | lean | — | 未登録 | 未登録 |
| T.S842 | 全運動量の欠け S（停止の線 τh⁴ の版。主：(E2) の下で S ≤ Ch⁴。系：S ≤ Ch^{3.5}。条件つき） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.SeamCounter | LT-9 今の継ぎ目では h^{-2} の先に一様な 4 次が無い反例 σ=c²h⁶K（条件付き） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.SeamIdentity | LT-1 継ぎ目の全運動量の欠けの等式と「速度か形」の下からの評価（今の方式） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.SeamUpper | LT-10 今の継ぎ目の欠けの上界 σ≤Ch⁶（大きさ。条件付き） | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.SingleEps | D7.E1 単相の ε の上界 C((D/h)⁴+(D/h)³h‖∇D‖/D)（打ち消しの紙の分） | paper2 | — | 未登録 | 未登録 |
| T.SpacingAverage | LT-2 間隔の偏りの平均化（条件付き） | paper2 | — | 未登録 | 未登録 |
| T.StartRecover | 静止から放した問題の正の時刻の誤差 C(τ²t^{-3/4}+h^{4.5}t^{-5/4})（一般の文。CREST の文ではない） | paper2 | — | 未登録 | 未登録 |
| T.StartRecoverSharp | 同じ仮定で τ≤t≤T の全部で C(h⁴+τ²)t^{-3/4}（定理 3′。一般の文） | paper2 | — | 未登録 | 未登録 |
| T.StuckMinusOne | Z_m が Z の真の部分のまま続く歩では段に無い向きが符号だけ替わって減らない（D8-3。今の方式に 1 例） | paper2 | — | 未登録 | 未登録 |
| T.StuckRecover | 同じ歩の列で P_m y は中点法で進み y_m は正の時刻に回復する（D8-3 の回復の分） | paper1 | — | 未登録 | 未登録 |
| T.T1 | T1 物理的整合性 | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T2 | T2 CCD の近似 | paper2 | H.E1、H.E1p、H.N、H.S | 未登録 | 未登録 |
| T.T3 | T3 段の解の存在・一意と写像 | paper2 | — | 未登録 | 札は直している途中（公開の説明の図の作り直し待ちで、札だけ残す）。写像の全単射と面積の証明、反復の書き直し、(使1)〜(使7) の行は書き手 1 人。独立・通し・最終は V 検証（8118672650）。書いた条件の下の文。(使1)〜(使7) が出るのを見たのは 187 の τ ≍ h² まで。走りで成る事は言わない。186 の 5.2 節。h1 の (使7) と h5〜h9 は、元の投稿の一覧に無いが証明が使う物も含む（条件の明示はユーザーが条件つきで承認：8118507319） |
| T.T4 | T4 保存（相の質量・全運動量・非圧縮） | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T5 | T5 エネルギー | paper2 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T6 | T6 安定・頑健（長い時間の一部は 1 人） | paper1 | H.E1、H.E1p、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.T7 | T7 収束（元の方程式へ） | paper2 | H.E1、H.E1p、H.E2、H.N、H.Qmass、H.Qquad、H.Qres、H.S、H.V | 未登録 | 未登録 |
| T.Theta | Θ の存在（面積を保って像の曲線を重ねる写像） | paper2 | — | 未登録 | 標本 1024 点・止め 1e-12・3 回・帯 0.08：#685 8021010075 の 2 節の Θ の 2 行、隙間の測りは 8020187993 |
| T.VirialID | ½‖y_n‖²+Στa+ΣD_num＝½‖y₀‖²+2A(P(c₀)−P(c_n))（今の方式） | paper2 | — | 未登録 | 未登録 |
| T.WindowStress | 定理 W 幅 ch 以上の時間の窓の平均で固定の格子の面の応力は h^{q−1.5−δ}（条件付き） | paper2 | — | 未登録 | 未登録 |
| X.Reexam | 見直し中の印を依る物へ届かせる（ΣD_num と密度の違う時の行。#685 8023675442）。2026-12-24 に、引く所を数え直して外した（どの項の needs にも無い） | open（withdrawn） | — | 未登録 | 未登録 |
