副：N 計算の副（1 問：#980 の系の走りの記録に在る欄の名の一覧）
枝：n/1352-lambda-ran（主 N が置いた）
先に見た物：渡し watashi_ranmei.md（値のファイル・log・npz・json は開いていない）

# #980 の系の走りの記録：欄の名の一覧

読んだ版：7b53d457（台本）。origin/main の crest/step は 7b53d457 と差が無く、MANIFEST.json も同じ。何も流していない。値は書いていない。

## 結論

1. log の欄のうち、run980.py・kn980.py・stop.py で名が決まる物は下の表のとおり。
2. 歩の欄のうち `m`（D.meas の戻り）と `inf`（T3.step の戻り）の大部分は、**除いた台本の中で決まる**（ここでは言えない）。一部の名は、読んだ側の台本の字に出る（表の「読み手の字」）。
3. st_kkk.npz の欄は `cm`・`ym`（読み手 ts_gate.py:15 の字）。書く側は、読んだ台本には見つからない。
4. V1〜V11 で、名が字で対応するのは V4 の前半（門の記録の `grad`・`grad_y0`）だけ。V9 の Korn の比と V8 の 𝓔 は、読んだ所に無い・言えない。ほかは言えない（下の節）。
5. W・B・G7 の組の走りは**見ていない**。

## 略号

- run／kn／gate／bn／dan＝design/checks/980_dai/ の run980.py／kn980.py／gate980.py／bn980.py／dan980.py
- stop／tsg＝crest/step/setups/stop_tau_h4/ の stop.py／ts_gate.py
- envg＝crest/step/envgate.py
- 除いた 4 本＝r3r_d.py・r3t.py・r2move.py・r3o2.py

## log（1 行 1 個の JSON）

### 走りごと（始め・終わり・再開）

| ファイル | 欄の名 | 何の量か（台本の字から） | 歩ごと／走りごと | 行 |
|---|---|---|---|---|
| log | head.{name, kind, drop, pos} | 走りの名と、名から分けた形・滴・位置 | 走りごと | run:60 |
| log | head.{kazu{file,sha256}, hyou, notes, ten} | 試しの数のファイル、固定の表の値、問題の側の注（中身は見ていない）、NTH//NC | 走りごと | run:60 |
| log | head.{kn, U, N, Nc, M, r, rL, rH, muL, muH, theta, NTH, WT, WL, SGM, R, center, T, tau} | 足しの有無、U、格子・歩の数、密度比・密度・粘性、θ、求積の点の数、重みの型、表面張力、半径、中心、終わりの時刻、刻み | 走りごと | run:60 |
| log | head.{force, load, CQ, DEEP, start_sha256, sha256} | 力の有無、波の荷重の有無、停止の線の係数、床の試しの旗、始めの係数と台本の SHA-256 | 走りごと | run:60 |
| log | lines.{curve, solve, theta, map}, CQ | 停止の線 | 走りごと | run:62、stop:8 |
| log | resumed | 再開した時の最後の歩 | 再開ごと | run:64 |
| log | died, why | 止まった歩と訳 | 止まった時 | run:72, 74 |
| log | done または paused, secs, cpu, peak_GB, E_next | 終わり／中断、経過と CPU の秒、最大のメモリ、次の歩が使う点での E_before（u' の分も。2 個の組） | 走りごと | run:75、kn:31 以下 |

### 歩ごと（rec）

k=0 の行は k・`m`・`more` だけ（cells は無い）。

| ファイル | 欄の名 | 何の量か | 歩ごと／走りごと | 行 |
|---|---|---|---|---|
| log | k, cells | 歩の番号、箱の中でずらした升の数（累計） | 歩ごと | run:62, 71 |
| log | stop.{curve_it, curve} | 曲線の反復の変化（curve_it は反復ごとの列）と、最後の値 | 歩ごと | stop:15, 16 |
| log | stop.solve | 解の残差の双対の質量ノルム（呼びの最大） | 歩ごと | stop:26、run:71 |
| log | stop.{theta_it, theta} | Θ の反復ごとの値（列）と、max\|e_n\| | 歩ごと | stop:30 |
| log | stop.map | 中点の写しの最後の変化 | 歩ごと | stop:34 |
| log | umax_L, umax_H, dumax_L, dumax_H | 相ごとの最大の速さ \|u\| と \|u−U\| | 歩ごと | run:37 |
| log | u_rho, kin_U, surf_U, n_own | \|u\|_ρ、(1/2)∫ρ\|u−U\|²、σ(L−L_0)、自分の点の数の 2 倍 | 歩ごと | run:38 |
| log | dG, dw_L, dw_H（波の走りだけ） | 答えの界面との差の最大、相ごとの速度の L2 の比の差 | 歩ごと | run:39-41 |
| log | step_secs, step_cpu, resid | 1 歩の経過と CPU の秒、D.RESID の最大（中身は除いた台本。patch_sparse.py を使う時は別） | 歩ごと | run:69, 70 |
| log | smin_all | 空間ごとの smin_rel（特異値の最小/最大。作る所は除いた台本の中） | 歩ごと | run:71 |
| log | W_kappa | θ・max\|曲率\| | 歩ごと | run:71 |
| log | rss_GB, secs | 最大のメモリ、走りの始めからの秒 | 歩ごと | run:71 |
| log | E, area, mass_L, mass_H（`m`） | 名は読み手の字（run・dan）。何の量かは除いた台本の中で決まる（mass_L/area の比を 1 と照らす字は在る） | 歩ごと | run:72、dan:61 |
| log | bad_w（`inf`） | 名は読み手の字（外れた点の印として止める）。作る所は除いた台本の中 | 歩ごと | run:72 |
| log | E_step（中に visc）, work, dsurf, q_mid, q_end（`inf`） | 名は読み手の字。何の量かは除いた台本の中で決まる | 歩ごと | dan:61 以下（YO1・need） |
| log | `m`・`inf` のほかの欄 | 除いた台本の中で決まる（ここでは言えない）。入れ物は歩の記録の一部 | 歩ごと | run:62, 69-71 |

### 歩ごと：rec の kn（kn980 の足し。`--nashi` の走りには無い）

| ファイル | 欄の名 | 何の量か（r_s＝終わりの曲線の力の残り、r_e＝終わりの射影の残り） | 歩ごと／走りごと | 行 |
|---|---|---|---|---|
| log | kn.work_s, kn.work_e | ym·r_s、y1·r_e | 歩ごと | kn:26 |
| log | kn.dual_s, kn.dual_e | r_s・r_e の密度の重みの質量の双対ノルム | 歩ごと | kn:26 |
| log | kn.abs_work_s, kn.abs_work_e | 成分の絶対値の和 | 歩ごと | kn:26 |
| log | kn.drop, kn.before, kn.after | 密度の重みの二乗の和の半分：drop は tg−B1 y1、before は歩の始めの値 V0＝B0 y0、after は終わりの値 V1＝B1 y1 | 歩ごと | kn:26 |
| log | kn.dA, kn.mu, kn.L0, kn.L1, kn.sg | 面積の差、dm·g/(nm·dm)、前後の曲線の長さ、表面張力 | 歩ごと | kn:26 |
| log | kn.abs_visc, kn.abs_force | tau·\|ym\|ᵀ\|A\|\|ym\|、2Σ\|F·ym\| | 歩ごと | kn:26 |
| log | kn.n_pts, kn.n_curve, kn.ndof | 点の数、曲線の点の数、自由度の数（2 個） | 歩ごと | kn:26 |
| log | kn.U, kn.work_s_U, kn.work_e_U, kn.sum_s_U, kn.sum_e_U, kn.before_U, kn.after_U | 線 12 の分（U が 0 でなく、力が 0 の時だけ） | 歩ごと | kn:29 |
| log | kn.secs, kn.cpu, kn.rss_up_GB | 足しの費用 | 歩ごと | kn:30 |

## 保存した状態

| ファイル | 欄の名 | 何の量か | 歩ごと／走りごと | 行 |
|---|---|---|---|---|
| s_kkk.npz（k=0 を含む） | c1, y1, cells | 曲線の係数、速度の係数、ずらした升の数 | 歩ごと | run:62, 70 |
| st_kkk.npz | cm, ym | 段の曲線の係数と速度の係数（名と使い方は読み手の字）。書く所は読んだ台本に見つからない（run は道を渡すだけ） | 歩ごと | run:68、tsg:15 |

## deguchi.json（2 種類。dan980 が書く）

| ファイル | 欄の名 | 何の量か | 歩ごと／走りごと | 行 |
|---|---|---|---|---|
| dan1/組の名/deguchi.json | name, hajime, owari, steps | 組の名、始めと終わりの時刻、歩の数 | 走りごと | dan:94 |
| 同 | core_h, GB, cells | CPU のコア時間、最大のメモリ、最後の cells | 走りごと | dan:94 |
| 同 | yuugen_de_nai_ran, log_sha256, gate_sha256, commit | 有限でない数の在る欄の名、log と門の記録の SHA-256、木の commit | 走りごと | dan:94 |
| OUT/deguchi.json | utc, commit, hyou, sumi, hazure, NOT_RUN | 時刻、commit、固定の表の値、済み・外れ・流していない組 | 束（1 回の dan）ごと | dan:105 |
| 同 | tometa_kami, matsu, core_h_run, mitsumori_ni_taisuru_hi, tsugi | 止めた紙と訳、待ちの訳、コア時間、見積もりとの比、次の扱い | 束ごと | dan:105 |

## run980.env.json（走りの置き場の横の DIR.run980.env.json）

envg を通して流した時の記録。go980.sh は読んでいないので、通していることは確かめていない。

| ファイル | 欄の名 | 何の量か | 歩ごと／走りごと | 行 |
|---|---|---|---|---|
| run980.env.json | script, case | 流した台本の名、わざと変えた値 | 走りごと | envg:42, 26 |
| 同 | values.{NGQ, NGCT, CASE, WT, PAD, XCROSS, R2DROPN, FINALPROJ, R2ETA, RV, RHO, SHIFT} | 値が決められた環境の変数 | 走りごと | envg:6 |
| 同 | values.{CQ, DEEP, TH, SGM, NG, NONORMAL, FQ, FV, LS, SG, MUL, OFF, UDIR, R2SEED, STIFFREC, EXT, FCURVE, SWAP, Q0, QF, NST, TAG, CASE3, PLACE, UPRIME, CTRL, CREST_STEP, CREST_STOP, DIAG, BLK} | 置かないことが決まりの変数 | 走りごと | envg:8 |
| 同 | values.{N, NC, M, NTH, OMP_NUM_THREADS, OPENBLAS_NUM_THREADS} | 格子・歩の数・スレッドの数 | 走りごと | envg:9, 10, 26 |

## 門の記録 gate.jsonl（票の 5 つの記録の外。下の節で使う）

歩 1・10・20…（か名指した歩）だけ（gate:28）。1 行 1 歩。欄は tsg の one() の字。

| ファイル | 欄の名 | 何の量か（tsg の字と頭の注） | 歩ごと／走りごと | 行 |
|---|---|---|---|---|
| gate.jsonl | k | 歩 | 歩ごと（選んだ歩） | tsg:15 |
| 同 | grad, grad_y0 | (τ/2)max\|∇P_m y_n\|（段の空間の点、両相）、(τ/2)max\|∇y0\| | 同 | tsg:16 |
| 同 | q, m, eta | 段の残差：質量の双対ノルム、並進の 2 成分、粘性の形の双対ノルム | 同 | tsg:19, 20 |
| 同 | kappa | 拘束の残りを持つ場の最小の質量ノルム（段・終わりの 2 個） | 同 | tsg:21 |
| 同 | s, st, area | 曲線の式の残差（s は sqrt(γ)\|d_s(δ·n)\|＋\|δ·n\|、st は δ·t の H1。γ は表面張力、δ は曲線の差）、\|面積−A0\| | 同 | tsg:21 |
| 同 | gap, gapmax, omega | Θ の標本の間の像の曲線と新しい曲線の差（L2・最大、/τh⁴、相ごと）、写した点と中点の速度の移りとの差のノルム | 同 | tsg:22-25 |
| 同 | qend, W_kappa, ratio | 終わりの射影の残差、θ・max\|曲率\|、\|z'\|·N の最小と最大 | 同 | tsg:26 |

bn980 の出力（bn.json：name, B_N, L_minus, L_h, A, keta）は、S の組の走りごと（bn:末の行）。票の記録の外。

## V1〜V11（依頼の言い方のまま、字だけで照らした）

| 量 | 判定 | 欄の名と訳 |
|---|---|---|
| V1 K* の式の逆の大きさ 9 つ | 言えない | Kst は空間の中に在り、作る所は除いた 4 本の側。「9 つ」に当たる欄の名は読んだ所に無い |
| V2 4 つの配置の特異値の比と塊の径・階数 | 言えない | 近い候補は log の smin_all（smin_rel）。4 つの配置との対応は字で決まらない。塊の径・階数の名の欄は読んだ所に無い |
| V3 節点の間隔の比・隣との替わり・w×κ・離れた所との距離・またぐ回数 | 言えない | 近い候補は門の ratio（\|z'\|·N の最小・最大）と W_kappa（θ・max\|κ\|）。w＝θ か、間隔の定義が同じかは字で決まらない。ほかの 3 つの名の欄は読んだ所に無い |
| V4 前半 (τ/2)‖∇y‖_∞ | 記録に在る（門：grad, grad_y0） | 選んだ歩だけ。どちらの y を指すかは依頼の字では決まらない |
| V4 後半 段の縮みの率 | 言えない | 近い候補は stop.curve_it（反復ごとの変化の列）。「段の縮み」と同じかは字で決まらない |
| V5 写しごとの隙間と、繰り返しごとの隙間の比 | 言えない | 近い候補は門の gap・gapmax、log の stop.map・stop.theta_it。対応は字で決まらない |
| V6 h²N_替 と h·N_n（結びの表が替わる数） | 言えない | 表の替わりの数の欄は読んだ所に無い。表を作る所は除いた台本の中 |
| V7 射影の重みつきのノルム | 言えない | 近い候補は門の q・qend、log の kn.dual_s・kn.dual_e。対応は字で決まらない |
| V8 厳密解との差の量（h^{-2}𝓔 ほか） | 言えない | 波の走りは log の dG・dw_L・dw_H（答えとの差）。𝓔 に当たる名は読んだ所に無い。`m` の残りの欄は除いた台本の中 |
| V9 点の和・粘性・Korn の固有値の比 | 無い（読んだ所に）：Korn の固有値の比 | 点の和・粘性は kn.abs_visc などが候補だが対応は字で決まらない。tsg の頭の注は、eta に Korn の因子を含めないと書く |
| V10 間隔の式の 2 つの窓の定数 | 言えない | 対応する名の欄は読んだ所に無い |
| V11 R の 13 項 | 言えない | tsg の頭の注は門の量を「R の項（187 の 5.1）」と書く。13 項との 1 対 1 の対応は字で決まらない（187 は読んでいない） |

どの量も、「保存した状態から作れる」と字で言える物は無い。s_・st_ の係数から作るには、空間を作る台本（除いた 4 本の側）と量の定義が要る。

## ほかの組（W・B・G7・M4）

- M4：dan が S と M4 の組（MA_l・MA_h）を同じ go980.sh・run980 で流す字が在る（dan:DAN1 の定義と ippon）。道具の走りは dougu980.sh（見ていない）。
- W・B・G7：違う台本や版を使うかは、読んだ字からは分からない。**見ていない**。波の走りだけの欄（dG, dw_*）と、力が在る時に出ない欄（kn の *_U）が在ることは run・kn の字にある。

## 読んだ所と読んでいない所

- 読んだ：run・gate・bn・kn・dan の全体、stop・tsg・r3g.py・envg の全体（r3g.py の meas・step は、この走りの D.meas・T3.step ではないと見て表に入れていない。D と T3 の実体は除いた台本の側）、MANIFEST.json。
- 名指しの git grep だけ：crest/step のほかの .py（除いた 4 本と tests を外した一覧。呼ばれない setups/ の台本などの行も当たった）。stop_lines.py・patch_sparse.py は当たった行だけ。
- 読んでいない：除いた 4 本、go980.sh・gowb980.sh・run_w_light_dougu.sh、kotei980.py・mondai980.py・kumu980.py・dougu980.py・dougu980.sh・nami980.py・start145.py、fastA.py などの本文、走りの置き場の中の物、投稿、#979。
- 確かめた人数は 1（この副）。台本を流して欄の名を実物と照らしてはいない。
- 命令の外れ：票に挙がっていない git rev-parse・git diff --stat（版の照らし）と ls・cat・cut を使った。
