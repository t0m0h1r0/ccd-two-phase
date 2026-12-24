量：D_y = sum_q w_q u2(Phi(x_q)) - int u2 （単相、箱 2pi、Phi=滑らかな流れの中点則＝面積を保つ、タイル=旧い格子のセル、Gauss 8x8）
u2=-psi_x、psi_h=5 次エルミート（値・1 階・2 階が節点で厳密。CCD の区分多項式の型）、psi=cos y+eps sin x cos(y-pi/4)、eps=.3
紙：x の線での [d_x^2 u2] = -[psi_xxx] = -(h^3/60) psi_6x。帯の幅 d=tau*u1（符号つき）、求積点が帯に入らない時、
 D_y = 予測 (s) * h^2 tau^3/360 * int psi_6x u1^3 dxdy、符号は 1 行ごとに台本で導く（下の式: D=-sum J d^3/6, J=[d_x^2 u2]）
 => D_pred = +(h^2 tau^3/360) int psi_6x * u1^3, u1=psi_y。
線（値の前に固定）：tau=.01h、N=8,12,16,24。D/D_pred が終わりの 2 つで 0.8〜1.2。対照：eps の場を一様に平行移動（Phi=x+d 一定）なら |D| は丸め（<=1e-13）。
