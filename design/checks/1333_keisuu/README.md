副：N 計算の副（#1333 の台本を書いた物）
枝：n/1333-keisuu
先に見た物：固定の紙 1333_kotei.md。src の start145.py（始めの S_BOX・S0 の元を含む）・nami_omoi980.py・nami980.py（頭と一部の行）・kotei980.py（一部）・kotei980.json・kotei_wb980.json。tree の crest/step の ba.py・curve.py・t4.py・a14.py、a4.py の grep の行。import に無いのに開いた物：env.sh の頭・envgate.py の頭・MANIFEST.json の頭。作業の場所 session-n の最上段の ls を 1 度（名前だけ見え、走りの置き場の中は開いていない）。η_m・重い滴の s の値、走りの記録は見ていない。

# #1333 の台本 keisuu1333.py

版：呼ぶ台本は dfb52b5f117d8023c27ee6a910149877f54c8acd（版の木の HEAD）の design/checks/980_dai。
台本は、まだ一度も流していない（構文の確かめも、していない）。

## 主が流す命令（台帳を通す。1 行目が手書きの確かめ、2 行目が本物）

    <python> -B <この枝>/design/checks/1333_keisuu/keisuu1333.py --kami <出>/kami1333.txt
    <python> -B <この枝>/design/checks/1333_keisuu/keisuu1333.py <版の木>/design/checks/980_dai <出>/kekka1333.txt

- --kami は 13 件。末尾が「否 0 件」で、終了の値が 0。numpy だけを読み、start145 などは読まない。
- crest/step は、1 つ目の引数から ../../../crest/step で取る。
- 出力のファイルが在る時、置き場が無い時は、計算の前に止まる。
- 本物は、固有の形を 12 回作る（組ごとに：始め 1、始めの替え 4、照らし 3 の 1）。時間は測っていない。
- 照らし 3 のほかで例外が出ると、出力を書かずに落ちる（語は出ない）。照らし 3 の例外は、その行に名を書いて続ける。

## 流す前に主がする事
- 紙の 1 節：走りの版と start145.py・nami_omoi980.py・kotei980.json・kotei_wb980.json の blob が同じかを git で照らす。副がしたのは、手元の 2 つの写しの 6 ファイルの cmp（全部同じ）だけ。走りの版との照らしは、していない。

## 環境の変数
格子の数などの変数は、置かなくてよい。読み込みの鎖（start145 → t4・curve → ba → a14 の前半、nami_omoi980 → nami980）を字で見た限り、os.environ・getenv を読む行は無い（grep で start145・nami_omoi980・nami980・ba・curve・t4・a14 を見た）。したがって、呼ぶ 2 つの関数の値に入る変数は無い。numpy・scipy の内側は見ていない。
台本は自分でスレッドの数を 1 にする（OMP・OPENBLAS・MKL）。
読み込みで ba.py が a14.py の前半を実行する（sympy の積分。ファイルは書かない。pickle を書く行は、切られる後半に在る）。venv に numpy・scipy・sympy の置き場が在る事だけを見た。

## 紙の字で決まらず、副が決めた所
1. ρ_直 の「各項の大きさの最大」：残りと同じく、m ≤ 23 の奇数の cos・sin の成分の大きさで取った（250 点の値の最大ではない）。項は system() の行の項（u_r の H・L、u_t の H・L、接線の応力の H・L、法線の応力の H・L と γ の項）。法線の応力の ρ_L s p と 2μ の分は分けない。行ごとに割り、4 行の最大を取る。
2. γ の項の u_r は、system() と同じく H の側。
3. cos と sin の成分は、4 行とも両方を見る。
4. (B) の良い側で、前の条件（2E0<1・2E0+E2<1・K0<1）が外れる時：「左 ≤ 右」と同じに「(B) の外」とした。
5. 語の字：表の升の字のまま（強調と逆引用符だけ外した）。外れの名は residual・rho_直・delta_s・Delta_2・sing[1]/sing[0]・根が始めから離れ過ぎ。
6. 2 節の条件が外れた組は、s・η・D・Δ などを書くが、3 節の式は計算しない。
7. 始めを替えた 4 回の residual は、記録に書くだけで条件にしない。
8. 軽い滴の rL、重い滴の rH は、json の rho_omoi ÷ 1000（紙の固定の数 1/1000）。紙の字の引数と等しい事を assert する。
9. |U| は √1.8（json の B.U と照らす）。T は記録だけ（式に入らない）。

## 言えない事
- 値は何も出していない。--kami の期待の語は手で見積もった物で、流して確かめていない。
- 出る数は保証つきではない（倍精度）。
