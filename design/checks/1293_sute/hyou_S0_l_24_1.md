# S0_l_24_1：捨ての数（#1293）

歩の指定 K = 320、走りの終了の値 0、記録の済んだ歩 320、状態が一致した歩 n = 320、照らしの区分 通過
状態のファイル：違う 0、新しい側に無い 0、元に無い 0。歩の番号の抜け 0、数の照らしの破れ 0

| 走り | 版 | 点の数 | 数えた歩の数 | 行 | 呼び元 | 判定か参考か | 調べた数 | 調べた数が 0 の歩の数 | 捨てた数（寄せは、差が 0 でない数も） | 線を越えた数（浅い交点。参考） | 出た歩の数 | 大きさの最大 | 単位 | 照らしの破れ | 台本 3 つの版（kazoe980.py・hashiru980.sh・hyou980.py） |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | r3g.py 55（短い区間） | kn980.py:energy | 参考 | 196 | - | 96 | - | 1 | 6.661e-16 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | r3g.py 55（短い区間） | step_with_kn:step | 判定 | 62546 | 0 | 30546 | - | 320 | 8.882e-16 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | r2space.py 119（短い区間） | run980.py:first | 判定 | 206 | 0 | 36 | - | 1 | 5.551e-17 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | r2space.py 119（短い区間） | step_with_kn:step | 判定 | 125418 | 0 | 18751 | - | 320 | 5.551e-17 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 47（曲線の片。②と③で同じ数、足さない） | run980.py:first ← cell_points | 判定 | 128 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 47（曲線の片。②と③で同じ数、足さない） | step_with_kn:step ← cell_points | 判定 | 81920 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | r2space.py 200（弧長の行の短い片） | run980.py:first | 判定 | 80 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | r2space.py 200（弧長の行の短い片） | step_with_kn:step | 判定 | 51200 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 37（分けなかった浅い交点） | run980.py:first ← _curve_quad | 判定 | 199 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 37（分けなかった浅い交点） | run980.py:first ← cell_points | 参考 | 199 | - | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 37（分けなかった浅い交点） | run980.py:first ← curve_pieces | 判定 | 398 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 37（分けなかった浅い交点） | step_with_kn:step ← _curve_quad | 判定 | 127376 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 37（分けなかった浅い交点） | step_with_kn:step ← cell_points | 参考 | 127376 | - | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 37（分けなかった浅い交点） | step_with_kn:step ← curve_pieces | 判定 | 254752 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 39〜40（節点へ寄せた交点） | run980.py:first ← _curve_quad | 判定 | 199 | 0 | 4（差が 0 でない 2、片の内 1） | - | 1 | 5.551e-17 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 39〜40（節点へ寄せた交点） | run980.py:first ← cell_points | 参考 | 199 | - | 4（差が 0 でない 2、片の内 1） | - | 1 | 5.551e-17 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 39〜40（節点へ寄せた交点） | run980.py:first ← curve_pieces | 判定 | 398 | 0 | 8（差が 0 でない 4、片の内 2） | - | 1 | 5.551e-17 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 39〜40（節点へ寄せた交点） | step_with_kn:step ← _curve_quad | 判定 | 127376 | 0 | 2560（差が 0 でない 1280、片の内 640） | - | 320 | 5.551e-17 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 39〜40（節点へ寄せた交点） | step_with_kn:step ← cell_points | 参考 | 127376 | - | 2560（差が 0 でない 1280、片の内 640） | - | 320 | 5.551e-17 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | cut.py 39〜40（節点へ寄せた交点） | step_with_kn:step ← curve_pieces | 判定 | 254752 | 0 | 5120（差が 0 でない 2560、片の内 1280） | - | 320 | 5.551e-17 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| S0_l_24_1 | 7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9 | 64 | 321 | 印の付け違い：数えていない（定義と対照が要る） | - | - | - | - | - | - | - | - | - | - | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |

捨てた数は呼び出しごとの延べ（同じ区間を何度も数える）。`crossings` の調べた数は、単調片と走査した格子の値の組の数で、交点の数ではない。割合は言わない。
「調べた数が 0 の歩の数」は、行ごと（呼び元を合わせた判定の記録）の歩 1 からの数。

## 読み

- r3g.py 55（短い区間）：起きた（数 30546、出た歩 320、大きさの最大 8.882e-16）
- r2space.py 119（短い区間）：起きた（数 18787、出た歩 321、大きさの最大 5.551e-17）
- cut.py 47（曲線の片。②と③で同じ数、足さない）：起きない
- r2space.py 200（弧長の行の短い片）：起きない
- cut.py 37（分けなかった浅い交点）：起きない
- cut.py 39〜40（節点へ寄せた交点）：起きた（数 3846、出た歩 321、大きさの最大 5.551e-17）

- ① 短い区間の捨て：起きた
- ② 曲線の片の捨て：起きない
- ③ 長さの側の捨て：起きた

起きた。この走りには、187 の求積の条件や【仮 12】を字のとおりには当てられない（187 の 8 節、#978 の行 18 の字）。次数への効きは言わない。
起きた。この走りには 187 の定理の 4 次を言えない（#957 の字 A の外）。次数が落ちるとは言わない。
線 `1e-15`（助変数）は、助変数が 8 以上の所では働き得ない（倍精度の目盛り。格子 24 は `N_c = 16`）。この 0 は、近い 2 点が無い事の証拠ではない。

数えていない落とし：印の付け違い、`r3g.py` 35・42 行の近い点のまとめ、極値の虚部の篩い、内側の区間の飛ばし。
行 18 の限りのうち、3 つの捨てを見たと言えるのは、数えた 3 本（版・点の数）だけ。ほかの本は今の字のまま。数えた本にも、印の付け違いと上の数えていない落としは残る。
前の失敗した回が在れば、語に「前の失敗した回で捨てが見えた（理由）」を添える（主）。
