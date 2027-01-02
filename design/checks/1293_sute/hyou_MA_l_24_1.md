# MA_l_24_1：捨ての数（#1293）

歩の指定 K = 320、走りの終了の値 137、記録の済んだ歩 161、状態が一致した歩 n = 161、照らしの区分 ②
状態のファイル：違う 0、新しい側に無い 318、元に無い 0。歩の番号の抜け 0、数の照らしの破れ 0

| 走り | 版 | 点の数 | 数えた歩の数 | 行 | 呼び元 | 判定か参考か | 調べた数 | 調べた数が 0 の歩の数 | 捨てた数（寄せは、差が 0 でない数も） | 線を越えた数（浅い交点。参考） | 出た歩の数 | 大きさの最大 | 単位 | 照らしの破れ | 台本 3 つの版（kazoe980.py・hashiru980.sh・hyou980.py） |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | r3g.py 55（短い区間） | mondai980.py:make | 参考 | 215 | - | 70 | - | 1 | 2.220e-16 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | r3g.py 55（短い区間） | run980.py:first | 判定 | 215 | 0 | 70 | - | 1 | 2.220e-16 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | r3g.py 55（短い区間） | step_with_kn:step | 判定 | 35215 | 0 | 11478 | - | 161 | 3.331e-16 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | r2space.py 119（短い区間） | run980.py:first | 判定 | 200 | 0 | 16 | - | 1 | 5.551e-17 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | r2space.py 119（短い区間） | step_with_kn:step | 判定 | 67685 | 0 | 7927 | - | 161 | 5.551e-17 | 箱の座標の幅 | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 47（曲線の片。②と③で同じ数、足さない） | run980.py:first ← cell_points | 判定 | 130 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 47（曲線の片。②と③で同じ数、足さない） | step_with_kn:step ← cell_points | 判定 | 42284 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | r2space.py 200（弧長の行の短い片） | run980.py:first | 判定 | 81 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | r2space.py 200（弧長の行の短い片） | step_with_kn:step | 判定 | 26294 | 0 | 0 | - | 0 | 0.000e+00 | 助変数の長さ | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 37（分けなかった浅い交点） | run980.py:first ← _curve_quad | 判定 | 193 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 37（分けなかった浅い交点） | run980.py:first ← cell_points | 参考 | 193 | - | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 37（分けなかった浅い交点） | run980.py:first ← curve_pieces | 判定 | 386 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 37（分けなかった浅い交点） | step_with_kn:step ← _curve_quad | 判定 | 62358 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 37（分けなかった浅い交点） | step_with_kn:step ← cell_points | 参考 | 62358 | - | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 37（分けなかった浅い交点） | step_with_kn:step ← curve_pieces | 判定 | 124716 | 0 | 0 | 0 | 0 | 0.000e+00 | 線と端の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 39〜40（節点へ寄せた交点） | run980.py:first ← _curve_quad | 判定 | 193 | 0 | 1（差が 0 でない 0、片の内 0） | - | 1 | 0.000e+00 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 39〜40（節点へ寄せた交点） | run980.py:first ← cell_points | 参考 | 193 | - | 1（差が 0 でない 0、片の内 0） | - | 1 | 0.000e+00 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 39〜40（節点へ寄せた交点） | run980.py:first ← curve_pieces | 判定 | 386 | 0 | 2（差が 0 でない 0、片の内 0） | - | 1 | 0.000e+00 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 39〜40（節点へ寄せた交点） | step_with_kn:step ← _curve_quad | 判定 | 62358 | 0 | 0（差が 0 でない 0、片の内 0） | - | 0 | 0.000e+00 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 39〜40（節点へ寄せた交点） | step_with_kn:step ← cell_points | 参考 | 62358 | - | 0（差が 0 でない 0、片の内 0） | - | 0 | 0.000e+00 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | cut.py 39〜40（節点へ寄せた交点） | step_with_kn:step ← curve_pieces | 判定 | 124716 | 0 | 0（差が 0 でない 0、片の内 0） | - | 0 | 0.000e+00 | 線と節点の値の差（箱の座標） | 0 | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |
| MA_l_24_1 | 242c7efd8fe4379ca98ec1edf45500895c6a62a0 | 256 | 162 | 印の付け違い：数えていない（定義と対照が要る） | - | - | - | - | - | - | - | - | - | - | a375c6c5c53096c8e04b4b3fedcbba6153b13a37・5e16af59195b41f4dafce5af5cb2f124a49c90d7・5e16af59195b41f4dafce5af5cb2f124a49c90d7 |

捨てた数は呼び出しごとの延べ（同じ区間を何度も数える）。`crossings` の調べた数は、単調片と走査した格子の値の組の数で、交点の数ではない。割合は言わない。
「調べた数が 0 の歩の数」は、行ごと（呼び元を合わせた判定の記録）の歩 1 からの数。

## 読み

数えていない（歩 161 まで状態は一致）

在った（歩 161 までの照らしが通った分）
- r3g.py 55（短い区間）：起きた（数 11548、出た歩 162、大きさの最大 3.331e-16）（歩 161 まで）
- r2space.py 119（短い区間）：起きた（数 7943、出た歩 162、大きさの最大 5.551e-17）（歩 161 まで）
起きた。この走りには、187 の求積の条件や【仮 12】を字のとおりには当てられない（187 の 8 節、#978 の行 18 の字）。次数への効きは言わない。（歩 161 まで）

### 失敗の記録（走りの全部の記録。一致した歩より後の分を含む）
- r3g.py 55（短い区間）（判定の記録）：11548
- r3g.py 55（短い区間）（参考の記録）：70
- r2space.py 119（短い区間）（判定の記録）：7943
- cut.py 39〜40（節点へ寄せた交点）（判定の記録）：3（差が 0 でない寄せ 0）
- cut.py 39〜40（節点へ寄せた交点）（参考の記録）：1（差が 0 でない寄せ 0）

数えていない落とし：印の付け違い、`r3g.py` 35・42 行の近い点のまとめ、極値の虚部の篩い、内側の区間の飛ばし。
行 18 の限りのうち、3 つの捨てを見たと言えるのは、数えた 3 本（版・点の数）だけ。ほかの本は今の字のまま。数えた本にも、印の付け違いと上の数えていない落としは残る。
前の失敗した回が在れば、語に「前の失敗した回で捨てが見えた（理由）」を添える（主）。
