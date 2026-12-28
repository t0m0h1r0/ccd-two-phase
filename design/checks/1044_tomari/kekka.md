# #1044 の結果：`MA_h_36_2` が止まった訳の分け

副：N-1044-tomari（Opus、1 体）
枝：`n/1044-tomari`（基 main `f35a2fb3`。一覧と台本は `6d549163` のまま、1 字も替えていない）
先に見た物：`ICHIRAN.md` の頭の表のとおり（停止の訳の 1 行、ファイルの名と時刻、#842 の 8098919783・8089138810、#945 の紙）。分ける線は、記録を開く前に固定した。V 検証の「成る」は 8159649743。

## 結論
**語：⑤ ほか。** ①は、記録に在る欄では外れ無し。②③④は、隣の歩からの推しで、どれも「否」。**止まった 3 歩目の反復の列は、記録に無い。**
- 残る形は 2 つ：丸めより上の底に張り付いたか、1 度下がってから増えたか。どちらかと、その訳は、この記録では分けられない。**原因は書かない。**
- 1 本の事で、方式の一般の事ではない。M4 の語は付けない。

## 1. ①道具と環境：外れ無し（記録に在る欄では）
| 見た物 | 出た物 |
| --- | --- |
| `MA_h_36_1` との設定の違い | `name`・`pos`・`center`・`start_sha256` だけ（はずのとおり） |
| `MA_l_36_2` との設定の違い | `name`・`drop`・`r`・`rL`・`rH`・`WL` だけ（はずのとおり。始めの曲線の SHA-256 は同じ） |
| 環境変数 | 前者とは違い無し、後者とは `RHO` だけ |
| 停止の線 | 3 本で同じ。式と同じ（Θ は 3.23e-12） |
| 台本の SHA-256 | 17 個、3 本で同じで、走りの木 `d9b645a3` とも同じ |
| 途中からの続き | 3 本とも無い |
| 済みの 2 本の commit と `log` | commit はどちらも `d9b645a3`。`log` は、書かれた時の SHA-256 と同じ |

見えない物：NumPy・SciPy・BLAS の版、計算機の種類、頭の SHA-256 に無い台本 8 つ（`ICHIRAN.md` 6 節）。止まった本の行には、commit の欄が無い。

## 2. 同じ歩の Θ の反復（線 3.23e-12）
値は「写す前 → 1 回写した後」。終えた 8 歩 × 2 相の 16 列は、**全部が写し 1 回で線の内**に入った。

| 歩 | 走り | 滴の中 | 滴の外 | 大きい方 ÷ 線 |
| --- | --- | --- | --- | --- |
| 1 | `MA_h_36_2`（止まった本） | 6.74e-07 → 1.00e-12 | 5.45e-07 → 6.64e-13 | .310 |
| 1 | `MA_h_36_1` | 5.18e-07 → 2.40e-12 | 5.47e-07 → 6.12e-13 | .742 |
| 1 | `MA_l_36_2` | 5.93e-07 → 6.67e-13 | 8.86e-07 → 1.91e-12 | .591 |
| 2 | `MA_h_36_2`（止まった本） | 7.25e-07 → 1.80e-12 | 5.17e-07 → 7.68e-13 | .557 |
| 2 | `MA_h_36_1` | 6.89e-07 → 1.94e-12 | 5.20e-07 → 4.97e-13 | .599 |
| 2 | `MA_l_36_2` | 5.61e-07 → 5.66e-13 | 9.54e-07 → 1.94e-12 | .598 |
| **3** | **`MA_h_36_2`（止まった本）** | **列は無い。6 回写した後の値が 1.23e-11（どちらの相かは記録に無い）** | | **3.81** |
| 3 | `MA_h_36_1` | 5.69e-07 → 6.42e-13 | 4.58e-07 → 4.45e-13 | .198 |
| 3 | `MA_l_36_2` | 5.35e-07 → 4.82e-13 | 5.34e-07 → 8.68e-13 | .268 |

ほかの反復（曲線・解き・中点の写し）は、終えた 8 歩で全部が線の内。曲線の Newton は 2 回、中点の写しは 5 回と 6 回で、3 本とも同じ。
止まった本の 1・2 歩目に、比べる 2 本より大きい残りは見えない（÷線は .310・.557、比べる 2 本は .591〜.742）。

## 3. ②③④の根拠の欄（`ICHIRAN.md` 3 節の線のまま）
| 語 | 判じ | 数 | 限り |
| --- | --- | --- | --- |
| ② 減り続ける途中 | 否 | 16 列とも、1 回の写しで 1.23e-11 より下（線は 2 回まで） | 3 歩目だけ急に遅くなった場合は、見えない |
| ③ 丸めの底 | 否 | 終わりの値の最小 ÷ 止まった値 ＝ .0362（線は .1 以下） | 「丸めの大きさは歩で 1 桁も替わらない」と置いた |
| ④ 発散 | 否 | 1.23e-11 は、止まった本の写す前の最小 5.17e-07 の約 4 万分の 1（線は 1/10 以下） | 始めより大きくはなっていない、まで。下がった後に増えたかは見えない |

回数の限り（6 回）には当たっている。これは台本から成る事で、②の「途中だったか」とは別。

## 4. #842 の 128 点の止まった走りと、同じ形か（公開済みの記録で 1 行）
**見える所は同じ形（どちらも Θ だけが、始めの数歩で、線の約 3〜4 倍で止まった：3.81 倍と、128 点の 3.7 倍・2.9 倍）だが、列の形まで同じかは言えない（この本の 3 歩目の列が無い）。違う設定：1 区間の標本はこの本が 64 点、粘性比は 1（あちらは 100）、問題も別。** 引いた元：#842 の 8098919783（格子 36 は 1 歩目、24 は 4 歩目）。

## 5. 一番安い判別の試験（1 つ。**流していない**。流すには許しが要る）
**残っている `s_002` から、3 歩目を 1 度だけ計算し、Θ の列を相ごと・写しごとに書き出す。標本は 1 区間 64・128・256 点の 3 通り。** Θ の前までの計算は標本の数を使わないので、3 通りは同じ隙間から始まる。歩は先へ進めず、書くのは Θ の列だけ。

| 出た形 | 読み |
| --- | --- |
| 64 点で 1.23e-11 が再び出ない | ①へ戻る（記録に無い環境の違い） |
| 64 点の列が 1〜2 回で底に着き、底が 128・256 点で下がる | 標本の底 |
| 底が標本の数で替わらない | 標本の底ではない（面積の残りなど、別の訳） |
| 64 点の列が 6 回めまで毎回 1/2 以下に減っている | ② |

費用の見込み：1 歩は約 18 秒（状態のファイルの時刻の差）なので、3 通りで約 .02 コア時間。線の数（底の比など）は、流す前に別に固定する。

## 6. 自分で確かめた所と、読んだだけの所
- 自分で出した：1〜3 節の数（下の命令を、台帳の名 `N-1044-hiraku` で 1 回。2026-12-28 18:09 UTC）。2 人目はまだ。
- 読んだだけ：4 節の #842 の値、「Θ の前までは標本の数を使わない」（`r3r_d.py` 30〜56 行の字）。

```
python -I hiraku1044.py <段 2 の OUT> --tree <走りの木 d9b645a3>
```

## 7. 言えない事
- 止まった訳そのもの。3 歩目の列、止まった相、途中の一番小さい値は、記録に無い。
- 流し直すか、設定をどうするか（この票の外）。

## 8. 台本の出力（そのまま）
開いた欄は、これで全部。3 列は `MA_h_36_2`｜`MA_h_36_1`｜`MA_l_36_2` の順。
```
== 1. 入力・設定・版
head.name：MA_h_36_2｜MA_h_36_1｜MA_l_36_2
head.kind：MA｜MA｜MA
head.drop：h｜h｜l
head.pos：2｜1｜2
head.hyou：2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7｜2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7｜2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7
head.ten：64｜64｜64
head.kn：True｜True｜True
head.N：36｜36｜36
head.Nc：24｜24｜24
head.M：720｜720｜720
head.r：0.001｜0.001｜1000.0
head.rL：1.0｜1.0｜0.001
head.rH：0.001｜0.001｜1.0
head.muL：0.01｜0.01｜0.01
head.muH：0.01｜0.01｜0.01
head.theta：0.08｜0.08｜0.08
head.NTH：1536｜1536｜1536
head.WT：mass｜mass｜mass
head.WL：0.999000999000999｜0.999000999000999｜0.0009990009990009992
head.SGM：0.1｜0.1｜0.1
head.R：0.26｜0.26｜0.26
head.center：[0.5086111111111111, 0.5047222222222222]｜[0.5, 0.5]｜[0.5086111111111111, 0.5047222222222222]
head.T：1.0｜1.0｜1.0
head.tau：0.001388888888888889｜0.001388888888888889｜0.001388888888888889
head.force：False｜False｜False
head.load：False｜False｜False
head.CQ：0.01｜0.01｜0.01
head.DEEP：0｜0｜0
head.start_sha256：39791d21463dd71ab85eff6900bdb9f399c0dda2a944c43f770f0fee05ae5a3b｜7c672c68984221d6ff7abd79f6195f81f64166918a5779e055b2988d97e99721｜39791d21463dd71ab85eff6900bdb9f399c0dda2a944c43f770f0fee05ae5a3b
台本 fastA.py：8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380
台本 fastpy.py：e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6
台本 kn980.py：3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a
台本 kotei980.json：debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d
台本 kotei980.py：28ec013501235118cbc9b2ce59ba96e744a27ca6466efe943f0c7322e9df3d6e
台本 mondai980.py：a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d
台本 nami980.py：00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd
台本 r2move.py：29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c
台本 r2space.py：6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412
台本 r3g.py：d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536
台本 r3o2.py：1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b
台本 r3r_d.py：1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb
台本 r3t.py：d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0
台本 run980.py：62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a
台本 start145.py：234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505
台本 stop.py：fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709
台本 theta.py：521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a
env.values.BLK：unset｜unset｜unset
env.values.CASE：tgs｜tgs｜tgs
env.values.CASE3：unset｜unset｜unset
env.values.CQ：unset｜unset｜unset
env.values.CREST_STEP：unset｜unset｜unset
env.values.CREST_STOP：unset｜unset｜unset
env.values.CTRL：unset｜unset｜unset
env.values.DEEP：unset｜unset｜unset
env.values.DIAG：unset｜unset｜unset
env.values.EXT：unset｜unset｜unset
env.values.FCURVE：unset｜unset｜unset
env.values.FINALPROJ：ne｜ne｜ne
env.values.FQ：unset｜unset｜unset
env.values.FV：unset｜unset｜unset
env.values.LS：unset｜unset｜unset
env.values.M：720｜720｜720
env.values.MUL：unset｜unset｜unset
env.values.N：36｜36｜36
env.values.NC：24｜24｜24
env.values.NG：unset｜unset｜unset
env.values.NGCT：24｜24｜24
env.values.NGQ：12｜12｜12
env.values.NONORMAL：unset｜unset｜unset
env.values.NST：unset｜unset｜unset
env.values.NTH：1536｜1536｜1536
env.values.OFF：unset｜unset｜unset
env.values.OMP_NUM_THREADS：1｜1｜1
env.values.OPENBLAS_NUM_THREADS：1｜1｜1
env.values.PAD：1｜1｜1
env.values.PLACE：unset｜unset｜unset
env.values.Q0：unset｜unset｜unset
env.values.QF：unset｜unset｜unset
env.values.R2DROPN：1｜1｜1
env.values.R2ETA：0｜0｜0
env.values.R2SEED：unset｜unset｜unset
env.values.RHO：0.001｜0.001｜1000.0
env.values.RV：1.0｜1.0｜1.0
env.values.SG：unset｜unset｜unset
env.values.SGM：unset｜unset｜unset
env.values.SHIFT：0｜0｜0
env.values.STIFFREC：unset｜unset｜unset
env.values.SWAP：unset｜unset｜unset
env.values.TAG：unset｜unset｜unset
env.values.TH：unset｜unset｜unset
env.values.UDIR：unset｜unset｜unset
env.values.UPRIME：unset｜unset｜unset
env.values.WT：mass｜mass｜mass
env.values.XCROSS：1｜1｜1
head の違い MA_h_36_2・MA_h_36_1：['center', 'name', 'pos', 'start_sha256']（作りから違うはず：['center', 'name', 'pos', 'start_sha256']）
env.values の違い MA_h_36_2・MA_h_36_1：[]（はず：[]）
env.case の違い MA_h_36_2・MA_h_36_1：[]（はず：[]）
head の違い MA_h_36_2・MA_l_36_2：['WL', 'drop', 'name', 'r', 'rH', 'rL']（作りから違うはず：['WL', 'drop', 'name', 'r', 'rH', 'rL']）
env.values の違い MA_h_36_2・MA_l_36_2：['RHO']（はず：['RHO']）
env.case の違い MA_h_36_2・MA_l_36_2：['RHO']（はず：['RHO']）
lines：curve=2.60e-14 solve=8.27e-12 theta=3.23e-12 map=8.90e-16　式と同じ
台本の SHA-256：17 個、木と違う物 []
途中からの続き MA_h_36_2：[]
途中からの続き MA_h_36_1：[]
途中からの続き MA_l_36_2：[]
木の commit（MA_h_36_1・MA_l_36_2 の出口の記録）：['d9b645a3293e7c3847b9e080009188883f1d69bc']。MA_h_36_2 の行には、作りから無い
出口の記録 MA_h_36_2：{'kekka': '外れ', 'wake': {'kata': 'RuntimeError', 'koumoku': 'theta', 'atai': 1.23e-11, 'sen': 3.23e-12, 'N': 36}}
出口の記録 MA_h_36_1：{'kekka': '済み', 'steps': 720, 'commit': 'd9b645a3293e7c3847b9e080009188883f1d69bc', 'log_sha256': 'bd86778bd9d95afa311854bfc2e38d014b5163b58285d444f7986faf30007cc8'}　log は、書かれた時のまま
出口の記録 MA_l_36_2：{'kekka': '済み', 'steps': 720, 'commit': 'd9b645a3293e7c3847b9e080009188883f1d69bc', 'log_sha256': 'c0e1ecef2cb8c3b2eafb88d2e31950e71fddf05e287c3e5fe66361be1342e701'}　log は、書かれた時のまま
①の外れ：無し（記録に在る欄では）
== 2. 止まった行
歩 3：{'kata': 'RuntimeError', 'koumoku': 'theta', 'atai': 1.23e-11, 'sen': 3.23e-12, 'N': 36}
== 3. 同じ歩の反復（÷線 は、終わりの値）
歩 1 MA_h_36_2：theta（L（滴の中）、H（外）の順） [[6.74e-07, 1.00e-12], [5.45e-07, 6.64e-13]]（回数 [1, 1]、÷線 0.310）｜curve 5.66e-15（列 [2.55e-06, 5.66e-15]、its 2）｜solve 6.63e-16｜map 1.11e-16（回数 [5, 6]）
歩 1 MA_h_36_1：theta（L（滴の中）、H（外）の順） [[5.18e-07, 2.40e-12], [5.47e-07, 6.12e-13]]（回数 [1, 1]、÷線 0.742）｜curve 6.33e-15（列 [2.55e-06, 6.33e-15]、its 2）｜solve 5.11e-16｜map 1.11e-16（回数 [5, 6]）
歩 1 MA_l_36_2：theta（L（滴の中）、H（外）の順） [[5.93e-07, 6.67e-13], [8.86e-07, 1.91e-12]]（回数 [1, 1]、÷線 0.591）｜curve 6.44e-15（列 [2.50e-06, 6.33e-15]、its 2）｜solve 6.75e-16｜map 2.22e-16（回数 [5, 6]）
歩 2 MA_h_36_2：theta（L（滴の中）、H（外）の順） [[7.25e-07, 1.80e-12], [5.17e-07, 7.68e-13]]（回数 [1, 1]、÷線 0.557）｜curve 6.66e-15（列 [2.61e-06, 6.66e-15]、its 2）｜solve 5.21e-16｜map 3.33e-16（回数 [5, 6]）
歩 2 MA_h_36_1：theta（L（滴の中）、H（外）の順） [[6.89e-07, 1.94e-12], [5.20e-07, 4.97e-13]]（回数 [1, 1]、÷線 0.599）｜curve 7.22e-15（列 [2.61e-06, 7.22e-15]、its 2）｜solve 9.35e-16｜map 3.33e-16（回数 [5, 6]）
歩 2 MA_l_36_2：theta（L（滴の中）、H（外）の順） [[5.61e-07, 5.66e-13], [9.54e-07, 1.94e-12]]（回数 [1, 1]、÷線 0.598）｜curve 6.22e-15（列 [2.57e-06, 6.22e-15]、its 2）｜solve 5.26e-16｜map 5.55e-16（回数 [5, 6]）
歩 3 MA_h_36_2：記録が無い
歩 3 MA_h_36_1：theta（L（滴の中）、H（外）の順） [[5.69e-07, 6.42e-13], [4.58e-07, 4.45e-13]]（回数 [1, 1]、÷線 0.198）｜curve 6.44e-15（列 [2.67e-06, 6.55e-15]、its 2）｜solve 6.62e-16｜map 3.33e-16（回数 [5, 6]）
歩 3 MA_l_36_2：theta（L（滴の中）、H（外）の順） [[5.35e-07, 4.82e-13], [5.34e-07, 8.68e-13]]（回数 [1, 1]、÷線 0.268）｜curve 7.33e-15（列 [2.62e-06, 7.33e-15]、its 2）｜solve 7.33e-16｜map 3.33e-16（回数 [5, 6]）
== 4. 分け
止まった値 ÷ 線 = 3.81。② 否（v の高さを過ぎるまでの回数の最大 1）／③ の「丸めの底」 否（同じ格子の終わりの値の最小 ÷ v = 3.62e-02）／④ 否
語：⑤ ほか（①は記録に在る欄では否、②③④は隣の歩からの推しで否。残るのは、丸めより上の底に張り付いたか、1 度下がってから増えたか。どちらかと、その訳は分けられない）
```
