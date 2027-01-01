副：N 計算の副（1 問：ranmei.md に無い欄の名を、#980 の読みの台本が名指している名で足す）
枝：n/1352-lambda-ran（主 N が置いた）
先に見た物：渡し watashi_ranmei2.md・前の紙 ranmei.md・前の渡し watashi_ranmei.md（票の外）。値のファイル・log・npz・json は開いていない。git log の題に、読みの結果の短い語（線の内外・語の有無）が出た

# #980 の読みの台本が名指す欄の名（ranmei.md への足し）

## 結論

1. 足りなかった名は下の表の 7 行。中身の字が付くのは E_step の 2 つ、e_G、hajime.json の 2 つ。流れの相手で割る 6 つと状態の `t` は、字では何の量か決まらない。
2. **読みの台本は origin/main（80529c9f）に無い**。`v/980-…` の枝に在る。台本の道と版を固定した紙は**見つけていない**。読んだ版は「道の一覧で、そのファイルに触れた一番新しい commit」で、固定した版とは確かめていない（台本どうしが名指す SHA-256 は、下の所で合う）。渡す前に版の確かめが要る。
3. V1〜V11 で判定が変わる行は無い。
4. 段ごとの門の記録 gate.jsonl は、読みの台本では欄 `k` だけを読む。run980.env.json を読む行は、当てた字には無かった。

## 表

| 欄の名（どの記録のどの入れ物か） | どの台本の何行が読むか | 台本の字での意味 |
|---|---|---|
| log の rec.E_step.before、rec.E_step.after（前の紙は E_step の中の visc だけ） | yomi_b.py:313, 378, 385／yomi_b_dan3_256.py:317, 382／yomi_a_dan3.py:276-278／moto/yomi_a.py:269-271／moto/yomi_a2.py の ayumi_ran／yomi_b_dan2.py:196 の一覧 RAN | before は E_n^+（記録 n+1 の値。「K6 の furui」）、after は E_{n+1}^-（yomi_b.py:7、yomi_b_dan3_256.py:8） |
| log の rec.e_G | yomi_b.py:458-459／yomi_b_dan3_256.py:462-463（全部の歩に数が在る時だけ。記録） | 始めの曲線からの外れ。円からではないので、線には使わない |
| log の rec.e_L, rec.e_H, rec.st_L, rec.st_H, rec.st11_L, rec.st11_H | yomu_wla.py:115, 221（名の組 HAJIME_INF。有限でない数の分け先）／yomu_wh.py:111, 175 | 何の量かは字では決まらない。「流れの相手が 0 の問題では、割る数が 0 で、正しい走りでも毎歩 Infinity」 |
| log の head.notes.wb980 の下の wb980.py、nami_omoi980.py、kotei_wb980.json（W重・B。前の紙は head.notes まで） | yomu_wh.py:48, 127-128／wh の yomi.py:17, 196 | 走りの頭に書いた台本の SHA。流す版と照らす |
| s_kkk.npz・st_kkk.npz の `t` | yomi_s45_a.py:86-92（有限でなければ外して名を控える）／yomi_b_s45.py:155／yomi_b_s48.py:96-101 の全配列の見方 | 字では決まらない（「読みに使わない t なども」）。2 種のどちらに在るかも字では決まらない |
| 段の始めの記録 hajime.json の dan（前の紙の記録の外。段の OUT に在る） | yomi_s45_a.py:68-70／yomi_b_s45.py:77-81／yomi_s5_a.py:127-131／yomi_b_s5.py:70-74 | 段の番号 |
| 同 commit | yomi_s45_a.py:70／yomi_b_s45.py:82／yomi_s5_a.py:132／yomi_b_s5.py:75 | その段の走りの版 |

head.sha256 の下の鍵はファイル名。うち kotei980.json の値を読む行が在る（yomi_a_dan3.py:266 ほか）。名としては新しくないので表に入れていない。

## 前の紙の V1〜V11

判定が変わる行は無い。V8 の訳の「𝓔 に当たる名は読んだ所に無い」には 1 つ足す：G7 の台本 a は 𝓔′ を kn.before_U・surf_U・E_next[1] から組む（yomu_g7d2a.py:181-182）。V8 の 𝓔 と同じかは字で決まらないので、判定は「言えない」のまま。

## 読んだ台本と版

道は design/checks/ の下。括弧は commit と、中身の SHA-256 の頭 16 字。

| 組 | a | b |
|---|---|---|
| M4 段 3 | 980_yomi_a/yomi_a_dan3.py（cf97e0f1、6b3a1a7335d6ae65） | 980_yomi_b/yomi_b_dan3_256.py（ae88f26a、6e43a3c30efe6f8e） |
| S 段 4 | 980_s45_yomi_a/yomi_s45_a.py（dee1a9bc、8991c183f9136afd） | 980_s45_yomi_b/yomi_b_s45.py（402e0e13、d91b3d677ef513e7） |
| S 段 5 | 980_s5_yomi_a/yomi_s5_a.py（f5936255、e0d7d2e2c7b8c819） | 980_s5_yomi_b/yomi_b_s5.py（758bb388、1924bec541721fee） |
| G7 段 2 | 980_g7d2_yomi_a/yomu_g7d2a.py（b4f7e1e6、37065b8e1f02f3e4） | 980_g7d2_yomi_b/yomi.py（da29840c、2721f0efe8eb8c9c） |
| W重・B（Wh・B と読んだ） | 980_wh_yomi_a/yomu_wh.py（6fc0be5c、2ca1020cd92d0aa3） | 980_wh_yomi_b/yomi.py（e052a9c3、69a80bb48c81734d） |

呼ばれる台本：980_s48_yomi_a/yomi_s48_a.py（dee1a9bc の木、6161fbcfd87191ee。段 4 の a が名指す値と合う）、同 moto/yomi_a.py（9411d1097d6af5b4）・yomi_a2.py（3a288f80fc545ad7。どちらも段 4 の a の名指しと合う）、980_s48_yomi_b/yomi_b_s48.py・yomi_b_dan2.py・yomi_b.py（402e0e13 の木）、980_g7d2_yomi_a/d_g7a.py（b4f7e1e6、66e2164175b70975。名指しと合う）、980_g7d2_yomi_b/dkyoku.py（da29840c、e684ace7b0a0c150）、980_wh_yomi_a/yomu_wla.py（6fc0be5c、dee632d022646fa3。yomu_wh.py の名指しと合う）。yomi_s45_a.py の SHA-256 は段 5 の a の名指しと合う。

## 読んでいない所、見つからない物

- 見つからない：origin/main の上の読みの台本 10 本、道と版を固定した紙。980_hyou/README.md と 980_tebiki/tebiki_256.md には `yomi` の字が無い。
- 台本は全文を読んでいない。欄を取る形の字を grep で当て、当たった周りだけを sed で読んだ。別の形（変数の名で欄を引く所など）は漏れ得る。
- 読んでいない：各置き場の README、tameshi・tsukuru・kiku・awase の類、段 1・2 の M4 と段 1 の G7 の台本、軽い W・M4 の d の台本、tools/ops/open_gate.py、開かない台本、走りの置き場の中の物、投稿。
- 「前の紙に無い」は、ranmei.md の字との目での照らし。確かめた人数は 1。台本は流していない。

## 手順の外れ

- 票に無い命令：cat・ls・wc・cut・awk（道の一覧の重なりを除くのに 1 回）。git log は --all で枝をまたいで道を探した（-p なし）。
- 票に無い読み：前の渡し watashi_ranmei.md、980_hyou/README.md と tebiki_256.md の `yomi` の行の当て。

## 再現

版ごとに `git show <commit>:design/checks/<道> | sha256sum`、欄の行は同じ出力への `grep -n` と `sed -n`。道と commit は `git log --all --source --name-only -- 'design/checks/980_*yomi*'`。

## 固定の版との照らし（主 N が足した。上の本文は副の紙のまま）

固定の版は、P 統括が票の固定の投稿から控えた物（投稿の番号は N は開いていない）。

| 組 | 固定の版 | 照らした結果 |
|---|---|---|
| M4 段 3 | a 23147f7bf95293c3c2435b96757d3ea9c73ebc51／b 07ae3a5c0bce154268931a7ce60359f658c88fc2 | **読んだ台本が違っていた**：固定の版の台本は 980_yomi_a/yomi_a_dan2.py（d9fb7a32ead057f3）と 980_yomi_b/yomi_b_dan2_256.py（a143497bb808835a）。主 N がこの 2 本の欄を引く行を grep で当てて見直した：`E_step.before`・`.after`（a の 6・279 行、b の 8・383・390 行）と `e_G`（b の 463〜464 行）は固定の版にも在る。当たった範囲では、2 つの紙に無い名は無い |
| S 段 4 | a dee1a9bc61bafcb5af75a6250be354aa9c18947e／b 402e0e132cfdd159c1132b7fe757cf7c3a703d82 | 読んだ版と同じ |
| S 段 5 | a f75be5c229c204faffc4e81d4d5da102981af7df／b 758bb388423ac7deac5ef631c5300d63a2ecc4d8 | b は同じ版。a は読んだ commit と違うが、台本の中身は同じ（SHA-256 の頭 e0d7d2e2c7b8c819） |
| G7 段 2 | a b4f7e1e65b65ec5ca7ab9bf6a924d822538df306／b da29840ceb2846487a37934b4fe5b717e00ccadc | 読んだ版と同じ |
| W 重・B | a 6fc0be5c29b43c87d8b07cb4d545c05b74eeebc3／b e052a9c383c7d3f7e67cbeb2b6f01db52b6a20da | 読んだ版と同じ |

表の中の yomi_a_dan3.py・yomi_b_dan3_256.py は固定の版より後の台本で、そこだけを根拠にした名は無い。
