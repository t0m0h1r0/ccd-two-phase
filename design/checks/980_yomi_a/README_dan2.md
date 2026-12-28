副：V-980-m4-yomi-a
枝：v/980-m4-yomi-a
先に見た物：固定の表 `980_LINES_M4_256.md`（`cda16166`。64 点の段 1 の語と前の「未達」の字が在る）、`origin/main` の `docs/now.md` の「未開封の値」の節、補い `980_hosoku_M4.md`（`81c87d07`。64 点の段 1 の語の行が在る）、元の表 `980_LINES.md` の 2〜4 節（`81c87d07`）、`980_dai/`（`242c7efd`。台本と数の字）、段 1 の版 a、途中で捨てた段 2 版 `664aafc2` の台本・README・試し（README に、作った入力の結果と、公開済みの値・S の窓の数の字が在る）、計算の台帳の出力。実の走りの記録・状態・置き場、読みの出力（段 1 を含む）、#980 の投稿、台本 b は開いていない

# #980 M4 の流し直しの段 2・段 3（格子 36・48）の読みの台本（a）

## 結論
- `yomi_a_dan2.py` は、段 1 の版 a（`1c157893` の `yomi_a.py`）の写しに、格子 36 の 8 本と格子 48 の 2 本を読むための差だけを入れた物。P 統括の認め（#980 の 8167497000。主から聞いた番号で、投稿は開いていない）の 4 つで段 3 も足りた。段 1 の `yomi_a.py` は替えていない。
- 作った入力と偽の門の確かめは 55 通りの全部が期待どおり。

## 段 1 の版との差
差は次の 4 つ。組の一覧（`m4980.py` の `DAN[2]` の 8 本と `DAN[3]` の 2 本）は、1 の組の鍵と一緒に足した。
1. **許しの組名**：`980-M4abc-256-dan2`（鍵 `MA`、格子 36）と `980-M4abc-256-dan3`（鍵 `MA48`、格子 48）。段の引数は無い。
2. **「事後」を付けない**：出力の `jigo` の欄と、`note` の末尾の字を外した。
3. **格子ごとの歩の数**：格子は走りの名から取り（`consts` の `N`）、頭の `N`・`M` はそれと照らす。36 は 720 歩、48 は 1280 歩。
4. **MC の頭の照らし先**：`MC` は線と語を MA と同じに当て、頭の `muL`・`muH` は `kotei980.json` の `M.l100`・`M.h100` と照らす。

ほかは、引数の名（`dan1` → `dan2`。中身は `OUT/hon`）、使い方の字、頭の注。下は全部の差（`git diff 4ee9ed52 -- design/checks/980_yomi_a/yomi_a_dan2.py` の変わった行だけ）。

```diff
@@ -1,7 +1,7 @@
-"""#980 段 1 の読みの台本（a）。yomi_a.py <dan1> <kotei980.json> <表 980_LINES_M4_256.md> <out.json>
+"""#980 段 2・段 3（格子 36・48）の読みの台本（a）。yomi_a_dan2.py <hon> <kotei980.json> <表 980_LINES_M4_256.md> <out.json>
-M4 の流し直し（1 区間 256 点）の段 1：固定の表 design/checks/980_LINES_M4_256.md（cda16166）。欄の名と組：980_dai（242c7efd）。読むのは MA の 2 本だけで、S は開かない（下の S の式は字のまま残り、呼ばれない）。
-  頭の ten = 256 と hyou = 上の紙の SHA-256 を走りごとに照らし、違う走りは INVALID（died より先）。この 2 本は「事後」で、PASS を合格の支えに数えない。
+M4 の流し直し（1 区間 256 点）の段 2・段 3：固定の表 design/checks/980_LINES_M4_256.md（cda16166）。欄の名と組：980_dai（242c7efd）。読むのは格子 36 の MA 6 本・MC 2 本（組 MA）と格子 48 の MA 2 本（組 MA48）だけで、S は開かない（下の S の式は字のまま残り、呼ばれない）。
+  頭の ten = 256 と hyou = 上の紙の SHA-256 を走りごとに照らし、違う走りは INVALID（died より先）。下の字の「段 1」「0..319」「320」は格子 24 の版の物で、歩の数は走りの名の格子から数える。
@@ -41,9 +41,9 @@ from fractions import Fraction as Fr
-JIGO = "事後"
-GROUPS = {"MA": "980-M4abc-256-dan1"}
-NAMES = {"MA": [f"MA_{d}_24_1" for d in "lh"]}
+GROUPS = {"MA": "980-M4abc-256-dan2", "MA48": "980-M4abc-256-dan3"}
+NAMES = {"MA": ["MA_h_36_2", "MA_l_36_1", "MA_h_36_1", "MA_l_36_2", "MA_l_36_3", "MA_h_36_3", "MC_l_36_1", "MC_h_36_1"],
+         "MA48": ["MA_l_48_1", "MA_h_48_1"]}
@@ -227,14 +227,17 @@ def curve_quantities(d, C, areas):
-    kind, drop = name.split("_")[0], name.split("_")[1]
+    kind, drop, n = name.split("_")[0], name.split("_")[1], int(name.split("_")[2])
+    far = kind == "MC"                     # c：粘性比 100。線と語は MA と同じ
+    if far: kind = "MA"
-    heavy = v(f, drop, "rho_omoi"); light = heavy / v("kyotsu", "mitsudohi"); mu = v(f, drop, "mu")
-    M = round(T * N * N / v("kyotsu", "tau_h2"))
-    return dict(kind=kind, drop=drop, gamma=gamma, R=R, M=M, tau=T / M, rL=light if drop == "l" else heavy,
-                rH=heavy if drop == "l" else light, mu=mu, heavy=max(heavy, light))
+    heavy = v(f, drop, "rho_omoi"); light = heavy / v("kyotsu", "mitsudohi")
+    mo, mk = (v(f, drop + "100", "mu_omoi"), v(f, drop + "100", "mu_karui")) if far else (v(f, drop, "mu"),) * 2
+    M = round(T * n * n / v("kyotsu", "tau_h2"))
+    return dict(kind=kind, drop=drop, gamma=gamma, R=R, N=n, M=M, tau=T / M, rL=light if drop == "l" else heavy,
+                rH=heavy if drop == "l" else light, mu=mk, muL=mk if drop == "l" else mo, muH=mo if drop == "l" else mk, heavy=max(heavy, light))
@@ -258,8 +261,8 @@ def read_run(d, name, C, hyou_sha, kotei_hyou, kotei_sha):
-        need(head.get("N") == N and head.get("M") == C["M"], "head の格子か歩の数")
-        for key, val in (("tau", C["tau"]), ("SGM", C["gamma"]), ("R", C["R"]), ("rL", C["rL"]), ("rH", C["rH"]), ("muL", C["mu"]), ("muH", C["mu"])):
+        need(head.get("N") == C["N"] and head.get("M") == C["M"], "head の格子か歩の数")
+        for key, val in (("tau", C["tau"]), ("SGM", C["gamma"]), ("R", C["R"]), ("rL", C["rL"]), ("rH", C["rH"]), ("muL", C["muL"]), ("muH", C["muH"])):
@@ -385,7 +388,7 @@ def sheet_word(results, incomplete, moved, split):
-def main(dan1, kotei_path, table_path, out):
+def main(dan2, kotei_path, table_path, out):
@@ -396,10 +399,10 @@ def main(dan1, kotei_path, table_path, out):
-            empty = {"hyou_ok": False, "complete": False, "jigo": JIGO,"lines": {k: {"pass": None, "worst": None} for k in LINES}, "F": None, "ident_dn_max": None, "p_RA_max": None, "p_nominalR_max": None}
+            empty = {"hyou_ok": False, "complete": False, "lines": {k: {"pass": None, "worst": None} for k in LINES}, "F": None, "ident_dn_max": None, "p_RA_max": None, "p_nominalR_max": None}
-            ok, data, reason = read_run(os.path.join(dan1, name), name, C, hyou_sha, kotei_hyou, kotei_sha)
+            ok, data, reason = read_run(os.path.join(dan2, name), name, C, hyou_sha, kotei_hyou, kotei_sha)
@@ -413,12 +416,11 @@ def main(dan1, kotei_path, table_path, out):
-        sheets[sheet]["note"] += f"。格子 24 は{JIGO}：PASS を合格の支えに数えない"
-    if len(sys.argv) != 5: raise SystemExit("使い方：yomi_a.py <dan1> <kotei980.json> <表 980_LINES_M4_256.md> <out.json>")
+    if len(sys.argv) != 5: raise SystemExit("使い方：yomi_a_dan2.py <hon> <kotei980.json> <表 980_LINES_M4_256.md> <out.json>")
```

## 命令
```bash
python -I design/checks/980_yomi_a/yomi_a_dan2.py <OUT/hon> <Y の kotei980.json> <980_LINES_M4_256.md> <out.json>
python -I design/checks/980_yomi_a/tameshi_a_dan2.py <一時の場所（無いこと）> <242c7efd の kotei980.json> <980_LINES_M4_256.md>
```
どちらも共有の台帳を通して流す。

## 開き方と許し
- 走りのファイルを見る前に、表の版 `cda161667c80a5208f7cf85c57c653155624541b` と 2 つの組名で `require_open` を呼ぶ。許しの無い組の走りは、在るかも見ず、出力にも出さない（段 1 の版と同じ）。
- **2 つの許しの行は、書いた時点の `origin/main` の `docs/now.md` にも固定の表にも無かった**（在ったのは `-dan1` だけ）。
- M4 の線と語は走り 1 本の中で閉じるので、格子 24 の走りは開かない。線 6 は S の線で、この台本は当てない。
- 組の語は鍵ごと（`sheets.MA` と `sheets.MA48`）に出る。10 本を合わせた語は出さない。
- `-dan3` の許しが在って 48 の走りがまだ無い時は、`MA48` は語を出さず 2 本を名指す。`MA` は替わらない。

## 台本がしない所（読みの時に人が表の字で当てる）
- 同じ鍵の中に complete でない走り（INVALID・`died`・有限でない数・欠け・NOT RUN）が 1 本でも在ると、その鍵の組の語を出さない。中の線の外れも組の語にならない。
- 有限でない数・`died` の走りを未達と数えるのは、読みの時に V の主が表の字で当てる。
- 壊れた行が在る `log` は、頭を照らす前に「log に読めない行」になる。
- 段 1 の 2 本（事後）と合わせた M4 の a〜c の語、表の「必ず添える字」、前の「未達（64 点）」を並べる事は、しない。

## 言えない事
- 組の `note` の「段 1 は合格の語を出さない。線 6 は読まない」と、頭の注の「0..319」「320」などは、段 1 の版の字のまま（語の関数を替えないため）。
- 実の記録の形で動く事。実の門は試していない。
- 台本 b との突き合わせはしていない。台本も試しも、この副 1 人。
