副：なし（V 検証の主が、固定した台本 2 本を 1 度ずつ流した）
枝：v/980-awase
先に見た物：台本・固定の表・補い。値を見る前に、下の版で 2 本が作った入力で合っていた。

# #980 段 1（格子 24 の 12 本）の読みの出力

| 物 | 版 |
| --- | --- |
| 固定の表 | `f3e581bf41e6be8f880993bbf08a49eeed3b9954`（SHA-256 `2d697b27…`） |
| 読みの補い | `5adf7ccf537ca751911363401934abc2381c1697` |
| 走りの台本と `kotei980.json` | `7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9`（`debc3e2e…`） |
| 読みの台本 a | `f56d3ff802846e91084b896635ebd846f49450b2` |
| 読みの台本 b | `42d2ca3d0b50361d56b5ea9a0351bcf2f631309c` |
| 突き合わせ | `4ce3a5263ddf2ec875b0f92c21f634981665c36c` |
| 圧力・形の定義の元 | `1d9f1128ed477d7c7c6eb73eb1a21c8856906cfb`（`145_teki_run/read145.py`。補いの 855620a0 は書き違い） |

命令（台帳を通す。道は引数の印）：
`<python> -I design/checks/980_yomi_a/yomi_a.py <dan1> <kotei980.json> <980_LINES.md> out_a.json`
`<python> -I design/checks/980_yomi_b/yomi_b.py <dan1> <kotei980.json> <980_LINES.md> out_b.json`

言えない事：段 1 は格子 24 だけ。線 6、S3、M4 の c・d は読んでいない。
