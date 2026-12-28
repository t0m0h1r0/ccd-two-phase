副：なし（V 検証の主が、固定した台本 2 本を 1 度ずつ流した）
枝：v/980-awase
先に見た物：台本の README・固定の表の版・now.md の条件・段 2 の完了の投稿（8162020156）。値を見る前に、下の版で 2 本が作った入力で合っていた。

# #980 段 2 の S（格子 36 の S2 6 本・S3 2 本）の読みの出力

| 物 | 版 |
| --- | --- |
| 固定の表 | `f3e581bf41e6be8f880993bbf08a49eeed3b9954`（SHA-256 `2d697b27…`） |
| 読みの補い | `5adf7ccf537ca751911363401934abc2381c1697`（線 8 の圧力） |
| 走りの `kotei980.json` | `d9b645a3293e7c3847b9e080009188883f1d69bc`（`debc3e2e…`） |
| 読みの台本 a | `664aafc2d2b8aff00d6c15e224b674ecff8b3009`（`yomi_a2.py`） |
| 読みの台本 b | `0ff6a9fc5115e22499bf56314fca8eedc9c80a6e`（`yomi_b_dan2.py`） |
| 決め・突き合わせ | `880f4b487162e30beede7858d399b06a4a47b95b`・`bf55a87155f1348bb096bbc61b6b6f259444ffd7` |

命令（台帳を通す）：
`<python> -I design/checks/980_yomi_a/yomi_a2.py <dan1> <dan2> <kotei980.json> <980_LINES.md> out2_a.json`
`<python> -I design/checks/980_yomi_b/yomi_b_dan2.py <dan1> <dan2> <kotei980.json> <980_LINES.md> out2_b.json`
`<python> -I kurabe2.py`（出力 2 本の置き場で）

2 本の照らし：線の内外は全部一致。線 7 の `worst` の差は 0、線 8 は相対で 3.3e-4 以下（値は 1e-12 の桁）。b の出力には `status` の欄が無い（形の違い）。

言えない事：線 6 は格子 24→36 の 1 組だけ（48・60 は走りが無い）。線 5 は段 2 に当てる組が無い。M4 は開いていない。
