"""ccd-two-phase#1037 段 2：語を決める `1037_p0.py … verdict` を、作り物の JSON で試す（値の前。計算なし。数は全部、作り物）。
当たるはずの語と字は、紙 1037_p0_kotei.md（版 2）の 6・7 節と、票の投稿 8156438824（s1〜s7）から先に書いた。verdict は写さず、別のプロセスで呼ぶ。
  python design/checks/1037_p0_go.py 出力の場所        （まだ無いフォルダ。組ごとに中へ新しいフォルダを作る。台帳を通した時だけ流す）
1 つでも外れたら、外れた組を書いて符号 1 で終わる。"""
import hashlib, json, os, subprocess, sys
DAI = os.path.join(os.path.dirname(os.path.abspath(__file__)), "1037_p0.py")
KOU = ("ε_丸", "ε_反", "ε_求", "ε_切", "Q_Ⅰ")
ARU, WAKARANU, YOMENU = "0 でない", "0 と分けられない", "読めない"
KAI, S4 = "(SD) の解の上に在る", "同じ格子の半離散の解 (SD) からの、"                                  # 7 節「解の上」の文の頭、s4
S2 = "始めの状態で、D の位置の成分を界面で読んだ法線の分は 0 でない"                                  # s2：Q_n の言える事は、これだけになる
KUI = "道 A と B が食い違った"                                                                       # 7 節
KOTEI = ("対照 Ⅱ は速度から隙間を作る段を照らさない", "同じ実装の中で読んだ数。空間・K*・解きの台本に誤りが在れば、この票では見つからない")      # 9 節
def e(moto=1., **k): return {**dict.fromkeys(KOU, moto), **k}
def mono(n, Q=100., eps=None, Qn=90., epsn=None, mon=True, monn=True, kyori=1., **ue):
    """作り物の honban の JSON。既定は、Q も Q_n も線の上（ε = 5）"""
    t, tn = eps or e(), epsn or e()
    return {"作り物": True, "動き": "honban", "N": n, "台本": SHA, "状態": "読めた", "距離_割るh": {"作り物の距離 1": 1., "作り物の距離 2": kyori},
            "門と対照": [{"名": "作り物の門", "成": mon, "側": "Q"}, {"名": "作り物の対照 Q_n", "成": monn, "側": "Qn"}],
            "本番": {"Q": Q, "ε の項": t, "Q_n": Qn, "ε_n の項": tn}, **ue}
with open(DAI, "rb") as f: SHA = hashlib.sha256(f.read()).hexdigest()
NAN, HI = float("nan"), dict(Q=100., eps=e(4., ε_求=20., ε_切=20.))                                   # HI：線の下（ε = 52）。2 つの項が Q/10 = 10 を超える
nashi = mono(36); [nashi["本番"].pop(k) for k in ("Q_n", "ε_n の項")]
# (組, 格子 24, 格子 36（None は出力なし）, Q の語, Q_n の語, 字：{(量, 格子): 超えた項の書き方}, 線の上の格子：{量: 列}, 外れた行に在るはずの字：{量: 字}, 距離で文を落とすか)
KUMI = [
 ("01 両方が線の上", mono(24), mono(36), ARU, ARU, {}, {"Q": [24, 36], "Q_n": [24, 36]}, {}, False),
 ("02 片方だけ Q が線の下", mono(24), mono(36, **HI), WAKARANU, ARU, {("Q", 36): {"ε_求": 20., "ε_切": 20.}}, {"Q": [24]}, {}, False),
 ("03 Q が 10ε ちょうど", mono(24, eps=e(2.)), mono(36), WAKARANU, ARU, {("Q", 24): e(2.)}, {"Q": [36]}, {}, False),
 ("04 ε_切 だけが Q/10 を超える", mono(24), mono(36, eps=e(1., ε_切=20.)), WAKARANU, ARU, {("Q", 36): KUI}, {"Q": [24]}, {}, False),
 ("05 和だけが超える", mono(24, eps=e(4.)), mono(36), WAKARANU, ARU, {("Q", 24): e(4.)}, {"Q": [36]}, {}, False),
 ("06a 片方が線の下、片方の Q が数でない字", mono(24, **HI), mono(36, Q="数でない"), YOMENU, YOMENU, {}, {}, {"Q": "36"}, False),
 ("06b 片方が線の下、片方の ε の項が NaN", mono(24, **HI), mono(36, eps=e(1., ε_反=NAN)), YOMENU, YOMENU, {}, {}, {"Q": "36"}, False),
 ("07 36 の出力が無い", mono(24), None, YOMENU, YOMENU, {}, {}, {"Q": "36"}, False),
 ("08 門の行が 1 つ外れ", mono(24, mon=False), mono(36), YOMENU, YOMENU, {}, {}, {"Q": "作り物の門"}, False),
 ("09a Q_n の側の行だけが外れ", mono(24), mono(36, monn=False), ARU, YOMENU, {}, {"Q": [24, 36]}, {"Q_n": "作り物の対照 Q_n"}, False),
 ("09b Q_n の数が無い", mono(24), nashi, ARU, YOMENU, {}, {"Q": [24, 36]}, {"Q_n": "36"}, False),
 ("09c Q_n がちょうど 0", mono(24, Qn=0.), mono(36), ARU, YOMENU, {}, {"Q": [24, 36]}, {"Q_n": "24"}, False),
 ("10a 距離が 1e-6 より小さい", mono(24, kyori=1e-7), mono(36), ARU, ARU, {}, {"Q": [24, 36], "Q_n": [24, 36]}, {}, True),
 ("10b 距離が 1e-6 ちょうど", mono(24, kyori=1e-6), mono(36), ARU, ARU, {}, {"Q": [24, 36], "Q_n": [24, 36]}, {}, False),
 ("11 台本の SHA が違う", mono(24), mono(36, 台本="0"*64), YOMENU, YOMENU, {}, {}, {"Q": "36"}, False),
 ("12 動きが shiken", mono(24, 動き="shiken"), mono(36), YOMENU, YOMENU, {}, {}, {"Q": "24"}, False),
 ("13 Q は分けられず Q_n は 0 でない", mono(24, **HI), mono(36, **HI), WAKARANU, ARU, {("Q", 24): {"ε_求": 20., "ε_切": 20.}, ("Q", 36): {"ε_求": 20., "ε_切": 20.}}, {"Q": [], "Q_n": [24, 36]}, {}, False),
 ("14 Q は 0 でなく Q_n は分けられない", mono(24, Qn=40.), mono(36, Qn=40., epsn=e(1., ε_切=5.)), ARU, WAKARANU, {("Q_n", 24): e(), ("Q_n", 36): KUI}, {"Q": [24, 36], "Q_n": []}, {}, False)]
def tamesu(basho, na, a, b, wQ, wQn, ji, ue, soto, otosu):
    """外れの列（空なら当たり）"""
    d = os.path.join(basho, na.split()[0]); os.makedirs(d)
    for n, j in ((24, a), (36, b)):
        if j is not None:
            with open(os.path.join(d, f"{n}.honban.json"), "w", encoding="utf-8") as f: json.dump(j, f, ensure_ascii=False, indent=1)
    r = subprocess.run([sys.executable, DAI, d, "verdict"], capture_output=True, text=True, encoding="utf-8", timeout=60, env={**os.environ, "PYTHONUTF8": "1"}); p = os.path.join(d, "verdict.json")
    if r.returncode or not os.path.exists(p): return [f"verdict が符号 {r.returncode} で終わった：{r.stderr.strip()[-200:]}"]
    with open(p, encoding="utf-8") as f: v = json.load(f)
    g = v["語"]; bad = [f"{k} の語が {g[k]['語']}（当たるはずは {w}）" for k, w in (("Q", wQ), ("Q_n", wQn)) if g[k]["語"] != w]
    if list(KOTEI) != v["固定の行"] or any(k not in r.stdout for k in KOTEI): bad.append("固定の 2 行が無い")
    for (k, n), w in ji.items():
        s = g[k].get("超えた項", {}).get(str(n)); naka = s if isinstance(w, str) or not isinstance(s, dict) else next(iter(s.values()))
        if naka != w or len(g[k]["超えた項"]) != sum(q == k for q, _ in ji): bad.append(f"{k} 格子 {n} の超えた項の書き方：{s}")
    for k, w in ue.items():
        if [n for n in (24, 36) if g[k].get("格子", {}).get(str(n), {}).get("線の上")] != w: bad.append(f"{k} の線の上の格子")
    for k, w in soto.items():
        if not any(w in x for x in g[k].get("外れた行", [])): bad.append(f"{k} の外れた行に「{w}」が無い")
    if wQ == ARU and (KAI in g["Q"].get("言える事", "")) == otosu: bad.append("Q の「解の上」の文")
    if wQn == ARU and ((g["Q_n"].get("言える事") == S2) != otosu or (S4 in g["Q_n"].get("言える事", "")) == otosu): bad.append("Q_n の言える事（s2・s4）")
    return bad
if __name__ == "__main__":
    if len(sys.argv) != 2: sys.exit("使い方：1037_p0_go.py 出力の場所（まだ無いフォルダ）")
    os.makedirs(sys.argv[1]); hazure = []
    for k in KUMI:
        bad = tamesu(sys.argv[1], *k); print(("外れ" if bad else "当たり") + "  " + k[0] + ("：" + "／".join(bad) if bad else "")); hazure += [k[0]] if bad else []
    print(f"{len(KUMI)} 組のうち、外れ {len(hazure)}"); sys.exit(1 if hazure else 0)
