"""M4 の d（外力ありの MD_l_36_1・MD_h_36_1、1 区間 256 点）だけの通し台本。表の下書き：枝 v/980-m4-d の design/checks/980_LINES_M4_d.md（f37bb51c の 4 節の 7〜9、5 節の 3、7 節の 1〜4）。
  python m4d980.py OUT --ledger 台帳の入口 --naru T 理論の「成る」の投稿 --kime その段を許す P 統括の投稿 --dan 0|1 [-j 1|2] [--yotei]
  --dan 0：道具の走り MD_l_24_1（足しの無し 64 歩 ＋ 有り 64 歩）。語を付けない。--dan 1：本の 2 本。
順・台帳・止め方・記録は m4980.py（a〜c）の字のまま使い、替えるのは下の欄だけ：
  表は hyou.Md・hyou_han.Md（ten.V も空なら、1 本も流さない）。道具の判じの V は、64 歩までの V_k（kumu980.Vk）。
  費用の門（a〜c とは別）：q ＝（足し有りの 1 歩の秒 ＋ .6）÷ 9.32 ≤ 1.6、かつ、2 本の見積もり（HIYOU × q）が 20 コア時間以下。外れたら 2 本とも始めず P 統括へ。
OUT は、d だけの新しい空の置き場（a〜c の置き場を渡すと、始めの記録の表が違うので始まらない）。流れている a〜c の木からでなく、別の木から流す。
d のどちらかが FAIL → この台本が起こした d の残りだけを PID で止める。a〜c の走り・置き場には触れない。止め方のファイルの名は、d の OUT の中の TOMERU_M4。
人が見る物（台本は見ない）：a〜c の段 1 の読みと、P 統括が「d も流す」と名指した 1 行。a〜c の道具の走りが通っている事。a〜c が止まっている間に d の本を始めない事。重い走りは a〜c と合わせて同時 3 本まで。"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import m4980 as M, kumu980 as KU
HIYOU, HIYOU_SEN, Q_SEN = 9.2, 30., 3.2      # HIYOU：q = 1 の時の 2 本のコア時間（門を含む。M4D_KOTAE.md の 1 節）。線 2 つは P 統括（表の 7 節の 3）
class M4d(M.M4):
    HY, NANI_ = "Md", "M4 の d"; DOUGU, DANS = "MD_l_24_1", {0: [], 1: ["MD_l_36_1", "MD_h_36_1"]}; ZENBU = DANS[1]; HIYOU_KEY, TSUGI = "hiyou_2", "V 検証の読みの後"
    def V(s, q, h): return KU.Vk(q, h)[-1]
    def hiyou(s, hi): return HIYOU*hi
    def mon(s, o): return [t for t, x in ((f"費用の門：q {o['hi']:.2f} が {Q_SEN} を超える", not o["hi"] <= Q_SEN), (f"費用の門：2 本の引き直し {o['hiyou_2']:.1f} コア時間が {HIYOU_SEN:.0f} を超える", not o["hiyou_2"] <= HIYOU_SEN)) if x]
if __name__ == "__main__": M.hajimari(M4d)
