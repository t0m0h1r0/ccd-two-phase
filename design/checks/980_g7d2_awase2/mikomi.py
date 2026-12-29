"""流す前に固定した見込み：割れる場合の名 -> (形の名, 割れる項目)。項目は kuraberu.py の物（札 fuda、線の内外 sen、G7 の語、語を付けない訳 riyuu、14 本の語 juuyon、hajimenai、tomeru、han、atama）。
2 本の字（a b4f7e1e6・b da29840c・段 1 の台本 a 791bedce）と、前の結果 980_g7d2_awase/awase2.json から出した。ここに無い場合は、割れない見込み。"""
import dan1_ten_hyou

F, G3, G6 = {"fuda"}, {"G7", "riyuu", "juuyon"}, {"fuda", "G7", "riyuu", "juuyon", "hajimenai", "tomeru"}
P1 = "P1：頭の 1 行目が読めず、died 無しで、線の欄に有限でない数（a FAIL、b INVALID。b は 8191212943 の P1 の前の版のまま）"
P3 = "P3：段 1 の走りに同じ頭の重なり（a は段 1 の札 INVALID のまま、b は読み直す）"
KIRE = "段 1 の切れた走りで、頭が読めないか頭 2 本（札だけ。a NOT RUN、b INVALID。組の語は同じ）"
TH = "段 1 の側の ten・hyou だけ違う頭が、違わない頭と 2 本で在る"
TEN = "ten だけ替えて NTH をそろえない（手で壊した形。a は設定の違いに数え、b は数えない）"
TEE = "手で壊した形（1 回目・2 回目と同じ）"
KATA = {}


def oku(kata, ran, *na):
    for n in na:
        assert n not in KATA, n
        KATA[n] = (kata, set(ran))


oku(P1, G6, "b:atama_kowareta_yuugen", *(f"x_a_{f}_{t}_{v}" for f in ("kire", "nori") for t in ("midare2", "nashi2", "midare1", "nashi1") for v in ("nan", "cut_nan")))
oku(P3, {"fuda", "juuyon"}, "b:atama2_onaji", "atama2_onaji_l_24_1", "x_g_ps1_shizuka", "x_g_p01_shizuka", "x_g_dan1_zenbu_shizuka")
oku(P3, {"fuda", "G7", "juuyon", "tomeru"}, "x_g_ps1_sen12")
oku(P3, F, "x_g_p01_sen12", "x_g_ps1_dan2_died")
oku(P3, {"fuda", "hajimenai"}, "x_g_dan1_zenbu_sen12")
oku(KIRE, F, *(f"x_a_{f}_{t}_cut" for f in ("kire", "nori") for t in ("midare1", "nashi1")), *(f"x_c_{k}_{t}_cut" for k in ("onaji", "sha_mae", "sha_ushiro") for t in ("midare1", "nashi1")),
    *(f"x_d_{k}_midare1" for k in ("kakikake", "kakikake_nl", "kara_kakikake", "nan_kakikake", "kara_atama")))
oku(TEN, G3, "b:died_ten64", "b:atama2_ten_ushiro", "atama2_ok_ten64_l_24_1", "atama2_ok_ten64_h_36_1", "x_b_ten_ushiro_midare2_died", "x_b_ten_ushiro_nashi2_died", "x_b_ten_ushiro_midare2_nan")
oku(TEN, G6 - {"riyuu"}, "x_b_ten_mae_midare1_died")
oku(TEN, G6, "x_b_ten_ushiro_midare1_died")
oku(TEE, G3, "b:atama_kake")
oku(TEE, F, "b:nashi_joutai_nan", "b:nashi_fail_cells", "b:nashi_cells_chigai")
oku(TEE, G3 | {"atama"}, "x_d_saki_kara")
MAE_KAZU = len(KATA)            # 前の 499 場合の中の見込み
for n, w in dan1_ten_hyou.mikomi().items():
    oku(TH + ("（hyou が null）" if n.startswith("t_nai") else "（kotei980.json の SHA-256 も違う。書き得る）" if n.startswith("t_kotei") else ""), w, n)
