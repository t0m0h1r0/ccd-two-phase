"""小さい試しの環境：基の問題（theoremA）でも、ほかの走りでもない、試しだけの設定（格子 16・節点 12・密度比 10・刻み .01）。停止の線も試しだけの緩い値（CQ = 1。既定の .01 では、この粗い格子の Θ が 6 回で線に届かず、走りの台本が自分で止まった）。"""
import os
ENV = dict(N="16", NC="12", M="2", RHO="10", RV="1", CASE="tgs", WT="mass", PAD="1", NGQ="6", NGCT="12", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", NTH="768", SHIFT="0", CQ="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
CLEAN = "DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG CASE3 PLACE UPRIME CTRL CREST_STEP CREST_STOP DIAG BLK PYTHONPATH".split()
def environ(): return {**{k: v for k, v in os.environ.items() if k not in CLEAN}, **ENV}
