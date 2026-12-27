"""語を決めた後に、数を並べるために流す薄い台本（V-842-kink2）。語はこれで替えない。
read_kink2.py・kink2_real.py の字は替えず、同じ部品を import して、時間の組（time）と標本の比べ（nth）の 9 欄の差・比・次数・床の比を印字する。G5 は g5q の出力（JSON）から。
使い方：<入口> print_numbers.py time|nth|g5 --run 名=置き場 ...（read_kink2.py の同じ名・同じ引数）。出力の終わりに、表の行をたどり直した語を書く。"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import read_kink2 as R, kink2_real as K


def runs_of(argv):
    return dict(a.split("=", 1) for a in argv)


def table_time(d1, d2, d3, df):
    cols = [R.CN(c) for c in R.COLS]; print("欄\t\td1\t\td2\t\td3\t\tr1=d1/d2\tr2=d2/d3\tp1\tp2\tfloor/(d3/10)")
    for q in cols:
        r1, r2 = d1[q] / d2[q], d2[q] / d3[q]; print("%s\t%.4e\t%.4e\t%.4e\t%.3f\t%.3f\t%.3f\t%.3f\t%.3g" % (q, d1[q], d2[q], d3[q], r1, r2, math.log2(r1), math.log2(r2), df[q] / (d3[q] / 10)))
    good = all(d1[q] / d2[q] >= R.GOOD and d2[q] / d3[q] >= R.GOOD for q in cols); bad = [q for q in cols if d1[q] / d2[q] <= R.BAD and d2[q] / d3[q] <= R.BAD]; floor = all(df[q] <= d3[q] / 10 for q in cols)
    print("たどり直し：床の行（全欄 floor <= d3/10）=", floor, "／全欄 r1・r2 >= 3.3 =", good, "／両方 <= 2.83 の欄 =", bad)
    print("→ 語：", "時間 2 次と合う" if floor and good else ("合わない（欄 %s）" % bad if floor and bad else ("読まない（床）" if not floor else "読めない（ほか）")))


def main():
    cmd = sys.argv[1]; a = sys.argv[2:]; i = a.index("--run") if "--run" in a else None
    runs = runs_of([a[j + 1] for j in range(len(a)) if a[j] == "--run"]); lg = {n: R.read_log(p + "/log") for n, p in runs.items()}
    if cmd == "time":
        N = lg["m96"]["head"]["N"]; bk = K.CrestBackend(K.Ctx(N), R.read_log); ref = runs["m96"]
        d1 = bk.diff9(runs["m12"], runs["m24"], ref); d2 = bk.diff9(runs["m24"], runs["m48"], ref); d3 = bk.diff9(runs["m48"], runs["m96"], ref); df = bk.diff9(runs["m48"], runs["deep48"], ref)
        print("同じ状態か（床の 2 本）：", bk.identical(runs["m48"], runs["deep48"]), "／係数の外の重みの注：", bk.notes); table_time(d1, d2, d3, df)
    elif cmd == "nth":
        N = lg["m96"]["head"]["N"]; bk = K.CrestBackend(K.Ctx(N), R.read_log); ref = runs["m96"]
        d = bk.diff9(runs["m48_64"], runs["m48"], ref); d3 = bk.diff9(runs["m48"], runs["m96"], ref); print("欄\t\td(64,256 の 48 歩)\td3(48,96)\t比 d/(d3/10)")
        for c in R.COLS: q = R.CN(c); print("%s\t%.4e\t%.4e\t%.3g" % (q, d[q], d3[q], d[q] / (d3[q] / 10)))
        print("→ 語：", R.read_nth(d, d3, R.gate_state(R.gate(lg["m48_64"], 48, N, 64, R.gj_of(runs["m48_64"]))[1])), "／注：", bk.notes)
    elif cmd == "g5":
        js = [json.load(open(f)) for f in a if f.endswith(".json")]; js.sort(key=lambda o: o["N"]); print("N\tQ1L\tQ1H\tQ2\t門")
        for o in js: print("%d\t%.4e\t%.4e\t%.4e\t%s" % (o["N"], o["Q1L"], o["Q1H"], o["Q2"], o["gate"]))
        V = {o["N"]: dict(Q1L=o["Q1L"], Q1H=o["Q1H"], Q2=o["Q2"]) for o in js}; w, sl = R.read_g5(V, {o["N"]: bool(o["gate"]) for o in js}); print("→ 語：", w); [print("  ", k, "%.3f" % v) for k, v in sl.items()]


if __name__ == "__main__":
    main()
