"""名指した形の札・行・超えの数・G7 の語を、1 場合 1 行で出す"""
import json,os
O=os.environ["G7_OUT"]; A,B,K=(json.load(open(f"{O}/{f}")) for f in ("yomi_a.json","yomi_b.json","kai.json"))
g=lambda r:"-".join(map(str,(r["fuda"],r["gyou"])))
for c in K:
    if any(s in c for s in ("x_ji_","K_kake","ten64","mae_no_hyou","kazu","_nan")) or c in("b/nashi_joutai_nan","a/a069"):
        fa,fb=A[c]["hashiri"],B[c]["hashiri"]; q=[n for n in fa if K[c]["katachi"][n]] if isinstance(K[c]["katachi"],dict) else list(fa)
        print(c,[(n,g(fa[n]),g(fb[n]),len(fa[n]["koe"]),len(fb[n]["koe"])) for n in q][:2],str(A[c].get("G7"))[:60],"|",str(B[c].get("kami_no_go",{}).get("G7")))
