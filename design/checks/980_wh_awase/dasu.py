"""突き合わせを 1 度流し、場合ごとの名と割れた欄の名だけを rows.json に書く（値は書かない。awase_wh.py は替えない）"""
import json, os, runpy, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.exit, owari = (lambda *a: None), sys.exit
g = runpy.run_path(os.path.join(here, "awase_wh.py"), run_name="__main__")
json.dump([dict(s=r["s"], what=r["what"], tan=r["tan"], d=sorted(r["d"]), e=sorted(r["e"]), ochi=bool(r.get("ochi")), x={k: v for k, v in r.get("x", {}).items() if k == "組"}) for r in g["ROWS"]], open(os.path.join(here, "rows.json"), "w"), ensure_ascii=False, indent=0)
