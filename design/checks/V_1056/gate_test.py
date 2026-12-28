# open_gate.require_open を、git を偽物にして作った字で試す。引数：open_gate.py now.md
import importlib.util, sys
spec = importlib.util.spec_from_file_location("og", sys.argv[1])
og = importlib.util.module_from_spec(spec); spec.loader.exec_module(og)
text = open(sys.argv[2], encoding="utf-8").read()
calls = []
def fake(repo, *a):
    calls.append(a[0])
    return text if a[0] == "show" else "0" * 40
og._git = fake
assert og._git is fake
new = "cda161667c80a5208f7cf85c57c653155624541b"
old = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
cases = [(new, "980-M4abc-256-dan2"), (new, "980-M4abc-256-dan1"), (new, "980-M4abc-256-dan3"),
         (old, "980-S-dan1"), (old, "980-S-dan2"), (old, "980-M4abc-dan2"), (old, "980-M4abc-256-dan2"),
         ("8552ba0ca3bf821feb9c9eac5cdac15c2d869afe", "n24_256_m4b")]
for v, g in cases:
    try:
        og.require_open(v, g); r = "open"
    except SystemExit:
        r = "closed"
    print(v[:8], g, r)
print("permit lines:", [l for l in text.splitlines() if l.strip().removeprefix("- ").startswith("許す：")])
print("fake git calls:", len(calls))
