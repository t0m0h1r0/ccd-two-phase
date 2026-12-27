"""#954 line sheet v3 (74cbc15e), sections 1, 2, 7: the words. Pure functions (no numpy)."""
TE, M48 = .075, 48
TAU = TE/M48

def R(z): return (1 - z/2)/(1 + z/2)

def line_word(lam, L):
    """section 1: g = |R(tau lam)|^16."""
    z = TAU*lam; g = abs(R(z))**16
    if not z > L["z_min"]: return "読めない"
    if g <= L["amp_max"]: return "残らない"
    if g >= L["amp_min_remain"]: return "残る"
    return "読めない"

def placement_word(base_fail, base, raised_fail, raised, L):
    """base / raised: dict with lam_all, lam_light (None if not produced). Order of section 1: INVALID -> 読めない -> 残らない / 残る."""
    if base_fail or base is None: return "INVALID", list(base_fail) or ["no value"]
    why = []; w = {k: line_word(base[k], L) for k in ("lam_all", "lam_light")}
    if not TAU*base["lam_all"] > L["z_min"]: why.append("tau lambda_max <= 2")
    if raised_fail or raised is None: why.append("raised quadrature failed: " + "; ".join(raised_fail or ["no value"]))
    else:
        for k in w:
            if line_word(raised[k], L) != w[k]: why.append(f"word of {k} changes with the raised quadrature")
    if w["lam_all"] != w["lam_light"]: why.append("words of (1) and (2) differ")
    if w["lam_all"] == "読めない" and TAU*base["lam_all"] > L["z_min"]: why.append("g between the lines")
    return ("読めない", why) if why else (w["lam_all"], [])

def combine(a, b):
    """section 7.2. Returns (ticket word, what to say of (3), one of the ticket's three words, note)."""
    keep = "候補に残す"; pair = sorted([a, b]); known = ("残らない", "残る", "読めない", "INVALID")
    if a not in known or b not in known: return ("言えない", keep, "読めない", "それ以外")
    if a == b == "INVALID": return ("数えは成り立たなかった", "替えない", "読めない", "lambda_max を書かない")
    if "INVALID" in pair: return ("言えない", keep, "読めない", "通った方の語は置き方を名指して書くだけ。長さは決まらない")
    if a == b: return (a, "始めの硬い成分の分は主な項に数えない" if a == "残らない" else keep, a, "2 つの値を並べる")
    if pair == sorted(["残る", "残らない"]): return ("置き方で割れる", keep, "読めない", "置き方ごとの語を書く。代表を置かない")
    if pair == sorted(["残る", "読めない"]): return ("読めない", keep, "読めない", "片方の置き方では残る")
    if pair == sorted(["残らない", "読めない"]): return ("読めない", keep, "読めない", "片方の置き方では残らない（「数えない」は言わない）")
    return ("言えない", keep, "読めない", "それ以外")

def length_of_P(p0, p1, L):
    """section 2. p: dict word, base, raised, raised_fail."""
    if p0["word"] == p1["word"] == "残らない": return "T/3"
    for p in (p0, p1):
        if p["word"] == "INVALID" or p["base"] is None or p["raised"] is None or p["raised_fail"]: return "決まらない"
        for q in (p["base"], p["raised"]):
            z = TAU*q["lam_all"]
            if not (z > L["z_min"] and abs(R(z))**32 <= L["amp_max"]): return "決まらない"
    return "2T/3"
