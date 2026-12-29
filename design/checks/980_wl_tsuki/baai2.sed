s/^qa = {n: yomu(ROOTJ, n) for n in NA};/qa = dict(ZEN);/
/^case("正", "【実の記録】/d
s/ippon("W_l_48_1_60", st=True,/ippon("W_l_48_1_60",/
/^for q in ("dG", "dw_L"/s/wo((q,), NAN))$/wo((q,), NAN), "記録")/
s/wo(("theta",), dict(L=\[1, NAN\])))/wo(("theta",), dict(L=[1, NAN])), "記録")/
s/k1("曲線 c1（読みに使わない歩 9）の NaN", None, None,/k1("曲線 c1（読みに使わない歩 9）の NaN", None, "INVALID",/
s/k1("状態（読みに使わない歩 9）が無い", None, None,/k1("状態（読みに使わない歩 9）が無い", None, "INVALID",/
s/wo(("u_rho",), None))/wo(("u_rho",), None), "INVALID")/
s/wo(("bad_w",), None))/wo(("bad_w",), None), "INVALID")/
s/\[dict(foo=1)\])/[dict(foo=1)], "INVALID")/
s/update(theta=1.))/update(theta=1.), "INVALID")/
s/"secs": 1\.'\])/"secs": 1.'], "NOT RUN")/
s/hn("sha256"))/hn("sha256"), "INVALID")/
s/update({"nami980.py": "0"\*64}))/update({"nami980.py": "0"*64}), "INVALID")/
s/hd(start_sha256="0"\*64))/hd(start_sha256="0"*64), "INVALID")/
s/, chui=\[\], aruita=0/, chui=[], settei=False, aruita=0/
s/setting=\[\], a=list(a), a0=a\[0\], esum=e,/setting=[], tenhyou=[], sha="s", start=None, a=list(a), a0=a[0], esum=e, epart=e,/
/^# -* 量だけを直に/{
r tasu2.py
}
s/^z = np.abs(nami()) + .01$/z = np.abs(nami()) + .01; z[0] = nami()[0]/
s/h\[0\] = K.ANS\[0\]$/h[0] = nami()[0]/
s/ippon(n, a0(BASE\[n\], off)), {n:/ippon(n, a0(BASE[n], off)) if n == "W_l_24_1" else ichi(n[7], b=a0(nami(), off)), {n:/
s/^o = ichi("1", (3.2\*4e-5, 4e-5, 1e-5)); o.update(.*; case(\(.*\)$/o = ichi("1", (3.2*4e-5, 4e-5, 1e-5), a0(nami(), 2e-3)); case(\1/
s/^o = ichi("1", (4e-5\*4, 3.2e-5, 1e-5)); o.update(.*; case(\(.*\)$/o = ichi("1", (4e-5*4, 3.2e-5, 1e-5), a0(nami(), 2e-3)); case(\1/
s/{\*\*ippon("W_l_48_1_60", a0(BASE\["W_l_48_1_60"\], 2e-3)), /{**ichi("1", b=a0(nami(), 2e-3)), /
