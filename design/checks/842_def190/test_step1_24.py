"""格子 24 の 1 歩が、元の走り（theoremA・密度比 100、今の方式）の 1 歩と合うか。
流し方：pytest design/checks/842_def190 --ref-run 元の走りの所 [--ref-code 元の読み手の所] -rs
元の走りが渡されない時は、理由をつけて飛ばす（SKIPPED）。渡された所に状態が無い時は、失敗にする。
線（流す前に決めた物）：曲線の係数の差 /0.25 ≤ 1e-13（#729 の 1 歩の線）、速度の L²・最大 ≤ 1 歩の停止の線 .01τh⁴（τ = 0.075/24、h = 1/24）、読めない点 0。"""
import hashlib, os, re, subprocess, sys
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "crest190.py")
SHA = "55ba3d1fb7d339f4794da704555ed31bc5e3886460f8273c026bd424c98c1068"   # 比べの前に固定した台本（#842 8089086757）
N, TAU, H = 24, .075/24, 1/24
LINE = .01*TAU*H**4
F = r"([0-9.]+e[+-][0-9]+)"
ROW = re.compile(rf"^s +(\d+) \| 曲線 {F} \| L: L2 {F} 最大 {F} 読めず (\d+) \| H: L2 {F} 最大 {F} 読めず (\d+)$")


def test_script_is_the_fixed_one():
    assert hashlib.sha256(open(SRC, "rb").read()).hexdigest() == SHA


def test_step1_matches_reference(request, tmp_path):
    run = request.config.getoption("--ref-run")
    if not run:
        pytest.skip("元の走りが渡されていない（--ref-run）。この比べは流していない")
    run = os.path.abspath(run)
    for n in (0, 1):
        assert os.path.isfile(os.path.join(run, f"s_{n:03d}.npz")), f"渡された元の走りに s_{n:03d}.npz が無い"
    code = os.path.abspath(request.config.getoption("--ref-code") or os.path.join(HERE, "..", "..", "..", "crest", "step"))
    assert os.path.isfile(os.path.join(code, "env.sh")), "元の読み手の所に env.sh が無い"
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    p = subprocess.run([sys.executable, SRC, str(N), "1", str(tmp_path / "my")], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    p = subprocess.run(["bash", "-c", 'source "$1/env.sh" theoremA 24 1 && exec "$2" "$3/cmp_ref.py" "$4" "$5" "$6" 24 "$1" 0 1',
                        "x", code, sys.executable, HERE, run, str(tmp_path / "my"), SRC], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    print(p.stdout)
    rows = {int(m[1]): m for m in map(ROW.match, p.stdout.splitlines()) if m}
    assert sorted(rows) == [0, 1], p.stdout
    for n, m in rows.items():
        dc, l2L, mxL, badL, l2H, mxH, badH = float(m[2]), float(m[3]), float(m[4]), int(m[5]), float(m[6]), float(m[7]), int(m[8])
        assert dc/.25 <= 1e-13, (n, "曲線", dc)
        assert max(l2L, mxL, l2H, mxH) <= LINE, (n, "速度", l2L, mxL, l2H, mxH, LINE)
        assert badL == badH == 0, (n, "読めず", badL, badH)
