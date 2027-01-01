"""#1055: on a new day the meter continues what it stopped at the line of the day, and nothing else.
Real signals go only to sleeping processes this test starts under a temporary root; the ledger is a temporary one."""
import importlib.util, os, signal, subprocess, sys, tempfile, time, unittest
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "tools" / "ops" / "budget.py"


def state(p):
    s = open(f"/proc/{p.pid}/stat").read()
    return s[s.rindex(")") + 2]


def until(p, want):
    for _ in range(200):
        if (state(p) == "T") == (want == "T"):
            return state(p) if want == "T" else "running"
        time.sleep(.01)
    return state(p)


@unittest.skipUnless(os.path.exists("/proc/self/stat"), "needs /proc")
class Resume(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory(); self.addCleanup(t.cleanup)
        root, here = Path(t.name).resolve() / "root", Path(t.name).resolve() / "ledger"
        root.mkdir(); here.mkdir()
        env = dict(BUDGET_ROOT=str(root), BUDGET_DIR=str(here), BUDGET_PAUSE=str(root), BUDGET_LIMIT="1",
                   BUDGET_RAISE="1 0 0", BUDGET_MIN="-1", BUDGET_LOOSE="record")
        old = dict(os.environ); os.environ.update(env)
        self.addCleanup(lambda: (os.environ.clear(), os.environ.update(old)))
        spec = importlib.util.spec_from_file_location("budget_under_test", SRC)
        self.b = importlib.util.module_from_spec(spec); spec.loader.exec_module(self.b)
        self.today = "2030-01-01"; self.b.day = lambda: self.today
        self.root = root

    def job(self):
        p = subprocess.Popen([sys.executable, "-I", "-c", "import time; time.sleep(60)"], cwd=self.root)
        self.addCleanup(lambda: (p.kill(), p.wait()))
        time.sleep(.2)
        return p

    def reach_line(self):
        self.b.tick()
        self.assertEqual(self.b.main(["other", "test", "2"]), 0)
        self.b.tick()

    def held(self):
        with self.b.State() as s:
            return {int(k.split(":")[0]) for k in s.d.get("held", {})}

    def test_continues_its_own_stop_only_on_a_later_day(self):
        mine, hand = self.job(), self.job()
        os.kill(hand.pid, signal.SIGSTOP); until(hand, "T")
        self.reach_line()
        self.assertEqual(until(mine, "T"), "T")
        self.assertEqual(self.held(), {mine.pid})
        self.b.tick()
        self.assertEqual(state(mine), "T")          # same day: stays
        self.today = "2030-01-02"; self.b.tick()
        self.assertEqual(until(mine, "R"), "running")
        self.assertEqual(state(hand), "T")          # stopped by hand: stays
        self.assertEqual(self.held(), set())

    def test_hold_keeps_it_stopped(self):
        p = self.job(); self.reach_line(); until(p, "T")
        self.assertEqual(self.b.main(["hold", str(p.pid)]), 0)
        self.today = "2030-01-02"; self.b.tick()
        self.assertEqual(state(p), "T")
        self.assertEqual(self.b.main(["hold", str(p.pid)]), 1)

    def test_continued_by_someone_then_stopped_by_hand_is_not_touched(self):
        p = self.job(); self.reach_line(); until(p, "T")
        self.b.tick()                               # seen stopped
        self.today = "2030-01-02"
        os.kill(p.pid, signal.SIGCONT); until(p, "R")
        self.b.tick()
        os.kill(p.pid, signal.SIGSTOP); until(p, "T")
        self.b.tick()
        self.assertEqual(state(p), "T")

    def test_stays_stopped_while_the_new_day_is_at_its_line(self):
        p = self.job(); self.reach_line(); until(p, "T")
        self.today = "2030-01-02"
        with self.b.State() as s:
            s.q["other"]["test"] = 2.
        self.b.tick()
        self.assertEqual(state(p), "T")
        self.assertEqual(self.held(), {p.pid})

    def test_gone_process_is_forgotten(self):
        p = self.job(); self.reach_line(); p.kill(); p.wait()
        self.today = "2030-01-02"; self.b.tick()
        self.assertEqual(self.held(), set())


if __name__ == "__main__":
    unittest.main()
