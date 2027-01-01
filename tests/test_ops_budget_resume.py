"""#1055: on a new day the meter continues what it stopped at the line of the day, one a round, and nothing else;
in doubt the process stays stopped. Real signals go only to sleeping processes this test starts under a temporary
root; the ledger is a temporary one."""
import importlib.util, os, signal, subprocess, sys, tempfile, time, unittest
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "tools" / "ops" / "budget.py"
JOB = "import time\nwhile True: time.sleep(.05)"


def state(p):
    s = open(f"/proc/{p.pid}/stat").read()
    return s[s.rindex(")") + 2]


def until(p, stopped):
    for _ in range(300):
        if (state(p) == "T") == stopped:
            return state(p) == "T"
        time.sleep(.01)
    return state(p) == "T"


@unittest.skipUnless(os.path.exists("/proc/self/task"), "needs /proc")
class Resume(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory(); self.addCleanup(t.cleanup)
        self.root, here = Path(t.name).resolve() / "root", Path(t.name).resolve() / "ledger"
        self.root.mkdir(); here.mkdir()
        env = dict(BUDGET_ROOT=str(self.root), BUDGET_DIR=str(here), BUDGET_PAUSE=str(self.root), BUDGET_LIMIT="1",
                   BUDGET_RAISE="1 0 0", BUDGET_GB_RAISE="1 0 0", BUDGET_MIN="-1", BUDGET_LOOSE="record")
        old = dict(os.environ); os.environ.update(env)
        self.addCleanup(lambda: (os.environ.clear(), os.environ.update(old)))
        spec = importlib.util.spec_from_file_location("budget_under_test", SRC)
        self.b = importlib.util.module_from_spec(spec); spec.loader.exec_module(self.b)
        self.today = "2030-01-01"; self.b.day = lambda: self.today
        self.b.available = lambda: 100.

    def job(self, name=None, gb=1, cwd=None):
        """A sleeping process; with a name, it has a reservation of that name."""
        if name:
            self.b.tick()
            self.assertEqual(self.b.main(["ask", name, "0.01", str(gb)]), 0)
        p = subprocess.Popen([sys.executable, "-I", "-c", JOB] + ([name] if name else []), cwd=cwd or self.root)
        self.addCleanup(lambda: (p.kill(), p.wait()))
        time.sleep(.2)
        return p

    def reach_line(self, *jobs):
        self.b.tick()
        self.assertEqual(self.b.main(["other", "test", "2"]), 0)
        self.b.tick()
        for p in jobs:
            self.assertTrue(until(p, True))

    def next_day(self, rounds=1):
        self.today = "2030-01-02"
        for _ in range(rounds):
            self.b.tick()

    def data(self):
        with self.b.State() as s:
            return {int(k.split(":")[0]): e for k, e in s.d.get("held", {}).items()}

    def stays(self, p, why):
        self.next_day(2)
        self.assertTrue(until(p, True))
        time.sleep(.1)
        self.assertEqual(state(p), "T")
        self.assertIn(why, self.data()[p.pid]["why"])

    def test_continues_its_own_stop_only_on_a_later_day(self):
        hand, mine = self.job("hand"), self.job("mine")
        os.kill(hand.pid, signal.SIGSTOP); until(hand, True)
        self.reach_line(mine)
        self.assertEqual(set(self.data()), {mine.pid})
        with self.b.State() as s:
            s.q["other"]["test"] = -5.          # same day, below the line: still not
        self.b.tick()
        self.assertEqual(state(mine), "T")
        self.next_day()
        self.assertFalse(until(mine, False))
        self.assertEqual(state(hand), "T")

    def test_one_a_round(self):
        a, b = self.job("a"), self.job("b")
        self.reach_line(a, b)
        self.next_day()
        time.sleep(.2)
        self.assertEqual(sorted([state(a), state(b)]), ["S", "T"])
        self.b.tick()
        self.assertFalse(until(a, False)); self.assertFalse(until(b, False))

    def test_hold(self):
        p = self.job("a"); self.reach_line(p)
        self.assertEqual(self.b.main(["hold", str(p.pid)]), 0)
        self.next_day()
        self.assertEqual(state(p), "T")
        self.assertEqual(self.b.main(["hold", str(p.pid)]), 1)

    def test_continued_and_stopped_while_the_meter_did_not_look(self):
        p = self.job("a"); self.reach_line(p)
        os.kill(p.pid, signal.SIGCONT); until(p, False); time.sleep(.2)
        os.kill(p.pid, signal.SIGSTOP); until(p, True)
        self.stays(p, "continued it and stopped it again")

    def test_seen_running_is_forgotten(self):
        p = self.job("a"); self.reach_line(p)
        with self.b.State() as s:
            s.q["other"]["test"] = -5.
        os.kill(p.pid, signal.SIGCONT); until(p, False); self.b.tick()
        self.assertEqual(self.data(), {})

    def test_stop_flag(self):
        d = self.root / "run"; d.mkdir()
        p = self.job("a", cwd=d); self.reach_line(p)
        (self.root / "halt").touch()
        self.stays(p, "halt")

    def test_without_a_reservation(self):
        p = self.job(); self.reach_line(p)
        self.stays(p, "reservation")

    def test_reservation_released_even_if_taken_again(self):
        p = self.job("a"); self.reach_line(p)
        self.assertEqual(self.b.main(["done", "a"]), 0)
        with self.b.State() as s:
            s.d["reserved"]["a"] = dict(h=0.01, GB=1, used=0., day=self.today)
        self.stays(p, "reservation")

    def test_parent_gone(self):
        code = f"import subprocess,sys,time\nc=subprocess.Popen([sys.executable,'-I','-c',{JOB!r},'kid'])\nprint(c.pid,flush=True)\ntime.sleep(60)"
        self.b.tick(); self.assertEqual(self.b.main(["ask", "kid", "0.01", "1"]), 0)
        parent = subprocess.Popen([sys.executable, "-I", "-c", code], cwd=self.root, stdout=subprocess.PIPE)
        self.addCleanup(lambda: (parent.kill(), parent.wait(), parent.stdout.close()))
        kid = int(parent.stdout.readline()); self.addCleanup(lambda: os.kill(kid, signal.SIGKILL))
        time.sleep(.2); self.reach_line()
        parent.kill(); parent.wait()
        self.next_day(2); time.sleep(.1)
        self.assertEqual(self.data()[kid]["why"], "its parent is gone")

    def test_memory_line(self):
        p = self.job("a", gb=20); self.reach_line(p)
        with self.b.State() as s:
            s.d["reserved"]["other"] = dict(h=0., GB=10, used=0., day=self.today)
        self.stays(p, "memory")

    def test_little_memory_available(self):
        p = self.job("a"); self.reach_line(p)
        self.b.available = lambda: 15.
        self.stays(p, "memory")

    def test_day_already_at_its_line(self):
        p = self.job("a"); self.reach_line(p)
        self.today = "2030-01-02"
        with self.b.State() as s:
            s.q["other"]["test"] = 2.
        sent = []
        real = os.kill
        self.b.os.kill = lambda pid, sig: (sent.append(sig), real(pid, sig))
        self.addCleanup(setattr, os, "kill", real)
        self.b.tick()
        self.assertNotIn(signal.SIGCONT, sent)
        self.assertIn("line", self.data()[p.pid]["why"])

    def test_loose_stop_is_not_continued(self):
        self.b.LOOSE = "stop"
        p = self.job(); self.b.tick()
        self.assertTrue(until(p, True))
        self.assertEqual(self.data(), {})
        self.next_day()
        self.assertEqual(state(p), "T")

    def test_reused_pid_and_gone_process(self):
        p = self.job("a"); self.reach_line(p)
        with self.b.State() as s:
            k, e = next(iter(s.d["held"].items())); del s.d["held"][k]
            s.d["held"][f"{p.pid}:1"] = e
        self.next_day()
        self.assertEqual(state(p), "T")
        self.assertEqual(self.data(), {})


if __name__ == "__main__":
    unittest.main()
