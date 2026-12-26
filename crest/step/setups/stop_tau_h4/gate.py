"""ta_gate.py with the same stop lines as the run (Theta of the reader = Theta of the step)."""
import sys, runpy, fastA, stop; sys.argv = ["ta_gate.py"] + sys.argv[1:]; runpy.run_path(stop.os.path.join(stop.os.path.dirname(stop.os.path.dirname(stop.os.path.abspath(__file__))), "ta_gate.py"), run_name="__main__")
