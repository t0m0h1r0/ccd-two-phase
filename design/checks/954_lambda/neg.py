"""Failing examples of the guard (run by tools.py as a child): 'early' = numpy before the pin; 'two' = BLAS set to 2 threads after the pin."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import guard
if sys.argv[1] == "early":
    import numpy
    guard.pin()
else:
    guard.pin(); guard.verify()
    for _, _, s in guard.blas(): s(2)
    guard.verify()
print("NOT STOPPED")
