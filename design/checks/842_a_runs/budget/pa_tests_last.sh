#!/bin/bash
cd @A@/wt-pa; export PYTHONPATH=@A@/venv-sci/lib/python3.13/site-packages PYTHONDONTWRITEBYTECODE=1
@A@/budget/pa_bits.sh; exec @PY@ -m pytest -q -x -p no:cacheprovider -p no:xdist --basetemp=@A@/budget/pa_tests crest/step/tests
