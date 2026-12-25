#!/bin/bash
cd "$(dirname "$0")"; for d in ${@:-1e-3 1e-6}; do echo "== DR $d"; DR=$d U0=.6 U1=.8 STEPS=320 CQ=.001 ./run_7.sh 24 rows7.py || exit 1; done
