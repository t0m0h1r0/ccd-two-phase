#!/bin/bash
cd ${A}/cstop; until ../budget/ledger.sh ask n24_128 .5 1.3 > /dev/null; do sleep 20; done; SHIFT=0 ./run128.sh 24 2 tac128.py runs/n24_128 2>&1 | tail -2; SHIFT=0 ./run128.sh 24 2 tac128_gate.py runs/n24_128 2>&1 | tail -2; ../budget/ledger.sh show | grep -o '"n24_128": [^]]*'; ../budget/ledger.sh done n24_128 > /dev/null; wc -l < runs/n24_128/gate.jsonl; date -u
