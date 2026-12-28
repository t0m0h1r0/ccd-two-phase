#!/bin/bash
# V_980_m4d_awase.sh DAI OUT：DAI = 版 X の design/checks/980_dai、OUT = 空の置き場。PYTHON = requirements/cpu.lock の numpy・scipy。台帳を通して呼ぶ
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); export DAI=$1; o=${2%/}; bad=0; [ ! -e "$o" ] || [ -z "$(ls -A "$o")" ] || { echo "空の置き場が要る"; exit 2; }; mkdir -p "$o"
for n in MD_l_16_1 MD_h_16_1; do ( ulimit -v 4194304; bash "$DAI/go980.sh" "$o/$n" run --steps 3 --kazu "$DAI/tameshi_kazu.json" ) || exit 3; done
"$PYTHON" -B "$me/V_980_m4d_awase.py" kiroku "$o/MD_l_16_1" "$o/MD_h_16_1" || bad=1
for n in MD_l_16_1 MD_h_16_1; do ( e=$("$PYTHON" -B "$DAI/kotei980.py" --env $n --kazu "$DAI/tameshi_kazu.json") || exit 3; source "$DAI/../../../crest/step/env.sh" theoremA 16 1; export PYTHONPATH=$DAI/../../../crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e; exec "$PYTHON" -B "$me/V_980_m4d_awase.py" chikara "$o/$n" ) || bad=1; done
exit $bad
