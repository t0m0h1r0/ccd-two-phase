cd $(dirname $0); for N in 24 36 48; do RHO=1 RUNPFX=r1 bash run_s.sh $N > s1_$N.txt 2>&1 || { tail -20 s1_$N.txt; exit 1; }; grep "^N \|peak" s1_$N.txt; done
