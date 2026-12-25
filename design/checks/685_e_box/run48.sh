cd $(dirname "$0"); . ./env.sh; ulimit -v 12000000; export $(sed -n 3p run.sh | sed 's/^export //' | sed 's/N=24 NC=16 M=24 NTH=1024/N=48 NC=32 M=96 NTH=2048/'); exec $PY -s run48.py
