#!/bin/bash
#SBATCH --job-name=scb_gate
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --output=logs/password_gate_check_%j.out
# Starts scBrowser twice (with and without APP_PASSWORD) and runs checks/password_gate_check.py.
set -u
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
PY=$HOME/miniconda3/envs/scBrowser/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

wait_up() { for _ in $(seq 120); do curl -s -o /dev/null "http://127.0.0.1:$1/" && return 0; sleep 1; done; return 1; }
rc=0

PW="gate-test-$RANDOM"
APP_PASSWORD="$PW" $PY -m shiny run --port 8621 app/app.py > logs/gate_server_pw.log 2>&1 &
S1=$!
wait_up 8621 && $PY checks/password_gate_check.py 8621 "$PW" || rc=1
kill $S1; wait $S1 2>/dev/null

env -u APP_PASSWORD $PY -m shiny run --port 8622 app/app.py > logs/gate_server_open.log 2>&1 &
S2=$!
wait_up 8622 && $PY checks/password_gate_check.py 8622 --open || rc=1
kill $S2; wait $S2 2>/dev/null
exit $rc
