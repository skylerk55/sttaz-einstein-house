#!/bin/bash
# FL-682 Stage-1 run launcher — waits for the shared heavy lock
# (~/workspace/.heavy-lock), then runs the frozen Stage-1 fits + judge.
# Queue order (Nov 30, 2026): GB-CONTINUE (running) -> FL-682 -> FL-685.
set -u
LOCK=~/workspace/.heavy-lock
LOG=~/workspace/research/sttaz-v2/fl682-build/fl682_run.log
exec >> "$LOG" 2>&1
echo "[launcher] $(date -Is) waiting for heavy lock"
while ! mkdir "$LOCK" 2>/dev/null; do sleep 60; done
echo "[launcher] $(date -Is) heavy lock acquired (pid $$)"
cd ~/workspace/research/sttaz-v2/fl682-build
export MALLOC_ARENA_MAX=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONMALLOC=malloc
~/workspace/research/sttaz-v2/venv/bin/python stage_fit.py
~/workspace/research/sttaz-v2/venv/bin/python judge.py
echo "[launcher] $(date -Is) FL-682 run + judge complete"
rmdir "$LOCK"
echo "[launcher] heavy lock released"
