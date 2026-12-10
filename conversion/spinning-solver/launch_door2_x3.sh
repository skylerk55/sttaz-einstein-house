#!/bin/bash
# Door-2 x3 LICENCE chain launcher (Gate 2 spinning conversion) -- Dec 3, 2026.
# Heavy-slot discipline (pattern of launch_door2_x2.sh): waits until
# (a) no other venv python compute process is running, AND (b) the shared
# heavy lock ~/workspace/.heavy-lock can be mkdir'd; owner tag
# 'DOOR2-X3'; memsafe env; setsid-detached when invoked via setsid/nohup
# by the coordinator; releases the lock on exit.
LOG="$HOME/workspace/research/sttaz-v2/fl-spin-build/door2_x3_launcher.log"
LOCK="$HOME/workspace/.heavy-lock"
echo "$(date -u) launcher started pid $$; waiting for heavy slot (no venv compute + lock free)" >> "$LOG"
while true; do
  if pgrep -f 'research/sttaz-v2/venv/bin/python' >/dev/null 2>&1; then
    sleep 30; continue
  fi
  if mkdir "$LOCK" 2>/dev/null; then
    if pgrep -f 'research/sttaz-v2/venv/bin/python' >/dev/null 2>&1; then
      rm -rf "$LOCK"; sleep 30; continue
    fi
    break
  fi
  sleep 30
done
echo "DOOR2-X3 $$" > "$LOCK/owner"
echo "$(date -u) heavy slot acquired; starting door2 x3 chain" >> "$LOG"
cd "$HOME/workspace/research/sttaz-v2/fl-spin-build" || { rm -rf "$LOCK"; exit 1; }
MALLOC_ARENA_MAX=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
MKL_NUM_THREADS=2 PYTHONMALLOC=malloc \
"$HOME/workspace/research/sttaz-v2/venv/bin/python" run_door2_x3_chain.py \
  >> "$HOME/workspace/research/sttaz-v2/fl-spin-build/door2_x3_stdout.log" 2>&1
rc=$?
echo "$(date -u) door2 x3 chain exited rc=$rc" >> "$LOG"
rm -rf "$LOCK"
echo "$(date -u) lock released" >> "$LOG"
