#!/bin/bash
# Queue after retry round 1 (27 Nov, user's go): round 3 (time-capped twists, 2 at a time, 15 GB, 5.5 h cap),
# then round 2 (out-of-memory twists, 30 GB alone, 4 h cap), then the Theorem-9 pipeline check (20 GB, 6 h cap).
# Kept as a file so no watcher's pkill/pgrep pattern can match this queue's own command line.
PY=~/spc4-lab/venv/bin/python
while pgrep -f "[t]wist_retry.py" >/dev/null; do sleep 60; done
echo "$(date +%H:%M:%S) round 1 over; round 3: time-capped twists, 2 at a time, heap 15g, cap 19800 s"
cd ~/spc4-lab/tools/fastfinish && caffeinate -i -s $PY twist_capped.py 2 15g 19800 2>&1 | grep -v -i warning
echo "$(date +%H:%M:%S) round 3 over; round 2: out-of-memory twists, 30 GB, one at a time, cap 14400 s"
caffeinate -i -s $PY twist_retry.py 3 10g 10800 30g 14400 2>&1 | grep -v -i warning
echo "$(date +%H:%M:%S) round 2 over; starting the Theorem-9 rerun (pipeline check, expected 0)"
cd ~/spc4-lab/scratch/thm9test && caffeinate -i -s $PY thm9_rerun.py
echo "$(date +%H:%M:%S) queue done"
