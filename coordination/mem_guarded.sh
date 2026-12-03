#!/usr/bin/env bash
# Runs a command and stops it when the host's available memory falls under a floor (CLAUDE.md "Gotchas": beside each
# lane, a guard that stops the host's own lanes when available memory falls under about 30 GB on hal).
#
# Usage: coordination/mem_guarded.sh <min available GB> <command> [args...]
#
# The command runs in its own process group; every 30 s MemAvailable (/proc/meminfo) is read, and below the floor the
# group gets SIGTERM (then SIGKILL after 60 s). Exits with the command's status (143 when the guard stopped it).
# Meant to run under systemd-run --user -p OOMScoreAdjust=1000 (so that earlyoom takes it first), e.g.
#   systemd-run --user --unit=<name> -p OOMScoreAdjust=1000 -p Nice=10 --working-directory=$PWD \
#       --setenv=OMP_NUM_THREADS=17 --setenv=OMP_THREAD_LIMIT=17 --setenv=PYTHONUNBUFFERED=1 \
#       -p StandardOutput=append:$PWD/outputs/<log> -p StandardError=append:$PWD/outputs/<log> \
#       coordination/mem_guarded.sh 30 ./venv/bin/python -u -m experiments.<module> ...
set -u
if [ "$#" -lt 2 ]; then
    echo "usage: $0 <min available GB> <command> [args...]" >&2
    exit 2
fi
min_gb="$1"
shift
setsid "$@" &
pid=$!
poll=30
while kill -0 "$pid" 2>/dev/null; do
    avail_gb=$(awk '/^MemAvailable:/ {printf "%d", $2 / 1048576}' /proc/meminfo)
    if [ -n "$avail_gb" ] && [ "$avail_gb" -lt "$min_gb" ]; then
        echo "mem_guarded: MemAvailable ${avail_gb} GB < ${min_gb} GB at $(date '+%Y-%m-%d %H:%M:%S'); stopping $*" >&2
        kill -TERM -- "-$pid" 2>/dev/null
        for _ in $(seq 60); do
            kill -0 "$pid" 2>/dev/null || break
            sleep 1
        done
        kill -KILL -- "-$pid" 2>/dev/null
        wait "$pid"
        exit 143
    fi
    sleep "$poll" &
    wait $! 2>/dev/null
done
wait "$pid"
