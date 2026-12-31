#!/bin/bash
set -euo pipefail
dest="$1"
export LEAN_PATH="$PWD/$dest"
unset LEAN_NUM_THREADS
ulimit -c 0
lean --version > "$dest/version.txt"
grep -F 'version 4.36.0' "$dest/version.txt"
lean -j1 -o "$dest/Carry.olean" Carry.lean > "$dest/lean.log" 2>&1
leanchecker -v Carry > "$dest/checker.log" 2>&1
cat "$dest/lean.log"
tail -4 "$dest/checker.log"
