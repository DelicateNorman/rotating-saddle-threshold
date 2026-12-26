#!/bin/sh
set -eu
cd "$(dirname "$0")"
for t in algebra check elliptic controls cross
do
    python3 -B "$t.py"
done
