#!/bin/sh
# Clean-copy test: rebuild, census+alt at 1e8 (must agree exactly),
# independent verifier.  Full census: ./census1148 1000000000000 census1e12
set -e
cd "$(dirname "$0")"
gcc -O2 -o census1148 census1148.c -lm
gcc -O2 -o alt1148 alt1148.c -lm
nice -n 10 ./census1148 100000000 clean1e8 > clean1e8.log
cat clean1e8.log
nice -n 10 ./alt1148 100000000 > clean_alt1e8.log
cat clean_alt1e8.log
python3 - <<'PY'
import re
c=open("clean1e8.log").read(); a=open("clean_alt1e8.log").read()
def grab(pat,s):
    m=re.search(pat,s); assert m,pat; return m.group(1)
for pat in [r"counts (r=.*candidates=\d+)", r"witness_j:(.*)", r"witness_fnv1a64=([0-9a-f]+)"]:
    assert grab(pat,c)==grab(pat,a.replace("alt ","")), pat
print("census vs alt at 1e8: counts, witness_j, hash IDENTICAL")
PY
nice -n 10 python3 verify.py
echo "RUN.SH PASS"
