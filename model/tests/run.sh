#!/bin/sh
# Every model test module, all at once: sh model/tests/run.sh
cd "$(dirname "$0")/../.." || exit 1
d=$(mktemp -d)
for f in model/tests/test_*.py; do
  m=$(basename "$f" .py)
  (python3 -m unittest "model.tests.$m" >"$d/$m" 2>&1; echo $? >"$d/$m.code") &
done
wait
bad=0
for f in model/tests/test_*.py; do
  m=$(basename "$f" .py)
  c=$(cat "$d/$m.code")
  echo "$m: $(grep -E '^(Ran|OK|FAILED)' "$d/$m" | tr '\n' ' ')"
  [ "$c" = 0 ] || { bad=1; cat "$d/$m"; }
done
rm -r "$d"
exit $bad
