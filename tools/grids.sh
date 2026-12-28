#!/bin/sh
# Build the grids used by the stage driver, one at a time.
set -eu
cd "$(dirname "$0")/.."
case "${1:-}" in
    0|1|2a|2b|3|4a|4b) stage=$1 ;;
    *) echo "usage: $0 {0|1|2a|2b|3|4a|4b} [coarse|medium|fine|all]" >&2; exit 2 ;;
esac
case "${2:-all}" in
    all) levels='coarse medium fine' ;;
    coarse|medium|fine) levels=$2 ;;
    *) echo "unknown mesh level" >&2; exit 2 ;;
esac
mkdir -p grids runs/testgrids
make -s -C mesh
make -s -C solver
check() {
    mesh/bin/check "$1"
    solver/bin/cfd --check-grid "$1"
}
for level in $levels; do
    case "$stage" in
        0)
            case "$level" in coarse) n=68;; medium) n=136;; fine) n=272;; esac
            g=grids/flat_plate/$level
            python3 solver/tools/testgrids.py plate --out "$g" --level "$level" --cells "$n"
            solver/bin/cfd --check-grid "$g"
            if test "$level" = coarse; then
                mesh/bin/gen2d naca0012 coarse grids
                check grids/naca0012/coarse
            fi ;;
        1)
            mesh/bin/gen2d naca0012 "$level" grids
            check "grids/naca0012/$level" ;;
        2a|2b)
            mesh/bin/gen2d rae2822 "$level" grids
            g=grids/rae2822/$level
            check "$g"
            if test "$stage" = 2b; then
                sub=runs/testgrids/rae_${level}_split8
                mesh/bin/split2d "$g" "$sub"
                check "$sub"
                mesh/bin/oc2d "$g" "grids/rae2822_oc/$level"
                check "grids/rae2822_oc/$level"
            fi ;;
        3)
            mesh/bin/gen3d onera_m6 "$level" grids
            check "grids/onera_m6/$level" ;;
        4a|4b) tools/airplane.sh "$level" ;;
    esac
done
