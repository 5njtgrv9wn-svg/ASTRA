#!/bin/sh
# Rebuild the CRM wing/body and wing/body/horizontal-tail grids in a clean checkout.
set -eu
cd "$(dirname "$0")/.."
level=${1:-coarse}
case "$level" in
    coarse|medium) base=$level; name=crm_wbt ;;
    fine) base=fine_tail; name=crm_wbt ;;
    display) base=display; name=crm_wbt_display ;;
    *) echo "usage: $0 [coarse|medium|fine|display]" >&2; exit 2 ;;
esac
make -s -C mesh bin/genwb3d bin/gentail3d bin/check
make -s -C solver
if ! test -s model/shapes/crm_wb.bsp || ! test -s model/shapes/crm_wbt.bsp; then
    python3 tools/fetch_data.py crm
    python3 -m model.export crm_wb crm_wbt
fi
mkdir -p grids/crm_wb_v2
for l in "$base" $(if test "$level" = fine; then echo fine; fi); do
    wb=grids/crm_wb_v2/$l
    temp=$(mktemp -d grids/.wing.XXXXXXXX)
    mesh/bin/genwb3d crm_wb "$l" "$temp"
    mkdir -p "$wb"
    cp "$temp/crm_wb/$l/"* "$wb/"
    rm -r "$temp"
    if test "$l" != display; then
        mesh/bin/check "$wb"
        solver/bin/cfd --check-grid "$wb"
    fi
done
mesh/bin/gentail3d crm_wbt "$level" grids "grids/crm_wb_v2/$base"
grid="grids/$name/$level"
mesh/bin/check "$grid"
python3 solver/tools/checkgrid.py "$grid"
solver/bin/cfd --check-grid "$grid"
echo "Ready to use --grid $grid --case cases/crm_wbt.json"
