#!/usr/bin/env bash
# The export check: export every test file in the three ways of
# CHECKLISTS.md, compare the files, and end with PASS or FAIL.
#
#   A  GUI, a fresh FreeCAD for each file
#   B  GUI, all files in one FreeCAD, each exported twice
#   C  freecadcmd, no GUI, all files in one process, each exported twice
#
#   autotest/run_export_check.sh [label] [id]
#
#   label   a versions.conf label (default: the first one)
#   id      name of this check (default export-<timestamp>); the runs are
#           autotest_results/<id>-clean, <id>-shared and <id>-headless
#
# Required before a change that touches the export, or that adds or changes
# test files, is merged or pushed: see CHECKLISTS.md.
#
# Environment (optional): AT_GEANT4=1 also loads the exports of run A in
#   Geant4 and compares the centres of mass, which then count too; AT_RESUME=1 carries on with an id that exists already; and those
#   of run_versions.sh.  AT_ONLY is for trying things out: the check then says
#   PARTIAL, not PASS.
# Quit every FreeCAD first.  Exit status 0 is PASS.
set -u
. "$(dirname "$0")/fclib.sh"

LABEL="${1:-$(at_versions | head -1 | cut -d'|' -f1)}"
ID="${2:-export-$(date +%Y%m%d-%H%M%S)}"
RESULTS="${AT_RESULTS:-$AT_TC/autotest_results}"
at_versions | grep -q "^$LABEL|" || {
    echo "run_export_check: no version '$LABEL' in versions.conf" >&2; exit 2; }
for run in clean shared headless; do
    # an existing run is resumed, not repeated: it could be of older code
    if [ -e "$RESULTS/$ID-$run" ] && [ "${AT_RESUME:-0}" != 1 ]; then
        echo "run_export_check: $RESULTS/$ID-$run exists; give another id, or AT_RESUME=1" >&2
        exit 2
    fi
done
unset AT_STAGES AT_SHARED_SESSION AT_RUN_ID

echo "== A. GUI, a fresh FreeCAD for each file"
AT_RUN_ID="$ID-clean" "$AT_DIR/run_versions.sh" "$LABEL" || exit 2
echo "== B. GUI, all files in one FreeCAD"
AT_RUN_ID="$ID-shared" AT_GEANT4=0 AT_SHARED_SESSION=1 AT_STAGES=open,export,export2,import \
    "$AT_DIR/run_versions.sh" "$LABEL" >/dev/null || exit 2
echo "== C. freecadcmd, no GUI"
AT_RUN_ID="$ID-headless" "$AT_DIR/run_headless.sh" "$LABEL" "$RESULTS/$ID-clean" >/dev/null || exit 2

"$(at_python)" "$AT_DIR/check_export.py" "$RESULTS/$ID" "$LABEL" "$AT_TC"
