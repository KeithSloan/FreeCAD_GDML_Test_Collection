#!/usr/bin/env bash
# Export every FC_test_files/*.FCStd to GDML with freecadcmd (no GUI), twice
# per file in one process, and compare with a GUI run.  Needs a GDML
# workbench with export 2.3 (exportGDML.exportWorld).
#
#   autotest/run_headless.sh [label] [gui_run_dir]
#
#   label        a versions.conf label (default: the first one)
#   gui_run_dir  a finished run_versions.sh run (autotest_results/<run>) to
#                compare with; its <label>/exported_gdml are the GUI exports
#
# Environment (optional): AT_RESULTS, AT_RUN_ID (default headless-<timestamp>),
#   AT_ONLY, AT_VIEWDATA=0 (ignore colours/deviation saved in the files),
#   AT_MAX_RESTARTS (default 25), AT_FILE_TIMEOUT (secs per file, default 900)
# freecadcmd does not open windows, so other FreeCADs may stay open.
set -u
. "$(dirname "$0")/fclib.sh"

LABEL="${1:-}"
GUI_RUN="${2:-}"
RUN_ID="${AT_RUN_ID:-headless-$(date +%Y%m%d-%H%M%S)}"
RUN_DIR="${AT_RESULTS:-$AT_TC/autotest_results}/$RUN_ID"
MAX_RESTARTS="${AT_MAX_RESTARTS:-25}"
FILE_TIMEOUT="${AT_FILE_TIMEOUT:-900}"
PY="$(at_python)"

line="$(at_versions | if [ -n "$LABEL" ]; then grep "^$LABEL|"; else head -1; fi)"
[ -z "$line" ] && { echo "run_headless: no version '$LABEL' in versions.conf" >&2; exit 1; }
LABEL="${line%%|*}"
CMD="$(at_cmd_bin "${line#*|}")"
[ -z "$CMD" ] && { echo "run_headless: no freecadcmd for $LABEL (${line#*|})" >&2; exit 1; }

out="$RUN_DIR/$LABEL"
mkdir -p "$out"
if [ "$(uname)" = Darwin ]; then mtime() { stat -f %m "$1" 2>/dev/null || date +%s; }; else mtime() { stat -c %Y "$1" 2>/dev/null || date +%s; }; fi
say() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$RUN_DIR/run.log"; }

restarts=0
while [ ! -f "$out/DONE" ]; do
    if [ -f "$out/current.json" ]; then
        "$PY" "$AT_DIR/record_abort.py" "$out" "CRASH" "previous-run" >>"$RUN_DIR/run.log" 2>&1
    fi
    say "$LABEL: freecadcmd (restart $restarts) $CMD"
    rm -f "$out/runner_error.txt"
    AT_OUT="$out" AT_TC="$AT_TC" "$CMD" "$AT_DIR/headless_runner.py" </dev/null >>"$out/freecadcmd.log" 2>&1 &
    pid=$!
    reason=""
    while kill -0 "$pid" 2>/dev/null; do
        sleep 5
        if [ -f "$out/current.json" ] && [ $(( $(date +%s) - $(mtime "$out/current.json") )) -gt "$FILE_TIMEOUT" ]; then
            reason="TIMEOUT"; say "$LABEL: file stuck - killing freecadcmd"
            kill -9 "$pid" 2>/dev/null; break
        fi
    done
    wait "$pid" 2>/dev/null
    rc=$?
    [ -f "$out/DONE" ] && break
    if [ -f "$out/runner_error.txt" ]; then say "$LABEL: runner aborted - see $out/runner_error.txt"; break; fi
    "$PY" "$AT_DIR/record_abort.py" "$out" "${reason:-CRASH}" "$rc" >>"$RUN_DIR/run.log" 2>&1 || {
        say "$LABEL: freecadcmd exited ($rc) before reaching a file - stopping"; break; }
    tail -1 "$RUN_DIR/run.log"
    restarts=$(( restarts + 1 ))
    [ "$restarts" -gt "$MAX_RESTARTS" ] && { say "$LABEL: too many restarts"; break; }
done

"$PY" "$AT_DIR/compare_headless.py" "$out" ${GUI_RUN:+"$GUI_RUN/$LABEL"} | tee "$RUN_DIR/report.md"
