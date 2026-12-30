#!/usr/bin/env bash
# Test the GDML menu commands (from Set Material down) in the FreeCAD GUI and
# write a report.  A crash or a hang costs one test: FreeCAD is relaunched for
# the rest.
#
#   autotest/run_commands.sh                 every FreeCAD in versions.conf
#   autotest/run_commands.sh fc-26.3         one of them
#   AT_ONLY='*Gmsh*' autotest/run_commands.sh    tests whose name matches
#   AT_GMSH=require autotest/run_commands.sh     fail without gmsh; the default,
#                                            auto, skips the tests that need it;
#                                            skip never runs them
#
# Environment: AT_RESULTS, AT_RUN_ID, AT_VERSIONS_CONF, AT_HEADLESS_X and
# AT_ALLOW_RUNNING_FREECAD as for run_versions.sh; AT_STAGE_TIMEOUT is the
# seconds one test may take (300).
#
# Quit every FreeCAD first.  Exit code 0 only if no test fails.
set -u
. "$(dirname "$0")/fclib.sh"
TIMEOUT="${AT_STAGE_TIMEOUT:-300}"; export AT_STAGE_TIMEOUT="$TIMEOUT"
RUN_DIR="${AT_RESULTS:-$AT_TC/autotest_results}/${AT_RUN_ID:-commands-$(date +%Y%m%d-%H%M%S)}"
PY="$(at_python)"

RUNNING="$(echo $(pgrep -x FreeCAD 2>/dev/null; pgrep -x freecad 2>/dev/null))"
if [ -n "$RUNNING" ] && [ "${AT_ALLOW_RUNNING_FREECAD:-0}" != 1 ]; then
    echo "run_commands: FreeCAD is already running (pid $RUNNING) - quit it first." >&2
    exit 1
fi
mkdir -p "$RUN_DIR"
if [ "$(uname)" = Darwin ]; then
    mtime() { stat -f %m "$1" 2>/dev/null || date +%s; }
else
    mtime() { stat -c %Y "$1" 2>/dev/null || date +%s; }
fi
say() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$RUN_DIR/run.log"; }

run_one() {
    local label="$1" path="$2" out="$RUN_DIR/$1" gui pid start age reason
    local launches=0
    gui="$(at_gui_bin "$path")"
    [ -x "$gui" ] || { say "$label: no executable at $gui - skipped"; return; }
    mkdir -p "$out"
    while [ ! -f "$out/DONE" ]; do
        launches=$((launches + 1))
        [ "$launches" -gt 40 ] && { say "$label: too many restarts"; break; }
        say "$label: launching FreeCAD"
        rm -f "$out/runner_error.txt" "$out/current.json"
        set -- "$gui" --log-file "$out/console.log" "$AT_DIR/commands/command_runner.py"
        [ "${AT_HEADLESS_X:-0}" = 1 ] && set -- xvfb-run -a -s "-screen 0 1600x1200x24" "$@"
        AT_OUT="$out" AT_TC="$AT_TC" AT_CONSOLE_LOG="$out/console.log" \
            "$@" </dev/null >>"$out/freecad.log" 2>&1 &
        pid=$!; start=$(date +%s); reason=CRASH
        while kill -0 "$pid" 2>/dev/null; do
            sleep 1
            if [ -f "$out/current.json" ]; then age=$(( $(date +%s) - $(mtime "$out/current.json") ))
            else age=$(( $(date +%s) - start )); fi
            if [ "$age" -gt "$TIMEOUT" ]; then
                reason=TIMEOUT
                pkill -9 -P "$pid" 2>/dev/null; kill -9 "$pid" 2>/dev/null
            fi
        done
        wait "$pid" 2>/dev/null
        cat "$out/console.log" >> "$out/console_all.log" 2>/dev/null
        [ -f "$out/DONE" ] && break
        if [ -f "$out/runner_error.txt" ]; then
            say "$label: the runner stopped:"; cat "$out/runner_error.txt"; break
        fi
        if [ ! -f "$out/current.json" ]; then
            say "$label: FreeCAD ended before the first test. Open it once by hand"
            say "        to clear any first-run dialogs."; break
        fi
        "$PY" "$AT_DIR/commands/report.py" --abort "$out" "$reason" | tee -a "$RUN_DIR/run.log"
    done
}

at_versions > "$RUN_DIR/versions.txt"
exec 3< "$RUN_DIR/versions.txt"
while IFS='|' read -r label path <&3; do
    if [ $# -gt 0 ]; then
        case " $* " in *" $label "*) ;; *) continue ;; esac
    fi
    run_one "$label" "$path"
done
exec 3<&-

"$PY" "$AT_DIR/commands/report.py" "$RUN_DIR"
status=$?
say "report: $RUN_DIR/report.md"
exit $status
