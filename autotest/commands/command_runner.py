"""Runs the command tests inside the FreeCAD GUI; started by run_commands.sh.

Environment: AT_OUT results folder, AT_TC the test collection, AT_ONLY
glob(s) for "command: what", comma separated, AT_CONSOLE_LOG FreeCAD's log.
"""
import faulthandler
import fnmatch
import json
import os
import platform
import sys
import time
import traceback

import FreeCAD
import FreeCADGui
from PySide import QtCore

OUT, TC = os.environ["AT_OUT"], os.environ["AT_TC"]
sys.path.insert(0, os.path.join(TC, "autotest", "commands"))
RESULTS = os.path.join(OUT, "results.jsonl")
CURRENT = os.path.join(OUT, "current.json")
STACK = os.path.join(OUT, "stack.txt")
LIMIT = int(os.environ.get("AT_STAGE_TIMEOUT") or 300)


def write(path, text):
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)


def main():
    code = 0
    try:
        FreeCAD.ParamGet("User parameter:BaseApp/Preferences/Document").SetBool(
            "SaveAutoRecovery", False)
        import freecad.gdml
        FreeCADGui.activateWorkbench("GDML_Workbench")
        import harness
        import command_cases                      # noqa: F401  fills CASES
        harness.pump(200)
        where = os.path.dirname(os.path.realpath(freecad.gdml.__file__))
        usable, gm = harness.gmshState()
        if harness.GMSH not in ("auto", "require", "skip"):
            raise ValueError("AT_GMSH is auto, require or skip, not "
                             + harness.GMSH)
        write(os.path.join(OUT, "env.json"), json.dumps({
            "freecad": ".".join(str(v) for v in FreeCAD.Version()[:3]),
            "python": sys.version.split()[0], "gmsh": gm, "gdml": where,
            "machine": f"{platform.system()} {platform.machine()}"}, indent=1))
        done = set()
        if os.path.isfile(RESULTS):
            with open(RESULTS, encoding="utf-8") as f:
                done = {json.loads(x)["key"] for x in f if x.strip()}
        only = [x.strip() for x in os.environ.get("AT_ONLY", "").split(",")
                if x.strip()]
        for c in harness.CASES:
            if c["key"] in done or (only and not any(
                    fnmatch.fnmatch(c["key"], p) for p in only)):
                continue
            write(CURRENT, json.dumps({"key": c["key"],
                                       "command": c["command"]}))
            # where a hanging test is, for run_commands.sh to report
            stack = open(STACK, "w", encoding="utf-8")
            faulthandler.dump_traceback_later(LIMIT - 10, file=stack)
            t0 = time.time()
            status, failures = harness.runCase(c)
            faulthandler.cancel_dump_traceback_later()
            stack.close()
            with open(RESULTS, "a", encoding="utf-8") as f:
                f.write(json.dumps({
                    "key": c["key"], "command": c["command"],
                    "what": c["what"], "status": status, "known": c["known"],
                    "failures": failures,
                    "secs": round(time.time() - t0, 2)}) + "\n")
            print(f"[command] {status} {c['key']}", flush=True)
        write(os.path.join(OUT, "DONE"), time.strftime("%Y-%m-%d %H:%M:%S\n"))
        if os.path.exists(CURRENT):
            os.remove(CURRENT)
    except BaseException:
        code = 3
        write(os.path.join(OUT, "runner_error.txt"), traceback.format_exc())
    finally:
        sys.stdout.flush()
        os._exit(code)              # no "save changes?" on quitting


QtCore.QTimer.singleShot(3000, main)
