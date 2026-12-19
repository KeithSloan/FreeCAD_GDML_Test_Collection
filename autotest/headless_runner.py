# ***************************************************************************
# *   GDML export without the GUI - run by run_headless.sh with freecadcmd. *
# *                                                                         *
# *   Needs GDML export 2.3+ (exportGDML.exportWorld).  For every           *
# *   FC_test_files/*.FCStd, in ONE freecadcmd process:                     *
# *     open -> recompute (as gdml_autotest_runner.py) -> export -> export  *
# *   again, and records whether the two exports are byte-identical.  All   *
# *   files share the process, so file N is exported after N-1 others -     *
# *   the "second export in a session" case.                                *
# ***************************************************************************
import fnmatch
import glob
import json
import os
import sys
import time
import traceback

OUT = os.environ.get("AT_OUT", "")
TC = os.environ.get("AT_TC", "")
FC_SRC = os.environ.get("AT_FC_SRC") or os.path.join(TC, "FC_test_files")
ONLY = os.environ.get("AT_ONLY", "")
VIEWDATA = os.environ.get("AT_VIEWDATA", "1") != "0"

RESULTS = os.path.join(OUT, "results.jsonl")
CURRENT = os.path.join(OUT, "current.json")
_state = {"file": None}


def log(msg):
    print(f"[headless {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def heartbeat(file=None, stage=None):
    if file is not None:
        _state["file"] = file
    with open(CURRENT, "w", encoding="utf-8") as f:
        json.dump({"file": _state["file"], "stage": stage, "t": time.time()}, f)


def doneKeys():
    keys = set()
    if os.path.isfile(RESULTS):
        with open(RESULTS, encoding="utf-8") as f:
            for line in f:
                try:
                    keys.add(json.loads(line)["key"])
                except Exception:
                    pass
    return keys


def appendResult(rec):
    with open(RESULTS, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec) + "\n")


def selected(paths):
    paths = sorted(paths)
    if ONLY:
        pats = [x.strip() for x in ONLY.split(",") if x.strip()]
        paths = [p for p in paths
                 if any(fnmatch.fnmatch(os.path.basename(p), x) for x in pats)]
    return paths


def rootPart(doc):
    for obj in doc.RootObjects:
        if obj.TypeId == "App::Part":
            return obj
    return None


def readLog(gdmlPath):
    logPath = gdmlPath + ".log"
    if not os.path.isfile(logPath):
        return []
    with open(logPath, encoding="utf-8", errors="replace") as f:
        return [l.rstrip("\r\n") for l in f
                if l.startswith(("WARNING:", "ERROR:", "CRITICAL:"))]


def testFCFile(FreeCAD, exportGDML, fcPath):
    name = os.path.basename(fcPath)
    stem = name[:-6]
    rec = {"key": "fc:" + name, "kind": "fc", "file": name}
    heartbeat(file=name, stage="open")
    t0 = time.time()
    doc = None
    try:
        doc = FreeCAD.openDocument(fcPath)
        if os.environ.get("AT_REBUILD", "0") == "1":   # as gdml_autotest_runner.py
            for o in doc.Objects:
                o.touch()
            doc.recompute(None, True, True)
        else:
            doc.recompute()
        part = rootPart(doc)
        if part is None:
            raise RuntimeError("no root App::Part found")
        rec["root_part"] = part.Label
        rec["open_secs"] = round(time.time() - t0, 3)
        paths = []
        for sub in ("headless_gdml", "headless_gdml_2nd"):
            heartbeat(stage=sub)
            path = os.path.join(OUT, sub, f"{stem}-{part.Label}.gdml")
            if os.path.exists(path):
                os.remove(path)
            t1 = time.time()
            exportGDML.exportWorld(part, path)
            rec[sub + "_secs"] = round(time.time() - t1, 3)
            paths.append(path)
        with open(paths[0], "rb") as f1, open(paths[1], "rb") as f2:
            rec["rerun_same"] = f1.read() == f2.read()
        rec["log"] = readLog(paths[0])
        rec["status"] = "OK" if rec["rerun_same"] else "RERUN_DIFFERS"
        if rec["status"] == "OK" and rec["log"]:
            rec["status"] = "OK_WITH_WARNINGS"
    except BaseException:
        rec["status"] = "FAIL"
        rec["error"] = traceback.format_exc()[-4000:]
    finally:
        if doc is not None:
            try:
                FreeCAD.closeDocument(doc.Name)
            except Exception:
                pass
    appendResult(rec)
    log(f"{name}: {rec['status']}")


def main():
    if not OUT or not TC:
        raise RuntimeError("AT_OUT and AT_TC must be set")
    for d in ("headless_gdml", "headless_gdml_2nd"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)

    import FreeCAD
    import freecad.gdml.exportGDML as exportGDML
    if not hasattr(exportGDML, "exportWorld"):
        raise RuntimeError("this GDML workbench has no exportWorld "
                           "(needs GDML export 2.3)")
    # colours and mesh deviation are read from each saved file, as the GUI
    # would show them; AT_VIEWDATA=0 ignores them
    if hasattr(exportGDML, "_useSavedViewData"):
        exportGDML._useSavedViewData = VIEWDATA

    env = {"freecad": ".".join(FreeCAD.Version()[:3]), "python": sys.version.split()[0],
           "view_data": VIEWDATA, "gdml": os.path.dirname(exportGDML.__file__)}
    with open(os.path.join(OUT, "env.json"), "w", encoding="utf-8") as f:
        json.dump(env, f, indent=1)

    done = doneKeys()
    todo = [p for p in selected(glob.glob(os.path.join(FC_SRC, "*.FCStd")))
            if "fc:" + os.path.basename(p) not in done]
    for p in todo:
        testFCFile(FreeCAD, exportGDML, p)
    if os.path.exists(CURRENT):
        os.remove(CURRENT)
    with open(os.path.join(OUT, "DONE"), "w") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S\n"))
    log("all files done")


try:
    main()
except BaseException:
    msg = traceback.format_exc()
    log("runner aborted:\n" + msg)
    if OUT:
        with open(os.path.join(OUT, "runner_error.txt"), "w") as f:
            f.write(msg)
    sys.stdout.flush()
    os._exit(3)
sys.stdout.flush()
os._exit(0)
