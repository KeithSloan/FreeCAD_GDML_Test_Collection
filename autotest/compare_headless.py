"""Report on a run_headless.sh run, optionally against a GUI run.

    python3 autotest/compare_headless.py <headless_out> [<gui_out>]

headless_out: autotest_results/<run>/<label> of run_headless.sh
gui_out:      autotest_results/<run>/<label> of run_versions.sh (exported_gdml/)

Checks, per file: the 2nd export in the session equals the 1st; every
solidref / volumeref / boolean operand in the file is defined in it, and
nothing is defined twice (DUPLICATE_NAMES); and, with gui_out, the headless export equals the GUI export (or differs only in
colour auxiliaries).  Prints markdown.  Pure standard library.
"""
import difflib
import json
import os
import re
import sys
import xml.etree.ElementTree as ET

from compare import duplicateNames

COLOR_RE = re.compile(rb'\s*<auxiliary auxtype="Color" auxvalue="[^"]*"\s*/>')


def danglingRefs(path):
    try:
        root = ET.parse(path).getroot()
    except Exception as e:
        return [f"parse error: {e}"]
    solids, structure = root.find("solids"), root.find("structure")
    if solids is None or structure is None:
        return []
    sol = {e.get("name") for e in solids}
    vols = {e.get("name") for e in structure if e.tag in ("volume", "assembly")}
    out = []
    for v in structure.iter("volume"):
        r = v.find("solidref")
        if r is not None and r.get("ref") not in sol:
            out.append(f"solidref {r.get('ref')} (volume {v.get('name')})")
    for r in structure.iter("volumeref"):
        if r.get("ref") not in vols:
            out.append(f"volumeref {r.get('ref')}")
    for s in solids:
        for tag in ("first", "second", "solidref"):
            for r in s.iter(tag):
                if r.get("ref") not in sol:
                    out.append(f"{tag} {r.get('ref')} (solid {s.get('name')})")
    return out


def firstDiff(a, b):
    al = a.decode("utf-8", "replace").splitlines()
    bl = b.decode("utf-8", "replace").splitlines()
    for line in difflib.unified_diff(al, bl, "gui", "headless", n=0, lineterm=""):
        if line.startswith(("+", "-")) and not line.startswith(("+++", "---")):
            return line.strip()[:160]
    return ""


def main():
    hl = sys.argv[1]
    gui = sys.argv[2] if len(sys.argv) > 2 else None
    recs = []
    with open(os.path.join(hl, "results.jsonl"), encoding="utf-8") as f:
        for line in f:
            try:
                recs.append(json.loads(line))
            except ValueError:
                pass
    env = {}
    if os.path.isfile(os.path.join(hl, "env.json")):
        with open(os.path.join(hl, "env.json"), encoding="utf-8") as f:
            env = json.load(f)

    print(f"# Headless GDML export - {os.path.basename(os.path.dirname(hl.rstrip('/')))}\n")
    print(f"FreeCAD {env.get('freecad', '?')}, Python {env.get('python', '?')}, "
          f"view data {env.get('view_data', '?')}, GDML {env.get('gdml', '?')}\n")
    if gui:
        print(f"Compared with GUI exports in `{gui}/exported_gdml`.\n")

    counts = {}
    rows = []
    for r in sorted(recs, key=lambda r: r["file"]):
        st = r.get("status", "?")
        stem = r["file"][:-6]
        part = r.get("root_part")
        path = os.path.join(hl, "headless_gdml", f"{stem}-{part}.gdml") if part else None
        refs = danglingRefs(path) if path and os.path.isfile(path) else []
        dup = duplicateNames(path) if path and os.path.isfile(path) else []
        if dup:
            st = "DUPLICATE_NAMES"
        if refs:
            st = "DANGLING_REFS"
        vsGui, note = "", ""
        if gui and path and os.path.isfile(path):
            gpath = os.path.join(gui, "exported_gdml", os.path.basename(path))
            if not os.path.isfile(gpath):
                vsGui = "no GUI export"
            else:
                with open(path, "rb") as f:
                    a = f.read()
                with open(gpath, "rb") as f:
                    g = f.read()
                if a == g:
                    vsGui = "same"
                elif COLOR_RE.sub(b"", a) == COLOR_RE.sub(b"", g):
                    vsGui = "colours only"
                else:
                    vsGui = "DIFFERENT"
                    note = firstDiff(g, a)
                gref = danglingRefs(gpath)
                if gref:
                    note = (note + "; " if note else "") + f"GUI export: {gref[0]}"
        if refs:
            note = (note + "; " if note else "") + ", ".join(refs[:3])
        if dup:
            note = (note + "; " if note else "") + "defined twice: " + ", ".join(dup[:3])
        if r.get("error"):
            note = (note + "; " if note else "") + r["error"].strip().splitlines()[-1][:160]
        key = st + (f" / {vsGui}" if vsGui else "")
        counts[key] = counts.get(key, 0) + 1
        secs = r.get("headless_gdml_secs", "")
        rows.append(f"| {r['file']} | {st} | {r.get('rerun_same', '')} | {vsGui} | {secs} | {note} |")

    print("| result | files |\n|---|---|")
    for k in sorted(counts):
        print(f"| {k} | {counts[k]} |")
    print("\n| file | status | 2nd export same | vs GUI | export s | notes |")
    print("|---|---|---|---|---|---|")
    print("\n".join(rows))


if __name__ == "__main__":
    main()
