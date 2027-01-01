"""Compare the three runs of run_export_check.sh and print PASS or FAIL.

    check_export.py <results>/<id> <label> <test collection>

Writes <id>-clean/export_check.md.  Exit status 0 is PASS.
"""
import glob
import json
import os
import re
import sys

from compare_headless import danglingRefs, duplicateNames

GOOD = ("OK", "OK_WITH_WARNINGS")
NUMBER = re.compile(rb"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
TOLERANCE = 1e-9        # mm: differences below this are rounding


# Centres of mass that differ for a known reason: CHECKLISTS.md, known differences
KNOWN_DIFF = ("Sweep.FCStd",)


def results(run, name="results.jsonl", key="key"):
    recs = {}
    path = os.path.join(run, name)
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as f:
            for line in f:
                try:
                    rec = json.loads(line)
                except ValueError:
                    continue
                recs[rec[key]] = rec
    return recs


def compare(a, b):
    """'same', 'rounding' or 'DIFFERENT' for two files."""
    with open(a, "rb") as f:
        a = f.read()
    with open(b, "rb") as f:
        b = f.read()
    if a == b:
        return "same"
    if NUMBER.sub(b"#", a) != NUMBER.sub(b"#", b):
        return "DIFFERENT"
    for x, y in zip(NUMBER.findall(a), NUMBER.findall(b)):
        if x != y and abs(float(x) - float(y)) > TOLERANCE:
            return "DIFFERENT"
    return "rounding"


def compareFolders(a, b):
    """The files of two folders by result, with those in only one of them."""
    names = [{os.path.basename(p) for p in glob.glob(os.path.join(d, "*.gdml"))}
             for d in (a, b)]
    found = {"same": [], "rounding": [], "DIFFERENT": [],
             "missing": sorted(names[0] ^ names[1])}
    for name in sorted(names[0] & names[1]):
        found[compare(os.path.join(a, name), os.path.join(b, name))].append(name)
    return found


def main():
    base, label, tc = sys.argv[1:4]
    run = {k: os.path.join(f"{base}-{k}", label)
           for k in ("clean", "shared", "headless")}
    recs = {k: results(d) for k, d in run.items()}
    fc = {"fc:" + os.path.basename(p)
          for p in glob.glob(os.path.join(tc, "FC_test_files", "*.FCStd"))}
    gdml = {"gdml:" + os.path.basename(p)
            for p in glob.glob(os.path.join(tc, "test_gdml_files", "*.gdml"))}
    partial = bool(os.environ.get("AT_ONLY"))
    lines, bad = [], []

    def problem(text, names=()):
        names = list(names)
        bad.append(f"- {text}" + (": " + ", ".join(names[:12]) if names else "")
                   + (f" and {len(names) - 12} more" if len(names) > 12 else ""))

    titles = {"clean": "A. GUI, a fresh FreeCAD for each file",
              "shared": "B. GUI, all files in one FreeCAD",
              "headless": "C. freecadcmd, no GUI"}
    for k, title in titles.items():
        good = sum(r["status"] in GOOD for r in recs[k].values())
        lines.append(f"| {title} | {good} of {len(recs[k])} exported |")
        if not recs[k] or not os.path.isfile(os.path.join(run[k], "DONE")):
            problem(f"{title}: did not finish")
        failed = [f"{r['file']} ({r['status']})" for r in recs[k].values()
                  if r["status"] not in GOOD]
        if failed:
            problem(f"{title}: failed", failed)
        if not partial:
            left = (fc if k == "headless" else fc | gdml) - set(recs[k])
            if left:
                problem(f"{title}: not tested", sorted(left))

    pairs = (("B the same as A", "clean", "exported_gdml", "shared", "exported_gdml"),
             ("B the same as A, GDML files read and exported again",
              "clean", "roundtrip_gdml", "shared", "roundtrip_gdml"),
             ("C the same as A", "clean", "exported_gdml", "headless", "headless_gdml"),
             ("C, second export the same as the first",
              "headless", "headless_gdml", "headless", "headless_gdml_2nd"))
    for title, k1, d1, k2, d2 in pairs:
        found = compareFolders(os.path.join(run[k1], d1), os.path.join(run[k2], d2))
        total = sum(len(v) for v in found.values())
        text = f"{len(found['same'])} of {total}"
        if found["rounding"]:
            text += (f", and {len(found['rounding'])} but for rounding "
                     f"({', '.join(found['rounding'])})")
        lines.append(f"| {title} | {text} |")
        for what in ("DIFFERENT", "missing"):
            if found[what]:
                problem(f"{title}: {what}", found[what])

    broken = [os.path.basename(p)
              for d in (os.path.join(run["clean"], "exported_gdml"),
                        os.path.join(run["clean"], "roundtrip_gdml"))
              for p in sorted(glob.glob(os.path.join(d, "*.gdml")))
              if danglingRefs(p) or duplicateNames(p)]
    if broken:
        problem("refer to something that is not in the file, or define a name twice",
                broken)

    exports2 = [r for r in recs["shared"].values() if "export2" in r]
    same2 = sum(bool(r["export2"].get("ok")) for r in exports2)
    lines.append(f"| B, second export the same as the first | {same2} of {len(exports2)} |")
    if same2 != len(exports2) or not exports2:
        problem("B: a second export differs or is missing",
                [r["file"] for r in exports2 if not r["export2"].get("ok")])

    if os.environ.get("AT_GEANT4") == "1":
        loaded = results(run["clean"], "geant4.jsonl", "gdml")
        cog = results(run["clean"], "geant4_cog.jsonl", "file")
        good = sum(r["status"] == "OK" for r in loaded.values())
        lines.append(f"| Geant4 loads the exports of A | {good} of {len(loaded)} |")
        match = [f for f, r in cog.items() if r["status"] in ("MATCH", "EMPTY")]
        known = [f for f, r in cog.items() if r["status"] == "DIFF" and f in KNOWN_DIFF]
        lines.append(f"| Geant4 centre of mass the same as FreeCAD's | {len(match)} of {len(cog)}"
                     + (f", known difference: {', '.join(known)}" if known else "") + " |")
        if good != len(loaded):
            problem("Geant4 does not load",
                    [f for f, r in loaded.items() if r["status"] != "OK"])
        other = [f for f in cog if f not in match and f not in known]
        if other:
            problem("Geant4's centre of mass differs", other)
        left = {k[3:] for k in recs["clean"] if k.startswith("fc:")} - set(cog)
        if left or not loaded:
            problem("not checked in Geant4", sorted(left))
    else:
        lines.append("| Geant4 | not run (AT_GEANT4=1) |")

    def without(folder, pattern):
        have = os.listdir(os.path.join(tc, folder))
        return [k[3:] for k in sorted(fc & set(recs["clean"]))
                if not any(n.startswith(k[3:-6] + pattern) for n in have)]
    notes = []
    for folder, pattern in (("FC_exported_gdml", "-"), ("FC_COGs", ".")):
        new = without(folder, pattern)
        if new:
            notes.append(f"- No baseline in `{folder}/`: {', '.join(new)}")

    verdict = "FAIL" if bad else "PARTIAL (AT_ONLY is set)" if partial else "PASS"
    text = "\n".join([f"# Export check: {verdict}", "", "| | |", "|---|---|"] + lines
                     + ([""] + bad if bad else []) + ([""] + notes if notes else [])
                     + ["", "Differences from the baselines: see "
                            f"`{os.path.basename(base)}-clean/report.md`.", ""])
    with open(os.path.join(f"{base}-clean", "export_check.md"), "w",
              encoding="utf-8") as f:
        f.write(text)
    print(text)
    return 1 if bad else 3 if partial else 0


if __name__ == "__main__":
    sys.exit(main())
