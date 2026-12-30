"""Report on a run_commands.sh run.

    python3 report.py <run_dir>                 write and print report.md
    python3 report.py --abort <out> <reason>    record the test FreeCAD died in

Pure standard library.  Exit code 0 only if no test failed.
"""
import glob
import json
import os
import sys

BAD = ("FAIL", "CRASH", "TIMEOUT")


def abort(out, reason):
    with open(os.path.join(out, "current.json"), encoding="utf-8") as f:
        cur = json.load(f)
    where = []
    stack = os.path.join(out, "stack.txt")
    if reason == "TIMEOUT" and os.path.isfile(stack):
        with open(stack, encoding="utf-8", errors="replace") as f:
            where = [x.strip() for x in f if x.startswith("  File")][:3]
    rec = {"key": cur["key"], "command": cur["command"],
           "what": cur["key"].split(": ", 1)[-1], "status": reason,
           "known": None, "failures": [f"FreeCAD: {reason.lower()}"] + where, "secs": 0}
    with open(os.path.join(out, "results.jsonl"), "a", encoding="utf-8") as f:
        f.write(json.dumps(rec) + "\n")
    os.remove(os.path.join(out, "current.json"))
    print(f"{reason} in {cur['key']}")


def main(run):
    lines, bad, total = ["# GDML command tests\n"], 0, 0
    for path in sorted(glob.glob(os.path.join(run, "*", "results.jsonl"))):
        out = os.path.dirname(path)
        with open(path, encoding="utf-8") as f:
            recs = [json.loads(x) for x in f if x.strip()]
        env = {}
        if os.path.isfile(os.path.join(out, "env.json")):
            with open(os.path.join(out, "env.json"), encoding="utf-8") as f:
                env = json.load(f)
        counts = {}
        for r in recs:
            counts[r["status"]] = counts.get(r["status"], 0) + 1
        bad += sum(counts.get(s, 0) for s in BAD)
        total += len(recs)
        lines.append(f"## {os.path.basename(out)}\n")
        lines.append(", ".join(f"{k} {v}" for k, v in env.items()) + "\n")
        if not os.path.isfile(os.path.join(out, "DONE")):
            lines.append("**The run did not finish.**\n")
            bad += 1
        lines.append("**" + ", ".join(f"{counts[k]} {k}" for k in sorted(counts))
                     + f" of {len(recs)} tests**\n")
        skipped = [r for r in recs if r["status"] == "SKIPPED"]
        for why in sorted({r["failures"][0] for r in skipped}):
            n = sum(r["failures"][0] == why for r in skipped)
            lines.append(f"**{n} tests skipped: {why}**\n")
            if "not usable" in why:
                lines.append("Install it in FreeCAD's own Python: the Gmsh "
                             "commands show how, and so does the GDML "
                             "README.\n")
        wrong = [r for r in recs if r["status"] not in ("OK", "SKIPPED")]
        order = BAD + ("FIXED",)
        for r in sorted(wrong, key=lambda r: r["status"] not in order):
            lines.append(f"### {r['status']} - {r['key']}\n")
            if r["known"]:
                lines.append(f"Known: {r['known']}\n")
            if r["status"] == "FIXED":
                lines.append("It passes now: delete it from known_bugs.py.\n")
            lines += [f"- {x}" for x in r["failures"][:8]] + [""]
        lines += ["| command | test | result | s |", "|---|---|---|---|"]
        lines += [f"| {r['command']} | {r['what']} | {r['status']} | "
                  f"{r['secs']} |" for r in recs]
        lines.append("")
    text = "\n".join(lines) + "\n"
    with open(os.path.join(run, "report.md"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)
    return 1 if bad or not total else 0


if __name__ == "__main__":
    if sys.argv[1:2] == ["--abort"]:
        abort(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 2:
        sys.exit(main(sys.argv[1]))
    else:
        sys.exit(__doc__)
