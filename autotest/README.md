# GDML autotest — run the collection against several FreeCAD builds

Runs every file in `FC_test_files/` and `test_gdml_files/` through each FreeCAD
listed in `versions.conf`, unattended, and writes a comparison report.

What to run for a new workbench release, an exporter change, a new FreeCAD or
a new Geant4: [CHECKLISTS.md](CHECKLISTS.md).

**Before pushing a change to the export, or new or changed test files**, run the
export check. It exports every file in three ways (a fresh FreeCAD for each
file, all in one FreeCAD, without the GUI), compares them and ends with `PASS`
or `FAIL`:

```sh
AT_GEANT4=1 autotest/run_export_check.sh fc-26.3 <id>
```

Per FreeCAD file: **open → recompute → export GDML → centre-of-mass / inertia**
(the shapes as saved in the file; the files are re-saved with each new FreeCAD
on its own `test_FC_<ver>` branch - `AT_STAGES=open,resave`)
Per GDML file: **import → recompute → re-export (round trip)**

The report compares every version against the others **and** against the
committed baselines in `FC_COGs/` and `FC_exported_gdml/` (each export with
the baseline file of the same name). How to make a checked run the new
baseline: the top-level [README](../README.md#refreshing-the-baselines).

## Quick start (macOS)

```sh
cd ~/Workbenches/FreeCAD_GDML_Test_Collection

# 1. Check each FreeCAD sees the GDML checkout you want to test
autotest/check_setup.sh            # report
autotest/check_setup.sh --link     # symlink <Mod>/GDML -> ~/Workbenches/GDML where missing

# 2. Run (FreeCAD windows will open and close; leave them alone)
autotest/run_versions.sh                     # every version in versions.conf
autotest/run_versions.sh fc-26.3             # one version
AT_ONLY='Loft*' autotest/run_versions.sh     # a subset of files
AT_RUN_ID=gdml-2.2.18 AT_GEANT4=1 autotest/run_versions.sh fc-26.3   # named run, with Geant4

# 3. Read autotest_results/<run id>/report.md (and geant4_cog.md)
```

Environment variables go before the command (after it they are ignored).
Give each run a new `AT_RUN_ID`: an existing id resumes that run and skips
the files it already recorded.

Before the first run, open each new FreeCAD once by hand and dismiss any
first-run / Gatekeeper dialogs.

Quit every FreeCAD before `run_versions.sh`: it stops with an error if one is
open, because an open FreeCAD can be handed the test script (its "single
instance" option) and makes each test FreeCAD show the Document Recovery
dialog, so files come out `OK_WITH_DIALOGS`. `AT_ALLOW_RUNNING_FREECAD=1`
overrides this. The Geant4 stage (`run_geant4.sh`) does not start FreeCAD
and can run with it open.

## Menu commands

`run_commands.sh` tests the commands of the GDML menu, from Set Material down,
as a user runs them. See [commands/README.md](commands/README.md).

```sh
autotest/run_commands.sh fc-26.3
```

## Export without the GUI (GDML export 2.3+)

`run_headless.sh` exports every `FC_test_files/*.FCStd` with `freecadcmd`
(no windows, so other FreeCADs may stay open), twice per file and all files
in one process, so each export also follows the others - the "second export
in a session" case:

```sh
autotest/run_headless.sh fc-26.3                                    # headless only
autotest/run_headless.sh fc-26.3 autotest_results/<gui run>         # and compare with a GUI run
```

`autotest_results/headless-<timestamp>/report.md` lists per file: whether the
2nd export equalled the 1st, any `solidref`/`volumeref`/boolean operand the
file does not define, and, with a GUI run, whether the headless export is the
same as the GUI one (`same`, `colours only`, or `DIFFERENT` with the first
differing line). Colours and mesh deviation come from the view data saved in
each `.FCStd`; `AT_VIEWDATA=0` ignores it (no colours, Part's default
deviation). Like the GUI runner it recomputes each file after opening it.

## Why the GUI, not freecadcmd

Before GDML export 2.3, `exportGDML.export()` took the world volume from
`FreeCADGui.Selection`; `calcCenterOfMass.py` still walks the GUI document
tree. So each version is launched
as `FreeCAD autotest/gdml_autotest_runner.py`. The runner:

- defers its work until the GUI event loop is running;
- dismisses any modal dialog after 2 s and **logs it against the file** (these
  show up in the report — useful in themselves);
- turns off auto-recovery files, so a relaunch after a crash isn't blocked by
  the Document Recovery dialog;
- writes one JSON line per file to `results.jsonl` and skips files already
  recorded, so it resumes after a crash.

`run_versions.sh` watches a heartbeat file. If a stage takes longer than
`AT_STAGE_TIMEOUT` (900 s) FreeCAD is killed; if FreeCAD crashes, the file it
was on is recorded as `CRASH`/`TIMEOUT` and FreeCAD is relaunched for the rest.

## Options (environment variables)

| Variable | Default | Meaning |
|---|---|---|
| `AT_RESULTS` | `autotest_results/` | results root (git-ignore it) |
| `AT_RUN_ID` | timestamp | reuse an id to resume an interrupted run |
| `AT_STAGE_TIMEOUT` | 900 | seconds before a stuck stage is killed |
| `AT_STARTUP_TIMEOUT` | 300 | seconds for FreeCAD to start the runner |
| `AT_MAX_RESTARTS` | 25 | relaunches per version after crashes |
| `AT_STAGES` | `open,export,cog,import` | stages to run; add `export2` to export each file a 2nd time in the same session and require the same bytes; `open,resave` rebuilds every object and saves each FC file in place (see CHECKLISTS.md, new FreeCAD version) |
| `AT_ONLY` | | glob(s) restricting file names, comma-separated |
| `AT_SHARED_SESSION` | 0 | `1` = all files in one FreeCAD session (faster; by default each file gets a fresh FreeCAD, so results can't depend on the files opened before it) |
| `AT_REBUILD` | 0 | `1` = rebuild every object on open; by default files are tested with the shapes saved in them |
| `AT_GEANT4` | 0 | `1` = also load every export with `load_gdml_color` |
| `AT_VERSIONS_CONF` | `autotest/versions.conf` | alternative version list |
| `AT_HEADLESS_X` | 0 | Linux only: run under `xvfb-run` |
| `AT_ALLOW_RUNNING_FREECAD` | 0 | `1` = run even though another FreeCAD is open (not recommended) |
| `GDML_REPO` | `~/Workbenches/GDML` | used by `check_setup.sh --link` |

## Output

```
autotest_results/<run>/
  report.md  report.json  run.log
  <version>/env.json          FreeCAD, Python, OCC, GDML commit, XML backend
  <version>/results.jsonl     one record per file, with tracebacks
  <version>/exported_gdml/    <stem>-<worldVol>.gdml  (same names as FC_exported_gdml)
  <version>/cogs/             <stem>.txt              (same format as FC_COGs)
  <version>/roundtrip_gdml/
  <version>/dialogs.log  freecad.log  geant4.jsonl
```

Statuses: `OK`, `OK_WITH_DIALOGS`, `OK_WITH_WARNINGS`, `FAIL_OPEN`,
`FAIL_EXPORT`, `FAIL_COG`, `FAIL_IMPORT`, `FAIL_ROUNDTRIP`, `CRASH`, `TIMEOUT`.

`OK_WITH_WARNINGS`: the export worked but the GDML exporter logged warnings
or errors in `<export>.gdml.log` (written beside each exported file by
workbenches with `GDMLLog`; the same lines appear in the Report View).
The report lists the first message per file.

`EmptyWorld.FCStd` is a world with nothing in it. It has no volume to
measure, so its COG output says so instead of failing, and `geant4_cog.md`
gives it the status `EMPTY` when Geant4 loads its export (workbenches before
2.2.19 wrote one that Geant4 aborts on). The export and the baseline check are
as for any other file.

`Ellipsoid-cuts_<zcut1>_<zcut2>.FCStd` are one ellipsoid each (semi-axes 10,
20, 30 mm), with different cuts. Geant4 takes both cuts at 0 as no cuts. Each
is a file of its own because `geant4_cog.md` judges a file by its total. They
are always rebuilt after opening (`ALWAYS_REBUILD` in the runner): other files
are measured as saved, unless `AT_REBUILD=1`, and a saved shape would hide a
mistake in how the workbench makes it.

`Tetrahedra-block.FCStd` (18 tetrahedra) and
`Tetrahedra-block_with_hole.FCStd` (77) are solids cut up by the Tetrahedron
command, turned, and exported as an assembly. They are coarser
than the command makes them by default (150 for the block), because `geant4_cog.md`
samples every tetrahedron on its own, which takes minutes for a thousand.

COG tolerances (in `compare.py`): volume 0.1 %, centre of mass 0.1 % or
0.02 mm, inertia 1 % (printed to 4 significant figures, may be Monte Carlo).
GDML exports are compared structurally — solid types and counts, facets,
materials, volumes, assemblies, physvols — not as text.

**DUPLICATE NAMES**: something is defined twice in the export. Geant4 uses the
first and says nothing. The other checks can miss it: a trap that lost its skew
this way has the same volume and centre of mass
([GDML issue 186](https://github.com/KeithSloan/GDML/issues/186)). It does not
change a file's status in `report.md`; in `compare_headless.py` it does.

**FreeCAD-side changes** are listed first: files whose COG differs between two
versions (every pair is checked) while the exported GDML is numerically the
same (numbers within 1e-6 absolute or 1e-9 relative). GDML wrote the same
geometry, so the change is in FreeCAD's shape or mass properties, or in the
COG script. These do not change a file's status and the Geant4 status can stay
the same, so without this check they are easy to miss (e.g.
`extrudedParabola-2` on FreeCAD 26.3, where OCC 8 computes the volume 4 % low).

## Geant4 stage

`AT_GEANT4=1` (or `autotest/run_geant4.sh <run_dir>` afterwards) loads every
exported GDML with `load_gdml_color -printCM -m=batch.mac`, records
`OK / FAILED / ABORT / TIMEOUT` per file in `geant4.jsonl`, and the report
flags any that Geant4 rejects. The runner activates the conda Geant4 in
`~/miniconda3/envs/g4` for Geant4's data paths unless Geant4's environment is
already set. `run_geant4.sh` options: `AT_G4_BIN` (checker to use),
`AT_G4_CONDA` (another conda env), `AT_G4_ENV` (a `geant4.sh` to source
instead), `AT_G4_TIMEOUT` (seconds per file, 600), `AT_G4_JOBS` (files at
once, 4).

`autotest/geant4_cog.py <run_dir>` compares Geant4's volume, centre of mass
and inertia with FreeCAD's (`cogs/`, from `calcCenterOfMass.py`) and writes
`geant4_cog.md`.  Geant4's figures are Monte Carlo: `load_gdml_color` throws
points until 10^6 are inside each volume (at most 2x10^7 thrown, or 60 s per
volume - `MH_MC_MAX_SECONDS` changes it) and prints
the standard errors on each line (`MC: hits ... cm+-(...) mm V+-... %`).  A
difference counts only when it is beyond the tolerance and beyond
`--sigmas` (default 4) standard errors.  Both sides add a daughter's volume
to its mother's (nothing is subtracted), so they stay comparable.

After pulling changes to `MH_G4_Example/MH_G01`, rebuild the checker the
run uses - `run.log` names it (`run_geant4: .../load_gdml_color`).  The runner
takes `load_gdml_color` from `PATH`, else `MH_G01/build-conda`, else
`MH_G01/build` (`AT_G4_BIN` overrides), e.g.
`cd MH_G4_Example/MH_G01/build-conda && make`.  A rebuilt checker prints
`CM Monte Carlo: ... points inside each volume` at the top of each output.

## Scheduling overnight

Any scheduler that can run a shell command works, e.g. `launchd`, or a
Claude scheduled task on a machine linked to the Claude desktop app:

```sh
cd ~/Workbenches/FreeCAD_GDML_Test_Collection && git -C ../GDML pull --ff-only && autotest/run_versions.sh
```

`report.json` is meant for an agent to read the next morning and triage.
