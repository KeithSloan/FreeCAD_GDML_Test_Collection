# Test checklists

Checklists for when something changes: a new workbench release, a change
to the exporter, a new FreeCAD, a new Geant4, new test files. Each one names the runs to do
and what a pass looks like. Commands are run from the test collection:

```sh
cd ~/Workbenches/FreeCAD_GDML_Test_Collection
```

`<fc>` is a version name from `autotest/versions.conf` (e.g. `fc-26.3`),
`<id>` a short name for this round of testing (e.g. `gdml-2.2.18`). Results go
to `autotest_results/<run id>/`; read `report.md` and `geant4_cog.md` there.

The three ways of running the exporter, used by several checklists:

| Run | What it shows | Command |
|---|---|---|
| **A. Fresh FreeCAD per file** (GUI) | each file exports correctly from a clean start | `AT_RUN_ID=<id>-clean AT_GEANT4=1 autotest/run_versions.sh <fc>` |
| **B. All files in one pass** (GUI, one session) | a second export in the same session gives the same file | `AT_RUN_ID=<id>-shared AT_SHARED_SESSION=1 AT_STAGES=open,export,export2,import autotest/run_versions.sh <fc>` |
| **C. Command line, no GUI** (`freecadcmd`) | the export does not depend on the GUI | `autotest/run_headless.sh <fc> autotest_results/<id>-clean` |

## Rule: the export check

Do all three, A, B and C, **before merging or pushing**

- a change to the export: `exportGDML.py`, `GDMLObjects.py`, `GDMLShared.py`
  or anything else the export calls. If in doubt, it counts;
- new test files, or changes to the existing ones (`FC_test_files/`,
  `test_gdml_files/`).

One command does them, compares the files, and ends with `PASS` or `FAIL`:

```sh
AT_GEANT4=1 autotest/run_export_check.sh <fc> <id>
```

Only `PASS` will do, on the code and the files that are going to be pushed: a
change made afterwards needs the check again. Put the result in the commit
message or in `TESTING.md`. Leave out `AT_GEANT4=1` only if Geant4 is not
installed, and say so. The summary is `autotest_results/<id>-clean/export_check.md`.

To run them one by one, start with A: B and C are compared with it. Quit every
FreeCAD before A or B. C and the Geant4 stage can run with FreeCAD open.

---

## 1. New version of the workbench (release to Main)

**Before testing**
- [ ] Every change is merged on the release branch of `~/Workbenches/GDML`.
- [ ] `autotest/check_setup.sh` shows each FreeCAD loading `~/Workbenches/GDML`
      at the commit you mean to release.
- [ ] Test repo branch created: `test_GDML_<new version>`.
- [ ] Geant4 checker up to date: `(cd MH_G4_Example/MH_G01/build-conda && make)`.
- [ ] `calcCenterOfMass.py` in the FreeCAD macro folder matches the test
      collection's (only matters for `GDMLCOGcalcDirectory`).

**Tests**
- [ ] The **Exporter checklist (2)** on every FreeCAD in `versions.conf`.
- [ ] Import: run A's round trips (`test_gdml_files/`) all `OK`; no new
      `FAIL_IMPORT` / `FAIL_ROUNDTRIP`.
- [ ] Every shape rebuilt by the new code: run A again with
      `AT_RUN_ID=<id>-rebuild AT_REBUILD=1 AT_GEANT4=1 autotest/run_versions.sh <fc>`.
      The test files hold shapes built by older code, so without this a mistake
      in `createGeometry` (GDMLObjects.py) goes unseen. The files are not
      changed. Pass: `report.md` and `geant4_cog.md` as for run A.
- [ ] Unit test of repeat exports:
      `FREECAD_EXECUTABLE=/Applications/FreeCAD_26.3.app/Contents/Resources/bin/freecadcmd python3 freecad/gdml/tests/export_rerun/test_export_rerun.py`
      (from `~/Workbenches/GDML`).
- [ ] Menu commands: `AT_GMSH=require autotest/run_commands.sh` ends with no `FAIL`, `CRASH` or
      `TIMEOUT`; anything `FIXED` is deleted from `commands/known_bugs.py`.
- [ ] Gmsh Tessellate works on one file in each FreeCAD.

**Release**
- [ ] `package.xml`: `<version>` bumped and `<date>` set (every push to Main).
- [ ] Module banners: bump `exportGDML` / `importGDML` only if that file
      changed since the last release.
- [ ] `TESTING.md`: results section for this version (counts from
      `report.md` and `geant4_cog.md`, known differences, test repo branch).
- [ ] Merge to Main and push; push the `test_GDML_<version>` branch.
- [ ] Addon Manager offers the update (Tools → Addon manager → Refresh).

---

## 2. Exporter (any change to exportGDML.py or what it calls)

- [ ] `AT_GEANT4=1 autotest/run_export_check.sh <fc> <id>` ends with `PASS`, for
      each FreeCAD in `versions.conf` (the rule above).

It does the three runs. What to look at in each:

**A. Fresh FreeCAD per file**
- [ ] `report.md`: no `FAIL_*`, `CRASH` or `TIMEOUT`; every
      `OK_WITH_WARNINGS` explained (overlap warnings are expected in a few files).
- [ ] No file newly different from the baselines unless the change meant it.
- [ ] Geant4 (`AT_GEANT4=1`): every file loads (`geant4.jsonl` all `OK`).
- [ ] `geant4_cog.md`: no new `DIFF`; each remaining `DIFF` is on the known
      list below.

**B. All files in one pass**
- [ ] No `FAIL_EXPORT2` (2nd export in the session = 1st, byte for byte).
- [ ] Exports and round trips the same as run A:
      ```sh
      diff -rq -x '*.log' autotest_results/<id>-clean/<fc>/exported_gdml  autotest_results/<id>-shared/<fc>/exported_gdml
      diff -rq -x '*.log' autotest_results/<id>-clean/<fc>/roundtrip_gdml autotest_results/<id>-shared/<fc>/roundtrip_gdml
      ```
      (extrudedParabola-2 may differ in the last digits of a few vertices.)

**C. Command line, no GUI**
- [ ] `autotest_results/<id>-headless/report.md`: 2nd export = 1st for
      every file.
- [ ] No undefined `solidref` / `volumeref` / boolean operand.
- [ ] Same as run A for every file, except the known ones below (`colours
      only` or float noise).
- [ ] One file by hand: `GDML_IN=<file>.FCStd GDML_OUT=/tmp/x.gdml freecadcmd ~/Workbenches/GDML/CommandLine/fcstd2gdml.py`

**Known differences (FreeCAD 26.3, GDML 2.2.18, December 2026; check whether they still apply)**

| File | Run | Why |
|---|---|---|
| extrudedParabola-2 | B, C vs A | float noise (~1e-14 mm) |
| Sweep | Geant4 COG | tessellated at 0.5 mm deflection: about 1 % less volume |
| COG_Expanded_simple_array | A (`OK_WITH_WARNINGS`) | border surface ScintWrap01 left out: its volumes have `exportFlag` False |
| PathArray, array-of-array-of-solid, assembly.gdml | A (`OK_WITH_WARNINGS`) | until 28 December 2026 only: the model extended outside its world volume. The world boxes have been enlarged |
| PathArray2 | A (`OK_WITH_WARNINGS`) | the Draft circle is not a solid, so it is not exported |
| revolveTester-7 | C vs A | before the 26.3 re-save only: colour - the GUI recolours a boolean on recompute (file saved by FreeCAD 0.21) |
| arrayTest-6_scaled, arrayTest-7_scaled | Geant4 COG | before GDML 2.2.18 only: FreeCAD scaled the clone of a torus uniformly ([FreeCAD #35168](https://github.com/FreeCAD/FreeCAD/issues/35168)); GDMLTorus now avoids it |

---

## 3. New FreeCAD version

**Set up**
- [ ] Install as `/Applications/FreeCAD_<ver>.app`; open it once by hand and
      dismiss first-run / Gatekeeper dialogs.
- [ ] Add a line to `autotest/versions.conf`: `fc-<ver> | /Applications/FreeCAD_<ver>.app`
- [ ] `autotest/check_setup.sh --link`: it loads `~/Workbenches/GDML`, and
      shows the Python and OCC versions. Fasteners installed if the test files
      need it.
- [ ] Gmsh: the `gmsh` module imports in this FreeCAD's Python, built for the
      same Python version (FreeCAD Python console: `import gmsh; print(gmsh.__version__)`).
- [ ] Only for the old `GDMLCOGcalcDirectory` route: copy `calcCenterOfMass.py`
      into this version's macro folder (`FreeCAD.getUserMacroDir(True)`). The
      harness uses the test collection's copy.
- [ ] Test repo branch created: `test_FC_<ver>`, and checked out.

**Re-save the test files with this FreeCAD** (on `test_FC_<ver>`, so git keeps
the old files and every change can be audited or undone)
- [ ] Rebuild and save every FC test file:
      `AT_RUN_ID=resave-<ver> AT_STAGES=open,resave autotest/run_versions.sh fc-<ver>`
- [ ] `report.md`: no `FAIL_OPEN` / `FAIL_RESAVE` (a file is not saved when the
      rebuild leaves invalid objects - fix or explain it first).
- [ ] `git status`: the re-saved files; commit them:
      `git commit -am "Test files re-saved with FreeCAD <ver>"`
- [ ] Normal runs now test these files as saved; `AT_REBUILD=1` rebuilds them
      on open instead (needed after a workbench change to how GDML objects
      build their shapes).

**Tests**
- [ ] Runs A, B and C (Exporter checklist) on the new version.
- [ ] Run A on the new and the previous version together, so `report.md`
      compares them: `AT_RUN_ID=<id>-both AT_GEANT4=1 autotest/run_versions.sh fc-<old> fc-<ver>`
- [ ] Every file opens: no `FAIL_OPEN`, no new missing addons, no new
      invalid objects after recompute.
- [ ] Every difference between the versions in `report.md` explained: a
      FreeCAD change (geometry, Draft, OCC) or a workbench bug to fix.
- [ ] Re-check the FreeCAD / OpenCASCADE problems found so far; if one is
      fixed, update the known list:
  - [ ] Non-uniform scale of a torus whose tube section runs -180..180
        ([FreeCAD #35168](https://github.com/FreeCAD/FreeCAD/issues/35168)):
        `Part.makeTorus(10, 5, App.Vector(), App.Vector(0, 0, 1), -180, 180, 360)`
        scaled by (2.5, 1, 1) with `transformShape(m, False, True)` comes out
        1.357 x on every axis. GDMLTorus builds 0..360 to avoid it; once fixed,
        that workaround can go.
  - [ ] Part::MultiCommon = first shape ∩ union of the others (MultiCommon).
  - [ ] OpenCASCADE volume of an extruded parabola (extrudedParabola-2: the
        COG script warns "using the mesh").
- [ ] When every difference is explained, make run A the new baseline on
      `test_FC_<ver>` (top-level README, "Refreshing the baselines"); a new
      `compare.py` run should then flag only the known warnings.
- [ ] `TESTING.md`: add the version to the table and a results section.

---

## 4. New Geant4 version

**Set up**
- [ ] Install Geant4 in its own conda env (e.g. `~/miniconda3/envs/g4-<ver>`)
      so the old one (`~/miniconda3/envs/g4`, used by `build-conda`) stays
      usable for comparison.
- [ ] Build the checker against it in a new build folder:
      ```sh
      conda activate g4-<ver>
      mkdir -p MH_G4_Example/MH_G01/build-g4-<ver> && cd MH_G4_Example/MH_G01/build-g4-<ver>
      cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=$CONDA_PREFIX \
            -DGeant4_DIR=$CONDA_PREFIX/lib/cmake/Geant4 .. && make
      ```
- [ ] Each output starts with `CM Monte Carlo: ... points inside each volume`.

**Tests**: load the same exports with the old and the new Geant4.
- [ ] Copy a finished run A so the old results stay:
      `cp -R autotest_results/<id>-clean autotest_results/<id>-g4-<ver>`
- [ ] Run the new Geant4 on the copy:
      `AT_G4_BIN=$PWD/MH_G4_Example/MH_G01/build-g4-<ver>/load_gdml_color AT_G4_CONDA=~/miniconda3/envs/g4-<ver> autotest/run_geant4.sh autotest_results/<id>-g4-<ver>`
- [ ] Same files load (`geant4.jsonl`): no new `ABORT` / `FAILED` / `TIMEOUT`.
- [ ] `geant4_cog.md`: same `MATCH` / `DIFF` per file as with the old
      Geant4; any change explained.
- [ ] Files that test Geant4 behaviour we rely on:
  - [ ] UnionTest: boolean rotation about two axes (Geant4 reads a boolean's
        rotation as Rz·Ry·Rx, not inverted).
  - [ ] mirrorTest-*: reflected placements load and the COG matches.
  - [ ] COG_Expanded_simple_array: border surface found (the physvol
        rename problem in Geant4's GDML reader).
  - [ ] polarArray-of-Part*: daughters inside rotated mothers.
- [ ] When the new version is adopted: make `build-conda` (or `PATH`) point
      to it, and note the version in `TESTING.md`.

---

## 5. New or changed test files

- [ ] FreeCAD files go in `FC_test_files/`, saved with the FreeCAD of this
      branch; GDML files go in `test_gdml_files/`.
- [ ] `AT_GEANT4=1 autotest/run_export_check.sh <fc> <id>` ends with `PASS`
      (the rule at the top). It tests all files, not only the new ones.
- [ ] The Geant4 centre of mass of the new files is a `MATCH`, or the
      difference is explained in the known differences.
- [ ] The new files have baselines in `FC_exported_gdml/` and `FC_COGs/`, made
      by that run: the check lists those without. How: the top-level
      [README](../README.md#refreshing-the-baselines).
