# FreeCAD_GDML_Test_Collection

Test files and an automated test harness for the
[GDML workbench](https://github.com/KeithSloan/GDML) for FreeCAD.

Each FreeCAD file is opened, exported to GDML and its centre of mass
computed; each GDML file is imported and exported again. Every export is then
loaded into Geant4, and Geant4's volumes, centres of mass and inertia are
compared with FreeCAD's. Results are compared with the committed baselines
and between FreeCAD versions.

## What is here

| Folder / file | Contents |
|---|---|
| `FC_test_files/` | FreeCAD test files (`*.FCStd`) |
| `test_gdml_files/` | GDML test files (import, then round trip) |
| `FC_exported_gdml/` | baseline GDML export of each FreeCAD file: `<file>-<world volume>.gdml` |
| `FC_COGs/` | baseline volume, centre of mass and inertia of each FreeCAD file: `<file>.txt` |
| `FC_test_files/Screws*.FCStd` | six screws in one volume, each moved and turned, as from a STEP file (GDML issue [185](https://github.com/KeithSloan/GDML/issues/185)): plain shapes, and after Gmsh Tessellate. Made with the Fasteners workbench |
| `autotest/` | the harness: [README](autotest/README.md) (every option) and [CHECKLISTS](autotest/CHECKLISTS.md) (what to run when something changes) |
| `calcCenterOfMass.py` | the FreeCAD centre-of-mass script the harness uses; the same file as `Macros/calcCenterOfMass.py` and `Utils/calcCenterOfMass.py` in the GDML repo - keep them identical |
| `MH_G4_Example/MH_G01/` | source of Munther Hindi's Geant4 checker `load_gdml_color` |

## Branches

| Branch | Holds |
|---|---|
| `test_FC_<version>` | the test files re-saved with that FreeCAD release, and baselines made with it (e.g. `test_FC_26.3`) |
| `test_GDML_<version>` | the state used to test that workbench release (e.g. `test_GDML_2.2.18`) |

The test files are tested as saved. When a new FreeCAD comes out, they are
re-saved once with it on a new `test_FC_<version>` branch, so the old files
stay in git and every change can be checked or undone (CHECKLISTS, "New
FreeCAD version").

## Running the tests

On macOS, with each FreeCAD to test listed in `autotest/versions.conf` and
loading the GDML checkout you want to test (`autotest/check_setup.sh`).
Quit every FreeCAD first.

```sh
cd ~/Workbenches/FreeCAD_GDML_Test_Collection
AT_RUN_ID=gdml-2.2.18 AT_GEANT4=1 autotest/run_versions.sh fc-26.3   # GUI, fresh FreeCAD per file
autotest/run_headless.sh fc-26.3 autotest_results/gdml-2.2.18        # freecadcmd, compared with the GUI run
```

Rule: a change to the export, or a new or changed test file, is pushed only
after `AT_GEANT4=1 autotest/run_export_check.sh fc-26.3 <id>` ends with `PASS`
([CHECKLISTS](autotest/CHECKLISTS.md#rule-the-export-check)).

Results go to `autotest_results/<run id>/`: `report.md` (status per file,
differences from the baselines and between versions) and `geant4_cog.md`
(FreeCAD against Geant4). Use a new `AT_RUN_ID` for each run - an existing
one resumes that run. Put environment variables before the command.

Results for each FreeCAD version are in the GDML repo's
[TESTING.md](https://github.com/KeithSloan/GDML/blob/Main/TESTING.md).

## Refreshing the baselines

After a run whose results have been checked (no unexplained differences, the
Geant4 comparison as expected), make it the new baseline on the
`test_FC_<version>` branch:

```sh
R=autotest_results/<run id>/fc-<version>
cp $R/exported_gdml/*.gdml FC_exported_gdml/
cp $R/cogs/*.txt FC_COGs/
git add FC_exported_gdml FC_COGs
git commit -m "Baselines from FreeCAD <version> run <run id>"
python3 autotest/compare.py autotest_results/<run id>    # only the files with export warnings should need attention
```

## Prerequisites

- FreeCAD with the GDML workbench (the harness can symlink a checkout:
  `autotest/check_setup.sh --link`).
- Some test files need the Fasteners workbench (Addon Manager); the report
  flags missing addons.
- For the Geant4 stage: Geant4 and `load_gdml_color` built from
  `MH_G4_Example/MH_G01` (`build-conda` is used if it is not on `PATH`; see
  the autotest README).

## Older manual route

Before `autotest/`, tests were run with FreeCAD macros, which still work:

- `GDMLExportDirectory.FCMacro`: exports every FreeCAD file in a folder to GDML.
- `GDMLImportDirectory.FCMacro`: imports every GDML file in a folder, saves a
  FreeCAD file and exports it again.
- `GDMLCOGcalcDirectory.py`: runs `calcCenterOfMass.py` (from FreeCAD's macro
  folder) on every FreeCAD file in a folder.
- `geant4COG.sh`: runs `load_gdml_color -printCM -m=batch.mac` on every file
  in `FC_exported_gdml/` (needs `gawk`). Its outputs are not committed.

## Credits

From 25 November 2026 changes were made by Keith Sloan together with Claude,
Anthropic's AI assistant. On the branch `test_FC_26.3` Git names only Claude as
the author of 38 commits, from `4c11b7d` (25 November 2026) to `5e4b3e7`
(1 January 2027): they are joint work. Later ones name both. To list them:
`git log --author="Claude <" 5e4b3e7`.
