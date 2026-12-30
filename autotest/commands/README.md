# Tests of the GDML menu commands

Every command of the GDML menu from **Set Material** down is run in the FreeCAD
GUI as a user would: select, run the command, fill in its dialog or panel, press
the button. The result is checked (volume, place, material, name), exported to
GDML and in most tests read back.

A command also fails its test if FreeCAD prints an error on the way. In use such
an error only shows in the Report View.

Started for [issue 4](https://github.com/KeithSloan/FreeCAD_GDML_Test_Collection/issues/4)
after [GDML issue 185](https://github.com/KeithSloan/GDML/issues/185).

## Running

```sh
autotest/run_commands.sh fc-26.3                  # all; about 3 minutes
AT_ONLY='*Gmsh*' autotest/run_commands.sh fc-26.3 # some
```

Quit FreeCAD first, and keep the mouse off its window: the Gmsh and Decimate
panels close when the mouse leaves them. The GDML checkout that FreeCAD loads is
tested (`autotest/check_setup.sh` shows which).

**gmsh:** the runner first checks that gmsh works in FreeCAD's own Python, and
the report names its version. `AT_GMSH` says what to do about it:

| `AT_GMSH` | |
|---|---|
| `auto` (default) | without gmsh, the tests that mesh are `SKIPPED` and the report says why |
| `require` | without gmsh, they `FAIL`; use this before a release |
| `skip` | they are skipped even with gmsh |

The "gmsh is not installed" tests run in any case. They only pretend that it is
missing, to check that the commands say so and stop.

The report is `autotest_results/commands-<time>/report.md`:

| | |
|---|---|
| `OK` | |
| `FAIL` | something is wrong, listed first |
| `CRASH`, `TIMEOUT` | FreeCAD died or hung in this test; it was relaunched for the rest |
| `SKIPPED` | needs gmsh, see above |
| `KNOWN_BUG` | fails, and is in [`known_bugs.py`](known_bugs.py) with the reason |
| `FIXED` | is in `known_bugs.py` but passes: delete it there |

The exit code is 0 if nothing is `FAIL`, `CRASH` or `TIMEOUT`.

## Adding a test

Add it to [`command_cases.py`](command_cases.py), in the order of the menu:

```python
@case("SetSensDetCommand", "a volume")
def _(t):
    doc, world = t.newDoc()
    vol = gd().makeBox(10, 10, 10, material="G4_Si").InList[0]

    def fill(d):                          # d is the open dialog
        d.auxvalue.setText("Tracker")
        d.buttonSet.click()
    t.run("SetSensDetCommand", [vol], [fill])
    t.check(vol.SensDet == "Tracker", "SensDet is set")
    t.export(doc)                         # also checks the GDML file
```

`t` is described in [`harness.py`](harness.py). A new command in the menu
without a test fails "Menu: every command has a test".

## Not covered

- The commands above Set Material (Cycle, Expand, Reset World, ...).
- Draft's array panels, and FreeCAD's own mesh commands beyond opening them and
  taking their result further.
- What the 3D view looks like, icons and tool tips.
