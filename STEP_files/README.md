# STEP files for Gmsh Tessellate and Geant4

Small assemblies of the kind that is simulated with Geant4, with known volumes.
Made by `make_step_files.py` (run it with `freecadcmd`), so they are free to use.

| file | parts | what it is for | total volume (mm³) |
|---|---|---|---|
| `calorimeter.step` | 10, in two groups | layers that touch: flat faces | 750 000 |
| `shielded_detector.step` | 4 | crystal, can, window and lead shield, 0.5 mm apart: round faces close together | 1 248 358 |
| `rods_in_block.step` | 5 | rods that fit their holes exactly: round faces that touch | 144 000 |
| `overlaps.step` | 4 | wrong on purpose: two blocks that overlap by 1 mm, and a part that is there twice | 18 000 |

Only `overlaps.step` has overlaps. Any that Geant4 finds in the others come from
the tessellation: round faces become flat facets.

Overlaps found by Geant4 11.5 (`CheckOverlaps`, 100 000 points per volume),
default settings, January 2027:

| file | Tessellate | Gmsh Tessellate, GDML 2.2.25 | Gmsh Tessellate, GDML 2.2.26 |
|---|---|---|---|
| `calorimeter` | none | none | none |
| `shielded_detector` | none | up to 0.59 mm | none |
| `rods_in_block` | none | up to 0.20 mm | up to 0.044 mm; none with *Mesh touching objects together* |
| `overlaps` | all 4 parts | all 4 parts | all 4 parts |
