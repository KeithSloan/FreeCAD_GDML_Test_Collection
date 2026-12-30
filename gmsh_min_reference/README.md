# Gmsh Min: reference files

Kept for reference; no test run uses this folder. Gmsh Min Tessellate and Gmsh
Min Quad are disabled in the GDML workbench (shown greyed out), because quads
turned out slower than triangles in Geant4, and wrong if they are not flat. The
story is in `benchmark/BENCHMARK.md` of the workbench and on its
[wiki](https://github.com/KeithSloan/GDML/wiki/Gmsh---Min-Tessellate).

Six shapes, each turned about 80 degrees, tessellated with both commands at 0.1 mm and
30 degrees (FreeCAD 26.3, Gmsh 4.15.2, 30 December 2026):

- `*.FCStd`: the documents, made by the commands as they were in 2.2.21.
- `exported_quads/`: exported with the quads, as 2.2.21 does. **Wrong in Geant4**:
  do not use these as geometry.
- `exported_triangles/`: the same documents exported by the fixed workbench,
  each quad as two triangles.

Volume in Geant4 11.5.0 compared with the exact shape ("no result": Geant4
found no volume to measure). What is left with triangles is the tessellation
itself.

| Shape | Command | Exported with quads: triangles + quads | Volume | Exported again: triangles + quads | Volume |
|---|---|---|---:|---|---:|
| cube | Gmsh Min | 2 + 5 | -57.8 % | 12 + 0 | +0.0 % |
| cube | Gmsh Min Quad | 0 + 6 | no result | 12 + 0 | +0.0 % |
| block with hole | Gmsh Min | 66 + 23 | -0.5 % | 112 + 0 | +0.1 % |
| block with hole | Gmsh Min Quad | 40 + 36 | -91.3 % | 112 + 0 | +0.1 % |
| cylinder | Gmsh Min | 66 + 25 | -52.8 % | 116 + 0 | -3.0 % |
| cylinder | Gmsh Min Quad | 8 + 54 | no result | 116 + 0 | -3.0 % |
| fillet box | Gmsh Min | 456 + 58 | -39.2 % | 572 + 0 | -0.1 % |
| fillet box | Gmsh Min Quad | 32 + 270 | -92.7 % | 572 + 0 | -0.1 % |
| torus | Gmsh Min | 1188 + 1870 | -49.9 % | 4928 + 0 | -0.8 % |
| torus | Gmsh Min Quad | 0 + 2464 | no result | 4928 + 0 | -0.8 % |
| cut sphere | Gmsh Min | 1760 + 2 | -5.2 % | 1764 + 0 | -1.2 % |
| cut sphere | Gmsh Min Quad | 10 + 877 | -98.5 % | 1764 + 0 | -0.9 % |

Other Gmsh Min files: `FC_test_files/fillet_Gmshed.FCtxt.FCStd` (part of the
normal runs), and the benchmark scripts and results in the workbench's
`benchmark/` folder.
