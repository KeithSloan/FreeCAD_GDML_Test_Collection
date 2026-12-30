"""Bugs that the command tests find and that are not fixed yet.

A test named here gives KNOWN_BUG in place of FAIL, so that a run only fails
on something new.  Once it passes it gives FIXED: delete its line then.

Found on GDML Main 3fba7fda (2.2.21), FreeCAD 26.3.0, 30 December 2026.
"""
_MATERIAL = ("the material becomes the first of the list, "
             "G4_A-150_TISSUE: actionMesh() uses getSelectedMaterial(), not "
             "the object's own")
_AGAIN = ("the panel cannot open: a Gmsh tessellation has no Shape, so its "
          "bounding box is infinite")

KNOWN = {
    "Menu: every command exists":
        "Mesh2TessGroup offers RecombineCommand, whose code is commented out",
    "SetSkinSurfaceCommand: a surface newer than the volume":
        "the dialog offers the surface, but SkinSurface only accepts those "
        "that existed when the volume was made",
    "SetSkinSurfaceCommand: a volume without the property":
        "GDMLSetSkinSurface.onSet(): surfLst should be surfList",
    "SetBorderSurfaceCommand: volumes that do not touch":
        "the positions of the two volumes are ignored, so any two that would "
        "touch or overlap at the origin count as touching",
    "SetBorderSurfaceCommand: wrong selections":
        "surfaceObj.Name is used before the check that there is a surface",
    "EllipsoidCommand: makes, exports and reads back the solid":
        "zcut1 = zcut2 = 0 means no cut in Geant4; FreeCAD shows half an "
        "ellipsoid",
    "TessellateCommand: a Part shape, moved":
        "base.multiply(-1.0) works in place and moves the original",
    "TessellateCommand: a Part shape, moved and turned":
        "as for moved; and the correction ignores the rotation, so the "
        "result is in the wrong place too",
    "TessellateCommand: is exported in place of the original":
        "exportFlag is not cleared on the original, as the Gmsh commands do: "
        "both are exported, one inside the other",
    "TessellateGmshCommand: a GDML solid keeps its material": _MATERIAL,
    "TessGmshMinCommand: a GDML solid keeps its material": _MATERIAL,
    "TessGmshMinQuadCommand: a GDML solid keeps its material": _MATERIAL,
    "TessellateGmshCommand: a tessellated solid, meshed again": _AGAIN,
    "TessGmshMinCommand: a tessellated solid, meshed again": _AGAIN,
    "TessGmshMinQuadCommand: a tessellated solid, meshed again": _AGAIN,
    "TessellateGmshCommand: Quadrangular":
        "tess.meshType.index(mshType) searches the text 'Triangular', not "
        "the list, and stops the command half way",
    "DecimateCommand: Decimate To Size":
        "actionToSize() decimates a copy and never puts it in the object",
    "DecimateCommand: a mesh":
        "a mesh is accepted, but actionReduction() needs a Proxy",
    "Mesh2TessCommand: Full solid":
        "a mesh inside a volume is exported although its exportFlag is off: "
        "both are exported",
    "Mesh2TessCommand: Samples only":
        "as for Full solid",
    "Tess2MeshCommand: a tessellated solid with quads, from a GDML file":
        "GDMLSampledTessellated.toMesh() gives addFacet() four corners",
    "TetrahedronCommand: a Part shape":
        "the export refers to a solid and volumes it does not define; the "
        "original is exported as well",
    "AddCompound: the world volume":
        "it looks for GDMLcommon objects; the solids are GDMLsolid, so it "
        "finds none",
}
