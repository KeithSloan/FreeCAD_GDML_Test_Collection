"""Bugs that the command tests find and that are not fixed yet.

A test named here gives KNOWN_BUG in place of FAIL, so that a run only fails
on something new.  Once it passes it gives FIXED: delete its line then.

Found on GDML 2.2.21, FreeCAD 26.3.0, 30 December 2026.  The 13 others found then
are fixed in 2.2.22.
"""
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
    "DecimateCommand: Decimate To Size":
        "actionToSize() decimates a copy and never puts it in the object",
    "DecimateCommand: a mesh":
        "a mesh is accepted, but actionReduction() needs a Proxy",
    "Tess2MeshCommand: a tessellated solid with quads, from a GDML file":
        "GDMLSampledTessellated.toMesh() gives addFacet() four corners",
    "TetrahedronCommand: a Part shape":
        "the export refers to a solid and volumes it does not define; the "
        "original is exported as well",
    "AddCompound: the world volume":
        "it looks for GDMLcommon objects; the solids are GDMLsolid, so it "
        "finds none",
}
