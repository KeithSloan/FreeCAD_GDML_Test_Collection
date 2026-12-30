"""Tests of the GDML menu commands, from Set Material downwards, in the order
of the menu.  See README.md for how to add one."""
import ast
import math
import re
import os

import FreeCAD
import FreeCADGui
import Mesh
import MeshPart
import Part
from FreeCAD import Placement, Rotation, Vector
from PySide import QtCore, QtWidgets

from harness import (CASES, DISABLED, KNOWN, Failed, case, modalDialog, needGmsh,
                     pump)

PLACED = Placement(Vector(30, -20, 15), Rotation(Vector(1, 1, 0), 40))


def gd():
    from freecad.gdml import GDMLDesign
    return GDMLDesign


def bracket():
    """A block with a hole: flat and curved faces."""
    return Part.makeBox(30, 20, 10).cut(
        Part.makeCylinder(5, 10, Vector(10, 10, 0)))


def buttons(w, text):
    for b in w.findChildren(QtWidgets.QAbstractButton):
        if b.text().replace("&", "") == text:
            return b
    raise Failed(f"no button '{text}'")


# ---------------------------------------------------------------- the menu
def menuCommands():
    """The GDML menu from Set Material on, read from init_gui.py."""
    import freecad.gdml
    path = os.path.join(os.path.dirname(freecad.gdml.__file__), "init_gui.py")
    with open(path, encoding="utf-8") as f:
        tree = ast.parse(f.read())
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(
                getattr(x, "id", "") == "commands" for x in node.targets):
            names = ast.literal_eval(node.value)
            if "SetMaterialCommand" in names:
                return names[names.index("SetMaterialCommand"):]
    raise Failed("the menu was not found in init_gui.py")


@case("Menu", "every command exists")
def _(t):
    known = set(FreeCADGui.listCommands())
    for name in menuCommands():
        if not t.check(name in known, f"{name} is in the menu, not registered"):
            continue
    from freecad.gdml import GDMLCommands
    for name in GDMLCommands.Mesh2TessGroup().GetCommands():
        t.check(name in known, f"Mesh2TessGroup offers {name}, which does "
                               "not exist")


@case("Menu", "Gmsh Min is greyed out")
def _(t):
    """Shown, but it cannot be used: see benchmark/BENCHMARK.md in the
    workbench."""
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")
    for name in DISABLED:
        t.check(name in menuCommands(), f"{name} is in the menu")
        command = FreeCADGui.Command.get(name)
        t.check(not command.isActive(), f"{name} is greyed out")
        t.check("Disabled" in command.getInfo()["toolTip"],
                f"{name}: the tooltip says why")
        FreeCADGui.Selection.clearSelection()
        FreeCADGui.Selection.addSelection(b)
        FreeCADGui.runCommand(name, 0)
        pump(20)
        t.check(not FreeCADGui.Control.activeDialog(), f"{name} does nothing")
    t.check(FreeCADGui.Command.get("TessellateGmshCommand").isActive(),
            "Gmsh Tessellate is not greyed out")


@case("Menu", "every command has a test")
def _(t):
    tested = {c["command"] for c in CASES}
    for name in menuCommands():
        t.check(name in tested, f"{name} has no test in command_cases.py")


@case("Menu", "known_bugs.py names existing tests")
def _(t):
    keys = {c["key"] for c in CASES}
    for key in KNOWN:
        t.check(key in keys, f"no test is called '{key}'")


@case("Menu", "nothing selected")
def _(t):
    """Without a selection a command must do nothing, or say what it needs."""
    skip = {"AddMaterialCommand", "Draft_ArrayTools",
            "Mesh2TessGroupCommand", "Mesh2TessCommand",
            "SetBorderSurfaceCommand", "Mesh_FromPartShape",
            "Mesh_Evaluation"}
    solids = {"BoxCommand", "ConeCommand", "ElTubeCommand", "SphereCommand",
              "EllipsoidCommand", "TorusCommand", "TrapCommand", "TubeCommand",
              "CutTubeCommand"}
    doc, world = t.newDoc()
    before = len(doc.Objects)
    for name in menuCommands():
        if name in skip or name in solids:
            continue
        n = len(t.failures)
        t.run(name)
        t.failures[n:] = [f"{name}: {f}" for f in t.failures[n:]]
        t.closePanel()
    t.check(len(doc.Objects) == before, "nothing is added to the document")


# ---------------------------------------------------------------- materials
def setMaterial(name):
    def fill(d):
        d.lineedit.setText(name)
        d.buttonSet.click()
    return fill


@case("SetMaterialCommand", "a solid")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")
    t.run("SetMaterialCommand", [b], [setMaterial("G4_Pb")])
    t.check(b.material == "G4_Pb", f"material is {b.material}")
    root = t.export(doc)
    refs = [m.get("ref") for m in root.iter("materialref")]
    t.check("G4_Pb" in refs and "G4_Al" not in refs, f"exported as {refs}")


@case("SetMaterialCommand", "a volume, a plain Part shape and a boolean")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al", position=(-50, 0, 0))
    p = t.part(world, "Bracket", bracket())
    c = gd().makeSubtraction(
        gd().makeBox(20, 20, 20, material="G4_Al", position=(80, 0, 0)),
        gd().makeTube(0, 4, 30, material="G4_Al", position=(80, 0, 0)))
    vol = gd().getVolume(b) if hasattr(gd(), "getVolume") else b.InList[0]
    t.run("SetMaterialCommand", [vol, p, c], [setMaterial("G4_Cu")])
    t.check(not hasattr(vol, "material"),
            "the volume itself gets no material (issue 182)")
    root = t.export(doc)
    refs = [m.get("ref") for m in root.iter("materialref")]
    t.check(refs.count("G4_Cu") == 3, f"3 volumes of copper, exported {refs}")


@case("SetMaterialCommand", "a material that does not exist")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")
    t.run("SetMaterialCommand", [b], [setMaterial("Unobtainium")])
    t.check(b.material == "G4_Al", "the material stays as it was")


def addMaterial(name, density, formula, log):
    def fill(d):
        d.materialName.setText(name)
        d.density.setText(density)
        d.formulaEdit.setText(formula)
        d.buttonAdd.click()
        log.append(d.resultLog.toPlainText())
        d.buttonClose.click()
    return fill


def massFractions(root, name):
    """{element name: mass or atom count} of a material as exported."""
    for m in root.iter("material"):
        if m.get("name") == name:
            return {e.get("ref"): float(e.get("n")) for e in m
                    if e.tag in ("fraction", "composite")}, m
    return None, None


@case("AddMaterialCommand", "a formula")
def _(t):
    doc, world = t.newDoc()
    log = []
    t.run("AddMaterialCommand", (), [addMaterial("MyWater", "1.0 g/cm3", "H2O",
                                                 log)])
    t.need(doc.getObjectsByLabel("MyWater"), f"material is added; {log}")
    b = gd().makeBox(10, 10, 10, material="MyWater")
    t.check(b.material == "MyWater", "it can be used")
    parts, m = massFractions(t.export(doc), "MyWater")
    t.need(parts is not None, "it is in the GDML file")
    t.check(sorted(parts.values()) == [1, 2], f"H2O is exported as {parts}")
    t.near(float(m.find("D").get("value")), 1.0, "density")


@case("AddMaterialCommand", "a mixture")
def _(t):
    doc, world = t.newDoc()
    log = []
    t.run("AddMaterialCommand", (), [addMaterial(
        "Brass", "8.5 g/cm3", "0.89 Cu + 0.09 Zn + 0.02 Pb", log)])
    t.need(doc.getObjectsByLabel("Brass"), f"material is added; {log}")
    gd().makeBox(10, 10, 10, material="Brass")
    parts, m = massFractions(t.export(doc), "Brass")
    t.need(parts is not None, "it is in the GDML file")
    t.check([round(v, 3) for v in sorted(parts.values())] == [.02, .09, .89],
            f"exported as {parts}")


@case("AddMaterialCommand", "an element from isotopes")
def _(t):
    doc, world = t.newDoc()
    log = []
    t.run("AddMaterialCommand", (), [addMaterial(
        "EnrichedU", "18.9 g/cm3", "0.25 235U + 0.75 238U", log)])
    t.need(doc.getObjectsByLabel("EnrichedU"), f"material is added; {log}")
    gd().makeBox(10, 10, 10, material="EnrichedU")
    root = t.export(doc)
    parts, m = massFractions(root, "EnrichedU")
    t.need(parts is not None, "it is in the GDML file")
    names = {i.get("name") for i in root.iter("isotope")}
    t.check({"U235", "U238"} <= names, f"isotopes exported: {sorted(names)}")


@case("AddMaterialCommand", "a wrong formula")
def _(t):
    doc, world = t.newDoc()
    log = []
    before = t.names(doc)
    t.run("AddMaterialCommand", (), [addMaterial("Wrong", "1.0 g/cm3",
                                                 "0.5 NoSuchThing + 0.5 Cu",
                                                 log)])
    t.check(not t.new(doc, before), "nothing is added")
    t.check(log and "does not exist" in log[0], f"it says why: {log}")


# ---------------------------------------------- sensitive detector, surfaces
@case("SetSensDetCommand", "a volume")
def _(t):
    doc, world = t.newDoc()
    vol = gd().makeBox(10, 10, 10, material="G4_Si").InList[0]

    def fill(d):
        d.auxvalue.setText("Tracker")
        d.buttonSet.click()
    t.run("SetSensDetCommand", [vol], [fill])
    t.check(getattr(vol, "SensDet", None) == "Tracker", "SensDet is set")
    aux = [(a.get("auxtype"), a.get("auxvalue"))
           for a in t.export(doc).iter("auxiliary")]
    t.check(("SensDet", "Tracker") in aux, f"exported auxiliaries: {aux}")


def surfaceDoc(t, surfaceFirst=True):
    """Two touching blocks and an optical surface."""
    doc, world = t.newDoc()
    s = gd().makeOpticalSurface("Wrap") if surfaceFirst else None
    a = gd().makeBox(10, 10, 10, material="G4_Si").InList[0]
    b = gd().makeBox(10, 10, 10, material="G4_Si",
                     position=(10, 0, 0)).InList[0]
    s = s or gd().makeOpticalSurface("Wrap")
    doc.recompute()
    return doc, a, b, s


def skinCase(what, surfaceFirst):
    @case("SetSkinSurfaceCommand", what)
    def _(t):
        doc, a, b, s = surfaceDoc(t, surfaceFirst)

        def fill(d):
            d.surfacesCombo.setCurrentText(s.Name)
            d.buttonSet.click()
        t.run("SetSkinSurfaceCommand", [a], [fill])
        t.check(getattr(a, "SkinSurface", None) == s.Name,
                "SkinSurface is set")
        skins = [k.get("surfaceproperty")
                 for k in t.export(doc).iter("skinsurface")]
        t.check(len(skins) == 1, f"skin surfaces exported: {skins}")


skinCase("a volume", True)
skinCase("a surface newer than the volume", False)


@case("SetSkinSurfaceCommand", "a volume without the property")
def _(t):
    doc, a, b, s = surfaceDoc(t)
    vol = a.InList[0].newObject("App::Part", "PlainPart")

    def fill(d):
        d.surfacesCombo.setCurrentText(s.Name)
        d.buttonSet.click()
    t.run("SetSkinSurfaceCommand", [vol], [fill])
    t.check(getattr(vol, "SkinSurface", None) == s.Name, "SkinSurface is set")


@case("SetBorderSurfaceCommand", "two touching volumes")
def _(t):
    doc, a, b, s = surfaceDoc(t)
    before = t.names(doc)
    t.run("SetBorderSurfaceCommand", [s, a, b])
    t.need(len(t.new(doc, before)) == 1, "one border surface is added")
    n = [k.get("surfaceproperty") for k in t.export(doc).iter("bordersurface")]
    t.check(len(n) == 1, f"border surfaces exported: {n}")


@case("SetBorderSurfaceCommand", "volumes that do not touch")
def _(t):
    doc, a, b, s = surfaceDoc(t)
    b.Placement.Base = Vector(50, 0, 0)
    doc.recompute()
    before = t.names(doc)
    t.run("SetBorderSurfaceCommand", [s, a, b],
          [lambda d: buttons(d, "Cancel").click()])
    t.check(not t.new(doc, before), "Cancel adds nothing")
    t.run("SetBorderSurfaceCommand", [s, a, b],
          [lambda d: buttons(d, "Override").click()])
    t.check(len(t.new(doc, before)) == 1, "Override adds it")


@case("SetBorderSurfaceCommand", "wrong selections")
def _(t):
    doc, a, b, s = surfaceDoc(t)
    before = t.names(doc)
    said = []
    t.run("SetBorderSurfaceCommand", [a], [lambda d: said.append(d.text())])
    t.check(said and "select" in said[0], "it says what to select")
    c = gd().makeBox(5, 5, 5, material="G4_Si", position=(0, 30, 0)).InList[0]
    before = t.names(doc)
    said = []                                        # three parts, no surface
    t.run("SetBorderSurfaceCommand", [a, b, c],
          [lambda d: said.append(d.text())])
    t.check(said and "select" in said[0], "it says what to select")
    t.check(not t.new(doc, before), "nothing is added")


@case("SetBorderSurfaceCommand", "volumes inside other, moved, volumes")
def _(t):
    """They touch, seen from the world; not if each is seen from the volume it
    is in."""
    doc, world = t.newDoc()
    s = gd().makeOpticalSurface("Wrap")
    inner = []
    for x, y in ((-50, 45), (50, -45)):
        outer = gd().makeBox(100, 100, 100, material="G4_AIR",
                             position=(x, 0, 0)).InList[0]
        inner.append(gd().makeBox(10, 10, 10, material="G4_Si", parent=outer,
                                  position=(y, 0, 0)).InList[0])
    doc.recompute()
    before = t.names(doc)
    t.run("SetBorderSurfaceCommand", [s] + inner)
    t.need(len(t.new(doc, before)) == 1, "one border surface is added")
    n = len(list(t.export(doc).iter("bordersurface")))
    t.check(n == 1, f"{n} border surfaces exported")


# ---------------------------------------------------------------- new solids
def cutTube():
    """rmin 12, rmax 20, z 30, 4.713 rad between two tilted planes"""
    s = Part.makeCylinder(20, 200, Vector(0, 0, -100), Vector(0, 0, 1),
                          math.degrees(4.713))
    s = s.cut(Part.makeCylinder(12, 200, Vector(0, 0, -100)))
    for z, n in ((-15, Vector(0, -0.7, -0.71)), (15, Vector(0.7, 0, 0.71))):
        far = Part.makeBox(400, 400, 400, Vector(-200, -200, 0))
        far.Placement = Placement(Vector(0, 0, z),
                                  Rotation(Vector(0, 0, 1), n))
        s = s.cut(far)
    return s.Volume


def sphereVolume():
    return 2.02 * (1 - math.cos(2.02)) * (20 ** 3 - 10 ** 3) / 3


SOLIDS = {     # what the command makes, and its volume in mm3
    "BoxCommand": ("GDMLBox", 1000),
    "ConeCommand": ("GDMLCone", 2 / 2 * 10 / 3 * (9 + 49 + 21 - 1 - 16 - 4)),
    "ElTubeCommand": ("GDMLElTube", math.pi * 10 * 20 * 60),
    "EllipsoidCommand": ("GDMLEllipsoid", 4 / 3 * math.pi * 6000),
    "SphereCommand": ("GDMLSphere", sphereVolume()),
    "TorusCommand": ("GDMLTorus", 2 * math.pi ** 2 * 50 * (2500 - 100)),
    "TrapCommand": ("GDMLTrap", 420),
    "TubeCommand": ("GDMLTube", 1.57 / 2 * 39 * 10),
    "CutTubeCommand": ("GDMLcutTube", cutTube()),
}


def solidCase(command, kind, volume):
    @case(command, "makes, exports and reads back the solid")
    def _(t):
        doc, world = t.newDoc()
        before = t.names(doc)
        t.run(command)
        made = t.ofType(t.new(doc, before), kind)
        t.need(len(made) == 1, f"one {kind} is made")
        o = made[0]
        t.check(world in o.InList[0].InList, "it is in the world volume")
        t.check(o.Shape.isValid(), "its shape is valid")
        t.near(o.Shape.Volume, volume, "volume", 2e-3)
        t.check(isinstance(o.material, str) and o.material != "",
                "it has a material")
        t.roundTrip(doc, [o.Shape.Volume], 2e-3)


for _c, (_k, _v) in SOLIDS.items():
    solidCase(_c, _k, _v)


@case("BoxCommand", "in the selected volume, with the selected material")
def _(t):
    doc, world = t.newDoc()
    outer = gd().makeBox(100, 100, 100, material="G4_Al").InList[0]
    log = []
    t.run("AddMaterialCommand", (), [addMaterial("MyWater", "1.0 g/cm3", "H2O",
                                                 log)])
    before = t.names(doc)
    t.run("BoxCommand", [outer, doc.getObjectsByLabel("MyWater")[0]])
    made = t.ofType(t.new(doc, before), "GDMLBox")
    t.need(len(made) == 1, "one box is made")
    t.check(made[0].InList[0] in outer.Group, "it is in the selected volume")
    t.check(made[0].material == "MyWater", f"material is {made[0].material}")
    t.export(doc)


# ---------------------------------------------------------------- arrays
@case("Draft_ArrayTools", "the array commands are there, an array exports")
def _(t):
    doc, world = t.newDoc()
    for name in ("Draft_OrthoArray", "Draft_PolarArray", "Draft_PathArray"):
        t.check(name in FreeCADGui.listCommands(), f"{name} exists")
    import Draft
    b = gd().makeBox(10, 10, 10, material="G4_Al")
    a = Draft.make_ortho_array(b, Vector(20, 0, 0), Vector(0, 20, 0),
                               Vector(0, 0, 20), 3, 2, 1, use_link=False)
    b.InList[0].addObject(a) if a not in b.InList[0].Group else None
    doc.recompute()
    t.near(a.Shape.Volume, 6000, "volume of the array")
    t.export(doc)


# ---------------------------------------------------------------- booleans
def booleanCase(command, kind, volume):
    @case(command, "two volumes, one of them turned")
    def _(t):
        doc, world = t.newDoc()
        a = gd().makeBox(20, 20, 20, material="G4_Cu",
                         position=(40, 0, 0), rotation=(0, 0, 90))
        b = gd().makeBox(20, 20, 20, material="G4_Al", position=(50, 0, 0))
        want = t.globalShape(a).BoundBox
        if kind == "Part::Common":
            want = FreeCAD.BoundBox(40, -10, -10, 50, 10, 10)
        elif kind == "Part::Fuse":
            want = FreeCAD.BoundBox(30, -10, -10, 60, 10, 10)
        else:
            want = FreeCAD.BoundBox(30, -10, -10, 40, 10, 10)
        before = t.names(doc)
        t.run(command, [a.InList[0], b.InList[0]])
        made = [o for o in t.new(doc, before) if o.TypeId == kind]
        t.need(len(made) == 1, f"one {kind} is made")
        o = made[0]
        t.near(o.Shape.Volume, volume, "volume")
        t.nearBox(t.globalShape(o).BoundBox, want, "place")
        root = t.export(doc)
        refs = [m.get("ref") for m in root.iter("materialref")]
        t.check("G4_Cu" in refs, f"it keeps the first one's material: {refs}")
        t.near(sum(t.volumeOf(s) for s, _m in t.reimport().values()), volume,
               "volume after export and import")


booleanCase("BooleanCutCommand", "Part::Cut", 4000)
booleanCase("BooleanIntersectionCommand", "Part::Common", 4000)
booleanCase("BooleanUnionCommand", "Part::Fuse", 12000)


# ---------------------------------------------------------------- scale
@case("SetScaleCommand", "three factors")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")

    def fill(d):
        d.xScale.setValue(2)
        d.yScale.setValue(3)
        d.zScale.setValue(0.5)
        d.scaleButton.click()
    t.run("SetScaleCommand", [b], [fill])
    doc.recompute()
    t.near(b.Shape.Volume, 3000, "volume")
    root = t.export(doc)
    t.check(len(list(root.iter("scaledSolid"))) == 1, "exported as scaledSolid")
    t.near(sum(t.volumeOf(s) for s, _m in t.reimport().values()), 3000,
           "volume after export and import")


@case("SetScaleCommand", "uniform")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")

    def fill(d):
        d.checkBox.setChecked(True)
        d.xScale.setValue(2)
        d.scaleButton.click()
    t.run("SetScaleCommand", [b], [fill])
    doc.recompute()
    t.near(b.Shape.Volume, 8000, "volume")


@case("SetScaleCommand", "Cancel")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")

    def fill(d):
        d.xScale.setValue(2)
        d.cancelButton.click()
    t.run("SetScaleCommand", [b], [fill])
    doc.recompute()
    t.near(b.Shape.Volume, 1000, "volume")
    t.check(not hasattr(b, "scale"), "no scale is left behind")


@case("SetScaleCommand", "Cancel without a change")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")
    t.run("SetScaleCommand", [b], [lambda d: d.cancelButton.click()])
    t.near(b.Shape.Volume, 1000, "volume")


# ---------------------------------------------------------------- analyse
@case("AnalyseShapeCommand", "Convert to Native")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Block", Part.makeBox(30, 20, 10), PLACED)
    before = t.names(doc)

    def fill(d):
        t.check("primitive" in d.report.toPlainText(), "a box is recognised")
        t.need(d.btnNative.isEnabled(), "Convert to Native is enabled")
        d.btnNative.click()
        d.btnClose.click()
    t.run("AnalyseShapeCommand", [p], [fill])
    made = t.ofType(t.new(doc, before), "GDMLBox")
    t.need(len(made) == 1, "one GDMLBox is made")
    t.near(made[0].Shape.Volume, 6000, "volume")
    t.nearBox(t.globalShape(made[0]).BoundBox, t.where[p.Name], "place")


@case("AnalyseShapeCommand", "Recover CSG")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Bracket", bracket())
    before = t.names(doc)

    def fill(d):
        t.need(d.btnCSG.isEnabled(), "Recover CSG is enabled")
        d.btnCSG.click()
        d.btnNative.click()
        d.btnClose.click()
    t.run("AnalyseShapeCommand", [p], [fill])
    doc.recompute()
    cuts = [o for o in t.new(doc, before) if o.TypeId == "Part::Cut"]
    t.need(cuts, "a Part::Cut is made")
    t.near(cuts[-1].Shape.Volume, bracket().Volume, "volume")


@case("AnalyseShapeCommand", "Tessellate")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Bracket", bracket())
    before = t.names(doc)

    def fill(d):
        d.btnTess.click()
        d.btnClose.click()
    t.run("AnalyseShapeCommand", [p], [fill])
    t.check(len(t.ofType(t.new(doc, before), "GDMLTessellated")) == 1,
            "one tessellated solid is made")


# ---------------------------------------------------------------- tessellate
def checkTess(t, doc, source, made, rel, kinds=("GDMLTessellated",)):
    """One tessellated solid in the place of source, exported in place of
    it, named after it."""
    found = t.ofType(made, *kinds)
    t.need(len(found) == 1, f"one of {kinds} is made")
    o = found[0]
    t.check(source.Label in o.Label, f"'{o.Label}' is named after "
                                     f"'{source.Label}' (issue 185)")
    t.check(not source.ViewObject.Visibility, "the original is hidden")
    mesh = t.meshOf(o)
    t.need(mesh.CountFacets, "it has facets")
    t.check(mesh.isSolid(), "it is closed")
    t.near(mesh.Volume, source.Shape.Volume, "volume", rel)
    t.nearBox(mesh.BoundBox, t.where[source.Name], "place", 0.1)
    t.nearBox(t.globalShape(source).BoundBox, t.where[source.Name],
              "the original has not moved", 1e-3)
    return o


def exportTess(t, doc, source, rel):
    """The export holds the tessellated solid, once, and nothing else."""
    root = t.export(doc)
    solids = [s.tag for s in root.find("solids")]
    t.check(solids.count("tessellated") == 1,
            f"one tessellated solid is exported: {solids}")
    quads = len(list(root.iter("quadrangular")))
    t.check(quads == 0, f"{quads} quads are exported: Geant4 refuses those "
                        "that are not quite flat, and is slower with them")
    vols = [t.volumeOf(s) for s, _m in t.reimport().values()]
    t.near(sum(vols), source.Shape.Volume,
           "volume after export and import", rel)
    return root


@case("TessellateCommand", "a Part shape")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Bracket", bracket())
    before = t.names(doc)
    t.run("TessellateCommand", [p])
    checkTess(t, doc, p, t.new(doc, before), 0.01)


@case("TessellateCommand", "a Part shape, moved")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Bracket", bracket(), Placement(PLACED.Base, Rotation()))
    before = t.names(doc)
    t.run("TessellateCommand", [p])
    checkTess(t, doc, p, t.new(doc, before), 0.01)


@case("TessellateCommand", "a Part shape, moved and turned")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Bracket", bracket(), PLACED)
    before = t.names(doc)
    t.run("TessellateCommand", [p])
    checkTess(t, doc, p, t.new(doc, before), 0.01)


@case("TessellateCommand", "is exported in place of the original")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Bracket", bracket())
    t.run("TessellateCommand", [p])
    exportTess(t, doc, p, 0.01)


@case("TessellateCommand", "moved and turned, inside a moved volume")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Bracket", bracket(), PLACED)
    p.InList[0].Placement = PLACED
    doc.recompute()
    t.where[p.Name] = t.globalShape(p).BoundBox
    before = t.names(doc)
    t.run("TessellateCommand", [p])
    o = checkTess(t, doc, p, t.new(doc, before), 0.01)
    exportTess(t, doc, p, 0.01)
    back = list(t.reimport().values())
    t.need(len(back) == 1, "one solid is read back")
    t.nearBox(t.meshOf(back[0][0]).BoundBox, t.where[p.Name],
              "place after export and import", 0.1)


@case("TessellateCommand", "a GDML solid keeps its material")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    before = t.names(doc)
    t.run("TessellateCommand", [b])
    o = t.ofType(t.new(doc, before), "GDMLTessellated")
    t.need(len(o) == 1, "one tessellated solid is made")
    t.check(o[0].material == "G4_Cu", f"material is {o[0].material}")


# ---------------------------------------------------------------- Gmsh
GMSH = ("GDMLGmshTessellated",)


def gmsh(t, command, source, panel, before, **values):
    """Open the panel for source, set its fields, press its button."""
    needGmsh()
    t.run(command, [source])
    w = t.panel(panel)
    for k, v in values.items():
        if k == "meshType":
            w.meshType.setCurrentText(v)
        else:
            getattr(w, k).value.setText(str(v))
    t.press(w.buttonMesh)
    t.closePanel()
    return t.new(source.Document, before)


def facetSizes(o):
    return {len(f) for f in o.Proxy.facets}


def gmshCases(command, panel, values, quads, rel=0.02):
    @case(command, "a Part shape, moved and turned")
    def _(t):
        doc, world = t.newDoc()
        p = t.part(world, "Arm_150", bracket(), PLACED)
        made = gmsh(t, command, p, panel, t.names(doc), **values)
        o = checkTess(t, doc, p, made, rel, GMSH)
        t.check(getattr(p, "exportFlag", True) is False,
                "the original is not exported")
        n = facetSizes(o)
        t.check((4 in n) == quads, f"facets with {sorted(n)} corners")
        exportTess(t, doc, p, rel)

    def again(t, fromTess):
        """Mesh a tube, then again with a finer mesh, which has to replace
        the first."""
        doc, world = t.newDoc()
        b = gd().makeTube(0, 10, 20, material="G4_Cu")
        before = t.names(doc)
        o = t.ofType(gmsh(t, command, b, panel, before, **values), *GMSH)
        t.need(len(o) == 1, "one tessellated solid is made")
        first = len(o[0].Proxy.facets)
        finer = dict(values)
        if "maxLen" in finer:
            finer.update(maxLen=2, curveLen=2, pointLen=2)
        else:
            finer.update(surfaceDeviation=0.01, angularDeviation=5)
        made = gmsh(t, command, o[0] if fromTess else b, panel, before,
                    **finer)
        t.check(len(t.ofType(made, *GMSH)) == 1,
                "there is still one tessellated solid")
        n = len(o[0].Proxy.facets)
        t.check(n > first, f"{n} facets, was {first}")
        t.check(o[0].numFacets == n, f"numFacets is {o[0].numFacets}, not {n}")
        return doc, b, o[0]

    @case(command, "a GDML solid, meshed again with other values")
    def _(t):
        doc, b, o = again(t, False)
        exportTess(t, doc, b, rel)

    @case(command, "a GDML solid keeps its material")
    def _(t):
        doc, world = t.newDoc()
        b = gd().makeTube(0, 10, 20, material="G4_Cu")
        o = t.ofType(gmsh(t, command, b, panel, t.names(doc), **values), *GMSH)
        t.need(len(o) == 1, "one tessellated solid is made")
        t.check(o[0].material == "G4_Cu", f"material is {o[0].material}")

    @case(command, "a tessellated solid, meshed again")
    def _(t):
        doc, b, o = again(t, True)
        exportTess(t, doc, b, rel)

    @case(command, "opened again, the panel has the last values")
    def _(t):
        """...and its button works without touching them."""
        doc, world = t.newDoc()
        b = gd().makeTube(0, 10, 20, material="G4_Cu")
        before = t.names(doc)
        mine = dict(values)
        if "maxLen" in mine:
            mine.update(meshType="Quadrangular", maxLen=4, curveLen=6,
                        pointLen=7)
        else:
            mine.update(surfaceDeviation=0.2, angularDeviation=20)
        o = t.ofType(gmsh(t, command, b, panel, before, **mine), *GMSH)
        t.need(len(o) == 1, "one tessellated solid is made")
        first = len(o[0].Proxy.facets)
        t.run(command, [b])
        w = t.panel(panel)
        for k, v in mine.items():
            if k == "meshType":
                t.check(w.meshType.currentText() == v,
                        f"meshType is {w.meshType.currentText()}, was {v}")
            else:
                text = getattr(w, k).value.text()
                t.check(re.fullmatch(r"[\d.]+", text) and float(text) == v,
                        f"{k} is '{text}', was {v}")
        t.press(w.buttonMesh)
        t.closePanel()
        n = len(o[0].Proxy.facets)
        t.check(n == first, f"the same mesh: {n} facets, was {first}")

    @case(command, "gmsh is not installed")
    def _(t):
        """Must say so, once, and make nothing (what issue 185 ran into)."""
        from freecad.gdml import GmshUtils
        doc, world = t.newDoc()
        p = t.part(world, "Block", Part.makeBox(10, 10, 10))
        before = t.names(doc)
        there, said = GmshUtils._GMSH_AVAILABLE, []
        GmshUtils._GMSH_AVAILABLE = False
        try:
            t.run(command, [p])
            w = t.panel(panel)
            # the message is a modal box that opens on the button press
            QtCore.QTimer.singleShot(300, lambda: _closeBox(said))
            t.press(w.buttonMesh, quiet=False)
            pump(400)
        finally:
            GmshUtils._GMSH_AVAILABLE = there
        t.closePanel()
        text = " ".join(said + t.lastErrors)
        t.check("pip install" in text, f"it says how to install gmsh: {text}")
        t.check("NameError" not in text and "Traceback" not in text,
                f"no Python error: {text}")
        t.check(not t.new(doc, before), "nothing is made")


def _closeBox(said):
    w = modalDialog()
    if w is not None:
        if isinstance(w, QtWidgets.QMessageBox):
            said.append(w.text() + " " + w.informativeText())
        w.close()


gmshCases("TessellateGmshCommand", "AddTessellateWidget",
          {"meshType": "Triangular", "maxLen": 5, "curveLen": 5,
           "pointLen": 5}, False)
gmshCases("TessGmshMinCommand", "AddMinTessellateWidget",
          {"surfaceDeviation": 0.1, "angularDeviation": 15}, True)
gmshCases("TessGmshMinQuadCommand", "AddMinTessellateWidget",
          {"surfaceDeviation": 0.1, "angularDeviation": 15}, True)


@case("TessellateGmshCommand", "a tessellated solid whose original is gone")
def _(t):
    """Says that it cannot be meshed again, and opens no panel."""
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    o = t.ofType(gmsh(t, "TessGmshMinCommand", b, "AddMinTessellateWidget",
                      t.names(doc)), *GMSH)[0]
    doc.removeObject(b.Name)
    for command in ("TessellateGmshCommand", "TessGmshMinCommand",
                    "TessGmshMinQuadCommand"):
        said = []
        t.run(command, [o], [lambda w: said.append(w.text())], quiet=False)
        t.check("cannot be meshed again" in " ".join(said),
                f"{command} says: {said}")
        t.check(not FreeCADGui.Control.activeDialog(), "no panel is open")


@case("TessellateGmshCommand", "the tessellated solid is deleted")
def _(t):
    """The export warns that the original is left out; it can be meshed
    again."""
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    for command, panel in (
            ("TessellateGmshCommand", "AddTessellateWidget"),
            ("TessGmshMinCommand", "AddMinTessellateWidget")):
        before = t.names(doc)
        made = t.ofType(gmsh(t, command, b, panel, before), *GMSH)
        t.need(len(made) == 1, f"{command}: one tessellated solid is made")
        exportTess(t, doc, b, 0.05)
        FreeCAD.setActiveDocument(doc.Name)
        doc.removeObject(made[0].Name)
        t.export(doc, warnings=True)
        with open(t.gdml + ".log", encoding="utf-8") as f:
            t.check("tessellation that replaced it is gone" in f.read(),
                    "the export warns about it")


@case("TessellateGmshCommand", "a volume with others inside it")
def _(t):
    """The tessellation takes the place of the solid that holds them."""
    doc, world = t.newDoc()
    outer = gd().makeTube(0, 50, 80, material="G4_Al")
    vol = outer.InList[0]
    gd().makeBox(10, 10, 10, material="G4_Cu", parent=vol)
    gmsh(t, "TessGmshMinCommand", outer, "AddMinTessellateWidget",
         t.names(doc))
    root = t.export(doc)
    s = root.find("structure")
    t.check(s.find("assembly") is None, "no assembly is made of it")
    mother = [v for v in s.findall("volume") if v.get("name") == vol.Label]
    t.need(len(mother) == 1, f"volume {vol.Label} is exported")
    t.check(len(mother[0].findall("physvol")) == 1, "the box is inside it")
    tags = sorted(x.tag for x in root.find("solids"))
    t.check(tags == ["box", "box", "tessellated"], f"solids: {tags}")


@case("TessellateGmshCommand", "one Gmsh command after another")
def _(t):
    """Any of them can mesh again what another one made."""
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    before = t.names(doc)
    full = ("TessellateGmshCommand", "AddTessellateWidget",
            {"maxLen": 5, "curveLen": 5, "pointLen": 5})
    small = ("TessGmshMinCommand", "AddMinTessellateWidget",
             {"surfaceDeviation": 0.1, "angularDeviation": 15})
    quad = ("TessGmshMinQuadCommand",) + small[1:]
    source = b
    for command, panel, values in (full, quad, small, full):
        made = t.ofType(gmsh(t, command, source, panel, before, **values),
                        *GMSH)
        t.need(len(made) == 1, f"{command}: one tessellated solid")
        source = made[0]
        t.check(source.keepQuads == (command == quad[0]),
                f"{command}: keepQuads is {source.keepQuads}")
    exportTess(t, doc, b, 0.02)


@case("TessellateGmshCommand", "Quadrangular")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Arm_150", bracket())
    made = gmsh(t, "TessellateGmshCommand", p, "AddTessellateWidget",
                t.names(doc), meshType="Quadrangular", maxLen=5, curveLen=5,
                pointLen=5)
    o = checkTess(t, doc, p, made, 0.02, GMSH)
    n = [len(f) for f in o.Proxy.facets]
    t.check(n.count(4) > len(n) / 2,
            f"{n.count(4)} of {len(n)} facets are quads")
    exportTess(t, doc, p, 0.02)


@case("TessellateGmshCommand", "quads that are not convex or not flat")
def _(t):
    """Exported as two triangles, cut so that they do not fold over."""
    from freecad.gdml.GDMLShared import splitQuad
    square = [Vector(0, 0, 0), Vector(1, 0, 0), Vector(1, 1, 0),
              Vector(0, 1, 0)]
    for name, i, corner in (("flat", 2, square[2]),
                            ("concave", 2, Vector(0.2, 0.2, 0)),
                            ("concave", 1, Vector(0.2, 0.8, 0)),
                            ("three in a line", 2, Vector(0.5, 0.5, 0)),
                            ("not flat", 3, Vector(0, 1, 0.3))):
        p = list(square)
        p[i] = corner
        cut = splitQuad(p)
        t.check(sorted({c for f in cut for c in f}) == [0, 1, 2, 3],
                f"{name}: all corners are used")
        z = [(p[b] - p[a]).cross(p[c] - p[a]).z for a, b, c in cut]
        t.check(min(z) > 0.01, f"{name}: both triangles face the same way: "
                               f"{z}")


# ---------------------------------------------------------------- decimate
def tessellatedSphere(t):
    doc, world = t.newDoc()
    p = t.part(world, "Ball", Part.makeSphere(20))
    before = t.names(doc)
    t.run("TessellateCommand", [p])
    o = t.ofType(t.new(doc, before), "GDMLTessellated")
    t.need(len(o) == 1, "a tessellated sphere to start with")
    return doc, p, o[0]


def facetCount(o):
    import re
    m = re.search(r"\d+", str(o.facets)) if hasattr(o, "facets") else None
    return int(m.group()) if m else len(o.Shape.Faces)


@case("DecimateCommand", "Decimate Reduction")
def _(t):
    doc, p, o = tessellatedSphere(t)
    first = facetCount(o)
    t.run("DecimateCommand", [o])
    w = t.panel("AddDecimateWidget")
    w.tolerance.value.setText("1.0")
    w.reduction.value.setText("0.5")
    t.press(w.buttonReduction)
    t.closePanel()
    n = facetCount(o)
    t.check(0 < n < first, f"{n} facets, was {first}")
    t.near(o.Shape.Volume, p.Shape.Volume, "volume", 0.1)


@case("DecimateCommand", "Decimate To Size")
def _(t):
    doc, p, o = tessellatedSphere(t)
    first = facetCount(o)
    t.run("DecimateCommand", [o])
    w = t.panel("AddDecimateWidget")
    w.targetSize.value.setText("200")
    t.press(w.buttonToSize)
    t.closePanel()
    n = facetCount(o)
    t.check(0 < n <= 220, f"{n} facets, was {first}, asked for 200")


@case("DecimateCommand", "a Gmsh tessellation")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Ball", Part.makeSphere(20))
    o = t.ofType(gmsh(t, "TessellateGmshCommand", p, "AddTessellateWidget",
                      t.names(doc), maxLen=3, curveLen=20, pointLen=3),
                 *GMSH)[0]
    first = len(o.Proxy.facets)
    t.run("DecimateCommand", [o])
    w = t.panel("AddDecimateWidget")
    w.targetSize.value.setText("200")
    t.press(w.buttonToSize)
    t.closePanel()
    t.check(0 < len(o.Proxy.facets) <= 220,
            f"{len(o.Proxy.facets)} facets, was {first}, asked for 200")
    exportTess(t, doc, p, 0.1)


@case("DecimateCommand", "a mesh")
def _(t):
    doc, world = t.newDoc()
    m = doc.addObject("Mesh::Feature", "Ball")
    m.Mesh = MeshPart.meshFromShape(Shape=Part.makeSphere(20),
                                    LinearDeflection=0.1,
                                    AngularDeflection=0.3)
    first = m.Mesh.CountFacets
    t.run("DecimateCommand", [m])
    w = t.panel("AddDecimateWidget")
    w.tolerance.value.setText("1.0")
    w.reduction.value.setText("0.5")
    t.press(w.buttonReduction)
    t.closePanel()
    t.check(0 < m.Mesh.CountFacets < first,
            f"{m.Mesh.CountFacets} facets, was {first}")


# ---------------------------------------------------------------- meshes
def taskButton(kind=QtWidgets.QDialogButtonBox.Ok):
    for box in FreeCADGui.getMainWindow().findChildren(
            QtWidgets.QDialogButtonBox):
        b = box.button(kind)
        if b is not None and b.isVisible():
            return b
    raise Failed("the task panel has no such button")


@case("Mesh_FromPartShape", "names, and on to Mesh 2 Tess (issue 185)")
def _(t):
    """FreeCAD's own command.  Its mesh has to go through Mesh 2 Tess."""
    doc, world = t.newDoc()
    p = t.part(world, "Arm_150", bracket())
    before = t.names(doc)
    t.run("Mesh_FromPartShape", [p])
    pump(100)
    t.press(taskButton())
    t.closePanel()
    m = [o for o in t.new(doc, before) if o.TypeId == "Mesh::Feature"]
    t.need(len(m) == 1, "one mesh is made")
    t.check("Arm_150" in m[0].Label, f"the mesh is called '{m[0].Label}'")
    before = t.names(doc)
    t.run("Mesh2TessCommand", m, [ok])
    o = t.ofType(t.new(doc, before), "GDMLSampledTessellated")
    t.need(len(o) == 1, "one tessellated solid is made")
    vol = o[0].InList[0]
    t.check("Arm_150" in vol.Label, f"the volume is called '{vol.Label}'")


@case("Mesh_Evaluation", "opens for a mesh")
def _(t):
    """FreeCAD's own command."""
    doc, world = t.newDoc()
    m = doc.addObject("Mesh::Feature", "Ball")
    m.Mesh = Mesh.createSphere(10.0, 20)
    t.run("Mesh_Evaluation", [m])
    pump(100)
    for w in QtWidgets.QApplication.topLevelWidgets():
        if w.isVisible() and "Evaluat" in w.windowTitle():
            w.close()
    for d in FreeCADGui.getMainWindow().findChildren(QtWidgets.QDialog):
        if "Evaluat" in d.windowTitle():
            d.close()


def ok(d):
    d.buttonBox.button(QtWidgets.QDialogButtonBox.Ok).click()


def meshDoc(t, label="Arm_150"):
    doc, world = t.newDoc()
    vol = world.newObject("App::Part", "MeshVol")
    m = vol.newObject("Mesh::Feature", label)
    m.Mesh = MeshPart.meshFromShape(Shape=bracket(), LinearDeflection=0.1,
                                    AngularDeflection=0.5)
    doc.recompute()
    return doc, world, m


@case("Mesh2TessGroupCommand", "offers Mesh 2 Tess")
def _(t):
    from freecad.gdml import GDMLCommands
    t.check("Mesh2TessCommand" in GDMLCommands.Mesh2TessGroup().GetCommands(),
            "Mesh2TessCommand is offered")


@case("Mesh2TessCommand", "Full solid")
def _(t):
    doc, world, m = meshDoc(t)
    before = t.names(doc)
    t.run("Mesh2TessCommand", [m], [ok])
    o = t.ofType(t.new(doc, before), "GDMLSampledTessellated")
    t.need(len(o) == 1, "one tessellated solid is made")
    t.near(o[0].Shape.Volume, m.Mesh.Volume, "volume")
    t.check(m.Label in o[0].Label or m.Label in o[0].InList[0].Label,
            f"'{o[0].Label}' in '{o[0].InList[0].Label}' is named after "
            f"'{m.Label}'")
    root = t.export(doc)
    n = [len(list(s)) for s in root.iter("tessellated")]
    t.check(n == [m.Mesh.CountFacets], f"facets exported: {n}, should be "
                                       f"[{m.Mesh.CountFacets}]")
    t.near(sum(t.volumeOf(s) for s, _m in t.reimport().values()),
           m.Mesh.Volume, "volume after export and import")


@case("Mesh2TessCommand", "Samples only")
def _(t):
    doc, world, m = meshDoc(t)
    before = t.names(doc)

    def fill(d):
        d.samplesRadioButton.setChecked(True)
        d.fractionSpinBox.setValue(20)
        ok(d)
    t.run("Mesh2TessCommand", [m], [fill])
    o = t.ofType(t.new(doc, before), "GDMLSampledTessellated")
    t.need(len(o) == 1, "one tessellated solid is made")
    root = t.export(doc)
    n = [len(list(s)) for s in root.iter("tessellated")]
    t.check(n == [m.Mesh.CountFacets], f"all facets are exported: {n}, should "
                                       f"be [{m.Mesh.CountFacets}]")


@case("Mesh2TessCommand", "Cancel")
def _(t):
    doc, world, m = meshDoc(t)
    before = t.names(doc)
    t.run("Mesh2TessCommand", [m], [
        lambda d: d.buttonBox.button(QtWidgets.QDialogButtonBox.Cancel)
        .click()])
    t.check(not t.new(doc, before), "nothing is made")


@case("Tess2MeshCommand", "a tessellated solid")
def _(t):
    doc, p, o = tessellatedSphere(t)
    before = t.names(doc)
    t.run("Tess2MeshCommand", [o])
    m = [x for x in t.new(doc, before) if x.TypeId == "Mesh::Feature"]
    t.need(len(m) == 1, "one mesh is made")
    t.near(m[0].Mesh.Volume, o.Shape.Volume, "volume", 0.01)
    t.check(m[0].Mesh.isSolid(), "the mesh is closed")


@case("Tess2MeshCommand", "after Mesh 2 Tess")
def _(t):
    doc, world, m = meshDoc(t)
    before = t.names(doc)
    t.run("Mesh2TessCommand", [m], [ok])
    o = t.ofType(t.new(doc, before), "GDMLSampledTessellated")
    t.need(len(o) == 1, "a tessellated solid to start with")
    before = t.names(doc)
    t.run("Tess2MeshCommand", o)
    back = [x for x in t.new(doc, before) if x.TypeId == "Mesh::Feature"]
    t.need(len(back) == 1, "one mesh is made")
    t.near(back[0].Mesh.Volume, m.Mesh.Volume, "volume")


@case("Tess2MeshCommand", "a tessellated solid with quads, from a GDML file")
def _(t):
    from freecad.gdml import importGDML
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                        "gmsh_min_reference", "exported_quads",
                        "block_with_hole_Gmsh_Min_Quad.gdml")
    doc = FreeCAD.newDocument("Quads")
    importGDML.processGDML(doc, False, path, False, 1, False)
    doc.recompute()
    solid = t.ofType(doc.Objects, "GDMLSampledTessellated")
    t.need(len(solid) == 1 and 4 in solid[0].vertsPerFacet, "it has quads")
    before = t.names(doc)
    t.run("Tess2MeshCommand", solid)
    m = [x for x in t.new(doc, before) if x.TypeId == "Mesh::Feature"]
    t.need(len(m) == 1, "one mesh is made")
    t.near(m[0].Mesh.Volume, bracket().Volume, "volume", 0.01)
    t.check(m[0].Mesh.isSolid(), "the mesh is closed")


@case("Tess2MeshCommand", "a Gmsh tessellation")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Arm_150", bracket(), PLACED)
    o = t.ofType(gmsh(t, "TessellateGmshCommand", p, "AddTessellateWidget",
                      t.names(doc), meshType="Quadrangular", maxLen=5,
                      curveLen=5, pointLen=5), *GMSH)
    before = t.names(doc)
    t.run("Tess2MeshCommand", o)
    m = [x for x in t.new(doc, before) if x.TypeId == "Mesh::Feature"]
    t.need(len(m) == 1, "one mesh is made")
    t.near(m[0].Mesh.Volume, bracket().Volume, "volume", 0.02)
    t.nearBox(m[0].Mesh.BoundBox, t.where[p.Name], "place", 0.1)


# ---------------------------------------------------------------- tetrahedra
def tetraVolume(root):
    """Sum of the volumes of the tetrahedra in a GDML file."""
    at = {p.get("name"): Vector(*(float(p.get(c)) for c in "xyz"))
          for p in root.iter("position") if p.get("name")}
    total = 0
    for x in root.iter("tet"):
        a, b, c, d = (at[x.get(f"vertex{i}")] for i in (1, 2, 3, 4))
        total += abs((b - a).cross(c - a).dot(d - a)) / 6
    return total


def tetrahedra(t, doc, source):
    needGmsh()
    before = t.names(doc)
    t.run("TetrahedronCommand", [source])
    o = t.ofType(t.new(doc, before), "GDMLTetrahedron")
    t.need(len(o) == 1, "one GDMLTetrahedron is made")
    t.check(len(o[0].Proxy.Tetra) > 0, "it has tetrahedra")
    return o[0]


def checkTetra(t, doc, number, volume, material):
    root = t.export(doc)
    solids = [s.tag for s in root.find("solids")]
    t.check(solids == ["box"] + ["tet"] * number,
            f"solids: {len(solids)}, should be the world and {number} tet")
    t.near(tetraVolume(root), volume, "volume of the tetrahedra", 1e-6)
    used = {m.get("ref") for v in root.iter("volume")
            for m in v.iter("materialref")} - {"G4_AIR"}
    t.check(used == {material}, f"materials: {used}")
    return root


@case("TetrahedronCommand", "a Part shape")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Block", Part.makeBox(30, 20, 10), PLACED)
    o = tetrahedra(t, doc, p)
    root = checkTetra(t, doc, len(o.Proxy.Tetra), 6000, o.material)
    placed = [v.find("volumeref").get("ref") for v in root.iter("physvol")]
    t.check("Vol_Block" in placed, "the volume is in the world")


@case("TetrahedronCommand", "a GDML solid, saved and opened again")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(30, 20, 10, material="G4_Cu", position=(5, 6, 7))
    o = tetrahedra(t, doc, b)
    n, name = len(o.Proxy.Tetra), o.Name
    checkTetra(t, doc, n, 6000, "G4_Cu")
    path = os.path.splitext(t.gdml)[0] + ".FCStd"
    doc.saveAs(path)
    FreeCAD.closeDocument(doc.Name)
    doc = FreeCAD.openDocument(path)
    checkTetra(t, doc, n, 6000, "G4_Cu")
    # a document from before they were saved: only the shape is left
    o = doc.getObject(name)
    del o.Proxy.Tetra
    checkTetra(t, doc, n, 6000, "G4_Cu")


@case("TetrahedronCommand", "two, one of them holding a volume")
def _(t):
    """Names must not clash, and the volume inside has to stay."""
    doc, world = t.newDoc()
    a = gd().makeBox(10, 10, 10, material="G4_Cu")
    b = gd().makeBox(10, 10, 10, material="G4_Al", position=(50, 0, 0))
    gd().makeTube(0, 1, 2, material="G4_Si", parent=b.InList[0],
                  position=(0, 0, 30))
    n = sum(len(tetrahedra(t, doc, x).Proxy.Tetra) for x in (a, b))
    root = t.export(doc)
    tags = [s.tag for s in root.find("solids")]
    t.check(tags.count("tet") == n and tags.count("tube") == 1,
            f"{tags.count('tet')} tet, should be {n}; "
            f"{tags.count('tube')} tube")


# ---------------------------------------------------------------- compound
@case("AddCompound", "the world volume")
def _(t):
    doc, world = t.newDoc()
    gd().makeBox(10, 10, 10, material="G4_Al")
    gd().makeBox(10, 10, 10, material="G4_Cu", position=(30, 0, 0))
    t.export(doc)
    with open(t.gdml, encoding="utf-8") as f:
        first = f.read()
    before = t.names(doc)
    t.run("AddCompound", [world])
    new = t.new(doc, before)
    c = [o for o in new if o.TypeId == "Part::Compound"]
    t.need(len(c) == 1, "one compound is made")
    t.check(len(c[0].Shape.Solids) == 2, f"it has {len(c[0].Shape.Solids)} "
                                         "solids, should be 2")
    t.nearBox(c[0].Shape.BoundBox, FreeCAD.BoundBox(-5, -5, -5, 35, 5, 5),
              "place")
    density = {o.Material["Name"]:
               FreeCAD.Units.Quantity(o.Material["Density"])
               .getValueAs("kg/m^3").Value
               for o in new if hasattr(o, "Material") and "Name" in o.Material}
    t.need(set(density) == {"G4_Al", "G4_Cu"}, f"FEM materials: {density}")
    t.near(density["G4_Al"], 2699, "density of G4_Al", 1e-3)
    t.near(density["G4_Cu"], 8960, "density of G4_Cu", 1e-3)
    t.export(doc)
    with open(t.gdml, encoding="utf-8") as f:
        t.check(f.read() == first, "the GDML export is the same as before")


@case("AddCompound", "a volume with others inside it")
def _(t):
    doc, world = t.newDoc()
    outer = gd().makeBox(50, 50, 50, material="G4_Al").InList[0]
    gd().makeBox(10, 10, 10, material="G4_Cu", parent=outer,
                 position=(15, 0, 0))
    t.export(doc)
    with open(t.gdml, encoding="utf-8") as f:
        first = f.read()
    before = t.names(doc)
    t.run("AddCompound", [outer])
    c = [o for o in t.new(doc, before) if o.TypeId == "Part::Compound"]
    t.need(len(c) == 1, "one compound is made")
    t.check(len(c[0].Shape.Solids) == 2, f"it has {len(c[0].Shape.Solids)} "
                                         "solids, should be 2")
    t.export(doc)
    with open(t.gdml, encoding="utf-8") as f:
        t.check(f.read() == first, "the GDML export is the same as before")
