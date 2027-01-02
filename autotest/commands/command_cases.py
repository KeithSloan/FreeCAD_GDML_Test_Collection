"""Tests of the GDML menu commands, from Set Material downwards, in the order
of the menu.  See README.md for how to add one."""
import ast
import math
import re
import os
import tempfile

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


@case("Menu", "Gmsh Min is gone")
def _(t):
    """Dropped: see benchmark/BENCHMARK.md in the workbench."""
    import freecad.gdml
    path = os.path.join(os.path.dirname(freecad.gdml.__file__), "init_gui.py")
    with open(path, encoding="utf-8") as f:
        source = f.read()
    for name in DISABLED:
        t.check(name not in source, f"{name} is not in the menu or toolbar")
        t.check(name not in FreeCADGui.listCommands(),
                f"{name} is not registered")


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
            "Mesh_Evaluation", "MeshSizeCommand", "CheckOverlapsCommand"}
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


@case("SetSensDetCommand", "several volumes, one of them by a link")
def _(t):
    """One dialog for all.  It used to open once for each, and set only the
    first."""
    doc, world = t.newDoc()
    boxes = [gd().makeBox(10, 10, 10, material="G4_Si",
                          position=(20 * i, 0, 0)) for i in range(4)]
    vols = [b.InList[0] for b in boxes]
    link = world.newObject("App::Link", "Link")
    link.LinkedObject = vols[2]
    link.Placement = FreeCAD.Placement(Vector(0, 50, 0), FreeCAD.Rotation())
    doc.recompute()
    shown = []

    def fill(d):
        shown.append((d.volumes.text(), d.auxvalue.text()))
        d.auxvalue.setText("Tracker")
        d.buttonSet.click()
    t.run("SetSensDetCommand", [vols[0], vols[1], link, boxes[3]], [fill],
          quiet=False)
    t.check("3 volumes" in shown[0][0], f"the dialog shows {shown}")
    got = [getattr(v, "SensDet", None) for v in vols]
    t.check(got == ["Tracker"] * 3 + [None], f"SensDet: {got}")
    out = t.export(doc).find("structure")
    got = [v.get("name") for v in out.findall("volume")
           for a in v.findall("auxiliary") if a.get("auxtype") == "SensDet"]
    t.check(sorted(got) == sorted(v.Label for v in vols[:3]),
            f"exported for {got}")
    t.run("SetSensDetCommand", vols[:2], [fill])
    t.check(shown[1][1] == "Tracker", "the dialog starts with what it is")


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
    """Open the panel for source (one object or a list), set its fields,
    press its button."""
    needGmsh()
    if not isinstance(source, list):
        source = [source]
    t.run(command, source)
    w = t.panel(panel)
    for k, v in values.items():
        if k == "meshType":
            w.meshType.setCurrentText(v)
        elif k in ("ownSize", "together"):
            getattr(w, k).setChecked(v)
        else:
            t.check(getattr(w, k).isEnabled(), f"{k} can be set")
            getattr(w, k).value.setText(str(v))
    t.press(w.buttonMesh)
    t.closePanel()
    return t.new(source[0].Document, before)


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
            finer.update(maxLen=3, accuracy=0.1)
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
            mine.update(meshType="Quadrangular", maxLen=4, accuracy=0.25,
                        segments=15)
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
          {"meshType": "Triangular", "maxLen": 5, "accuracy": 0.5}, False)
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
            {"maxLen": 5, "accuracy": 0.3})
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


FULL = ("TessellateGmshCommand", "AddTessellateWidget")


@case("TessellateGmshCommand", "a coarser mesh leaves nothing of the finer")
def _(t):
    """In the 3D view, where facets of the mesh before used to stay."""
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    count = []
    for size in (2, 20):
        gmsh(t, FULL[0], b, FULL[1], t.names(doc), maxLen=size, accuracy=0.1)
        o = b.tessellated
        shown = o.ViewObject.Proxy
        t.check(shown._coords.point.getNum() == len(o.Proxy.vertex),
                f"{shown._coords.point.getNum()} points are drawn, "
                f"not {len(o.Proxy.vertex)}")
        n = sum(len(f) + 1 for f in o.Proxy.facets)
        t.check(shown._face_set.coordIndex.getNum() == n,
                f"{shown._face_set.coordIndex.getNum()} indices, not {n}")
        count.append(len(o.Proxy.facets))
    t.check(count[1] < count[0], f"facets: {count}")


def severalParts(t):
    """Three parts of very different size, as from a STEP file."""
    doc, world = t.newDoc()
    parts = [t.part(world, "Frame", bracket(), PLACED),
             t.part(world, "Pin", Part.makeCylinder(3, 30),
                    FreeCAD.Placement(Vector(-60, -50, 0),
                                      FreeCAD.Rotation(Vector(1, 0, 0), 40))),
             gd().makeBox(20, 30, 40, material="G4_Cu",
                          position=(-60, 60, 0))]
    return doc, world, parts


def checkSeveral(t, doc, parts):
    """Each has one tessellation next to it, with its name, place, volume
    and material, and only those are exported."""
    out = t.export(doc)
    names = [s.get("name") for s in out.find("solids")
             if s.tag == "tessellated"]
    t.check(len(names) == len(parts), f"exported: {names}")
    for p in parts:
        o = getattr(p, "tessellated", None)
        t.need(o is not None, f"{p.Label} is tessellated")
        t.check(o.Label.startswith("GDMLTessellate_" + p.Label), o.Label)
        t.check(o.InList and p.InList[0] in o.InList, f"{o.Label}: volume")
        t.check(p.exportFlag is False, f"{p.Label} is not exported")
        t.check(not p.ViewObject.Visibility and o.ViewObject.Visibility,
                f"{o.Label} is shown in place of the original")
        t.near(t.meshOf(o).Volume, p.Shape.Volume, f"{o.Label}: volume", 0.06)
        box = FreeCAD.BoundBox()
        for v in o.Proxy.vertex:
            box.add(FreeCAD.Vector(v))
        for a in ("XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax"):
            t.check(abs(getattr(box, a)
                        - getattr(p.Shape.BoundBox, a)) < 1.0,
                    f"{o.Label}: {a} is in the right place")
    t.check(parts[-1].tessellated.material == "G4_Cu", "keeps its material")


@case("TessellateGmshCommand", "several objects at once (issue 185)")
def _(t):
    doc, world, parts = severalParts(t)
    before = t.names(doc)
    made = t.ofType(gmsh(t, FULL[0], parts, FULL[1], before), *GMSH)
    t.check(len(made) == 3, f"{len(made)} tessellations, not 3")
    checkSeveral(t, doc, parts)
    sizes = [p.tessellated.meshMaxLen.Value for p in parts]
    t.check(len(set(sizes)) == 3, f"each its own max length: {sizes}")
    t.check(set(FreeCADGui.Selection.getSelection()) == set(made),
            "the tessellations are selected")
    # again, by a mixture of originals and tessellations, with one size
    first = [len(p.tessellated.Proxy.facets) for p in parts]
    mixed = [parts[0], parts[0].tessellated, parts[1].tessellated, parts[2]]
    gmsh(t, FULL[0], mixed, FULL[1], before, ownSize=False, maxLen=3,
         accuracy=0.05)
    t.check(len(t.ofType(t.new(doc, before), *GMSH)) == 3, "still three")
    checkSeveral(t, doc, parts)
    for p, n in zip(parts, first):
        o = p.tessellated
        t.check(o.meshMaxLen.Value == 3 and len(o.Proxy.facets) > n,
                f"{o.Label}: {n} facets, then {len(o.Proxy.facets)}")


@case("TessellateGmshCommand", "a volume or a group is selected")
def _(t):
    """All the solids in it, but not the world box, nor the parts of a
    boolean."""
    doc, world, parts = severalParts(t)
    cut = gd().makeSubtraction(gd().makeBox(20, 20, 20, material="G4_Al"),
                       gd().makeBox(5, 5, 40, material="G4_Al"))
    doc.recompute()
    parts.insert(0, cut)
    before = t.names(doc)
    for _i in range(2):         # the second time there are tessellations
        made = t.ofType(gmsh(t, FULL[0], [world], FULL[1], before), *GMSH)
        t.check(len(made) == 4, f"{len(made)} tessellations, not 4")
        checkSeveral(t, doc, parts)

    doc, world, parts = severalParts(t)
    group = doc.addObject("App::DocumentObjectGroup", "Some")
    group.addObjects([doc.addObject("Part::Box", f"Box{i}")
                      for i in range(2)])
    doc.recompute()
    before = t.names(doc)
    made = t.ofType(gmsh(t, FULL[0], [group], FULL[1], before), *GMSH)
    t.check(len(made) == 2, f"{len(made)} tessellations, not 2")


@case("TessellateGmshCommand", "one of several fails")
def _(t):
    """The others are done, and it says which was not."""
    needGmsh()
    doc, world, parts = severalParts(t)
    empty = t.part(world, "Hollow", Part.Shape())
    bad = t.part(world, "Bad", Part.makeBox(5, 5, 5))
    before = t.names(doc)
    from freecad.gdml import GmshUtils
    mesh = GmshUtils._meshCluster

    def refuse(shapes, *args):
        if any(abs(s.Volume - bad.Shape.Volume) < 1e-6 for s in shapes):
            raise Exception("Gmsh says no")
        return mesh(shapes, *args)

    said = []

    def read():
        d = modalDialog()
        if d is not None:
            said.append(d.text())
            d.close()

    t.run(FULL[0], [empty, parts[0], bad, parts[1], parts[2]], quiet=False)
    w = t.panel(FULL[1])
    timer = QtCore.QTimer()
    timer.timeout.connect(read)
    timer.start(50)
    GmshUtils._meshCluster = refuse
    try:
        t.press(w.buttonMesh, quiet=False)
    finally:
        GmshUtils._meshCluster = mesh
        timer.stop()
    t.closePanel()
    t.check(len(said) == 1 and "Bad: Gmsh says no" in said[0]
            and "Frame" not in said[0], f"it says: {said}")
    t.check(len(t.ofType(t.new(doc, before), *GMSH)) == 3, "three are made")
    t.check(getattr(bad, "exportFlag", True), "Bad is still exported")


def stepModel(t, opened=False):
    """A STEP file with an assembly in an assembly, each holding several
    solids, imported in a volume of the world, or opened as a document of its
    own.  Returns the document, its outer volume and the solids."""
    import Import
    doc = FreeCAD.newDocument("Made")
    model = doc.addObject("App::Part", "Model")
    sub = model.newObject("App::Part", "Sub")
    turned = FreeCAD.Rotation(Vector(1, 2, 3), 40)
    sub.Placement = FreeCAD.Placement(Vector(0, 0, 60), turned)
    for holder, name, shape, x in (
            (model, "Plate", Part.makeBox(60, 40, 5), 0),
            (model, "Pin", Part.makeCylinder(3, 30), 80),
            (sub, "Cap", Part.makeCylinder(8, 6), 0),
            (sub, "Cube", Part.makeBox(9, 9, 9), 30)):
        o = holder.newObject("Part::Feature", name)
        o.Shape = shape
        o.Placement = FreeCAD.Placement(Vector(x, 2, 3), turned)
    doc.recompute()
    fd, path = tempfile.mkstemp(suffix=".step")
    os.close(fd)
    Import.export([model], path)
    FreeCAD.closeDocument(doc.Name)

    if opened:
        doc = FreeCAD.newDocument("Opened")
        holder = world = None
        before = set()
    else:
        doc, world = t.newDoc()
        holder = world.newObject("App::Part", "Holder")
        before = t.names(doc)
    Import.insert(path, doc.Name)
    os.remove(path)
    made = t.new(doc, before)
    for o in made:
        if not o.InList and o.TypeId == "App::Part":
            if opened:
                world = o
            else:
                holder.addObject(o)
    doc.recompute()
    solids = [o for o in made if o.TypeId == "Part::Feature"]
    t.need(len(solids) == 4, f"{len(solids)} solids imported, not 4")
    return doc, world, solids


def checkVolumes(t, doc, solids):
    """Each tessellation is in a volume of its own, next to the original,
    where the original is, and that volume can be a sensitive detector."""
    for p in solids:
        o = p.tessellated
        vol = [x for x in o.InList if x.TypeId == "App::Part"]
        t.need(len(vol) == 1, f"{o.Label} is in one volume: {vol}")
        vol = vol[0]
        t.check(vol.Group == [o], f"{vol.Label} holds only {o.Label}")
        t.check(vol.Label.replace("_", "-") == "LV-" + p.Label, vol.Label)
        t.check(vol in p.InList[0].Group, f"{vol.Label}: next to the original")
        box, want = FreeCAD.BoundBox(), t.globalShape(p).BoundBox
        for v in o.Proxy.vertex:
            box.add(vol.getGlobalPlacement().multVec(FreeCAD.Vector(v)))
        for a in ("XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax"):
            t.check(abs(getattr(box, a) - getattr(want, a)) < 0.3,
                    f"{o.Label}: {a} {getattr(box, a)}, {getattr(want, a)}")
        if not hasattr(vol, "SensDet"):
            def fill(d):
                d.auxvalue.setText("Det" + p.Label)
                d.buttonSet.click()
            t.run("SetSensDetCommand", [vol], [fill])
    root = t.export(doc)
    out = root.find("structure")
    tags = {x.get("name"): x.tag for x in root.find("solids")}
    for p in solids:
        vol = holder(p.tessellated)
        v = [x for x in out.findall("volume") if x.get("name") == vol.Label]
        t.need(len(v) == 1, f"{vol.Label} is exported once")
        t.check([a.get("auxvalue") for a in v[0].findall("auxiliary")
                 if a.get("auxtype") == "SensDet"]
                == ["Det" + p.Label], f"{vol.Label}: sensitive detector")
        t.check(tags[v[0].find("solidref").get("ref")] == "tessellated",
                f"{vol.Label}: its solid is the tessellation")
    t.check(len(out.findall("volume")) == len(solids) + 1,
            "and no other volume but the world")


def holder(obj):
    return next(x for x in obj.InList if x.TypeId == "App::Part")


@case("TessellateGmshCommand", "a STEP file: a volume for each (issue 185)")
def _(t):
    doc, world, solids = stepModel(t)
    gmsh(t, FULL[0], solids, FULL[1], t.names(doc))
    checkVolumes(t, doc, solids)
    # again, one of them and all: nothing is added
    before = t.names(doc)
    gmsh(t, FULL[0], [solids[0]], FULL[1], before, accuracy=0.02)
    gmsh(t, FULL[0], [world], FULL[1], before)
    t.check(not t.new(doc, before), "meshed again, nothing is added")
    checkVolumes(t, doc, solids)


def drawn(tess):
    """Where a Gmsh tessellation is drawn in the 3D view: a box for each time
    it is, none if it is not shown."""
    from pivy import coin
    shown = tess.ViewObject.Proxy
    search = coin.SoSearchAction()
    search.setNode(shown._face_set)
    search.setInterest(coin.SoSearchAction.ALL)
    search.setSearchingAll(False)       # only what is switched on
    search.apply(FreeCADGui.getDocument(tess.Document.Name).ActiveView
                 .getSceneGraph())
    boxes = []
    for path in search.getPaths():
        where = coin.SoGetMatrixAction(coin.SbViewportRegion(800, 600))
        where.apply(path)
        box = FreeCAD.BoundBox()
        for i in range(shown._coords.point.getNum()):
            box.add(Vector(*where.getMatrix().multVecMatrix(
                shown._coords.point[i]).getValue()))
        boxes.append(box)
    return boxes


def checkDrawn(t, tess, want, what):
    boxes = drawn(tess)
    t.check(boxes, f"{what}: {tess.Label} is drawn")
    for box in boxes:
        off = max(abs(getattr(box, k) - getattr(want, k)) for k in
                  ("XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax"))
        t.check(off < 0.2, f"{what}: {tess.Label} is drawn {off:.1f} mm from "
                           "where the original is")


@case("TessellateGmshCommand", "drawn where the original is (issue 185)")
def _(t):
    """In the 3D view, where each was drawn as if it were at the origin."""
    doc, world = t.newDoc()
    parts = world.newObject("App::Part", "Fasteners")
    screws = []
    for i, place in enumerate((
            Placement(Vector(0, -19, 41.3), Rotation(Vector(0, 1, 0), -90)),
            Placement(Vector(-9.5, 20, 21.1), Rotation(Vector(0, 0, 1), -90)),
            PLACED)):
        o = parts.newObject("Part::Feature", f"Screw{i}")
        o.Shape = Part.makeCylinder(3, 12)
        o.Placement = place
        screws.append(o)
    doc.recompute()
    want = [t.globalShape(o).BoundBox for o in screws]
    gmsh(t, FULL[0], screws, FULL[1], t.names(doc), accuracy=0.05)
    pump()
    for o, box in zip(screws, want):
        checkDrawn(t, o.tessellated, box, "tessellated")

    first, second, third = (o.tessellated for o in screws)
    for mode in ("Shaded", "Wireframe", "Points", "Flat Lines"):
        first.ViewObject.DisplayMode = mode
        pump()
        t.check(bool(drawn(first)) == (mode != "Points"), f"{mode}: facets")
    first.ViewObject.Visibility = False
    holder(second).ViewObject.Visibility = False
    pump()
    t.check(not drawn(first), "a hidden tessellation is not drawn")
    t.check(not drawn(second), "one in a hidden volume is not drawn")
    first.ViewObject.Visibility = True
    holder(second).ViewObject.Visibility = True

    path = os.path.join(tempfile.mkdtemp(), "drawn.FCStd")
    doc.saveAs(path)
    names = [o.tessellated.Name for o in screws]
    FreeCAD.closeDocument(doc.Name)
    doc = FreeCAD.openDocument(path)
    pump()
    for name, box in zip(names, want):
        checkDrawn(t, doc.getObject(name), box, "opened again")

    move = Placement(Vector(50, 10, 0), Rotation(Vector(1, 0, 0), 30))
    doc.getObject("Fasteners").Placement = move
    doc.recompute()
    pump()
    for o in (x for x in doc.Objects if x.Name.startswith("Screw")):
        checkDrawn(t, o.tessellated, t.globalShape(o).BoundBox, "moved")


@case("TessellateGmshCommand", "Screws.FCStd: each moved and turned (issue 185)")
def _(t):
    """Six screws in one volume, as from a STEP file."""
    path = os.path.join(os.environ["AT_TC"], "FC_test_files",
                        "Screws.FCStd")
    doc = FreeCAD.openDocument(path)
    pump()
    screws = [o for o in doc.Objects if o.TypeId == "Part::Feature"]
    t.need(len(screws) == 6, f"{len(screws)} screws")
    # BoundBox is up to 0.3 mm too large for these shapes
    want = [t.globalShape(o).optimalBoundingBox() for o in screws]
    gmsh(t, FULL[0], screws, FULL[1], t.names(doc), accuracy=0.1)
    pump()
    for o, box in zip(screws, want):
        vol = holder(o.tessellated)
        t.check(vol.Label.replace("_", "-") == "LV-" + o.Label, vol.Label)
        checkDrawn(t, o.tessellated, box, "tessellated")
        place = holder(vol).getGlobalPlacement() * vol.Placement
        points = [place.multVec(v) for v in o.tessellated.Proxy.vertex]
        off = max(abs(v - w) for v, w in (
            (min(p.x for p in points), box.XMin),
            (max(p.x for p in points), box.XMax),
            (min(p.y for p in points), box.YMin),
            (max(p.y for p in points), box.YMax),
            (min(p.z for p in points), box.ZMin),
            (max(p.z for p in points), box.ZMax)))
        t.check(off < 0.2, f"{o.Label} is {off:.1f} mm from its place")


@case("TessellateGmshCommand", "a STEP file tessellated by 2.2.23")
def _(t):
    """It had the tessellations next to the originals, without a volume."""
    doc, world, solids = stepModel(t)
    gmsh(t, FULL[0], solids, FULL[1], t.names(doc))
    for p in solids:
        o, vol = p.tessellated, holder(p.tessellated)
        p.InList[0].addObject(o)
        doc.removeObject(vol.Name)
    gmsh(t, FULL[0], solids, FULL[1], t.names(doc))
    checkVolumes(t, doc, solids)


@case("TessellateGmshCommand", "a solid that is in no volume")
def _(t):
    doc = FreeCAD.newDocument("Loose")
    o = doc.addObject("Part::Box", "Loose")
    o.Placement = PLACED
    doc.recompute()
    gmsh(t, FULL[0], o, FULL[1], t.names(doc))
    vol = holder(o.tessellated)
    t.check(vol.Label.replace("_", "-") == "LV-Loose", vol.Label)
    world = [x for x in doc.RootObjects if x.TypeId == "App::Part"]
    t.check(len(world) == 1 and vol in world[0].Group,
            "it is in the world, which the document did not have")
    t.check(vol.Placement.isSame(PLACED, 1e-9), f"{vol.Placement}")


@case("TessellateGmshCommand", "small round parts, with the default lengths")
def _(t):
    """In a document with no world volume, as from a STEP file."""
    doc, world = t.newDoc()
    doc = FreeCAD.newDocument("Step")
    pins = []
    for i, (r, h) in enumerate(((0.1, 0.5), (1.5, 8), (3, 30), (20, 300))):
        volume = doc.addObject("App::Part", f"Vol{i}")
        p = volume.newObject("Part::Feature", f"Pin{i}")
        p.Shape = Part.makeCylinder(r, h)
        pins.append(p)
    doc.recompute()
    made = gmsh(t, FULL[0], [p.InList[0] for p in pins], FULL[1],
                t.names(doc))
    t.need(len(t.ofType(made, *GMSH)) == 4, "all four are meshed")
    for p in pins:
        o = p.tessellated
        t.near(t.meshOf(o).Volume, p.Shape.Volume, f"{p.Label}: volume", 0.05)
        t.check(len(o.Proxy.facets) < 15000, f"{len(o.Proxy.facets)} facets")


@case("TessellateGmshCommand", "meshed together, each keeps its material")
def _(t):
    """The option is off at first.  With it, parts that touch are still
    separate volumes, each with its own material."""
    import Import
    doc, world = t.newDoc()
    before = t.names(doc)
    Import.insert(os.path.join(STEP_FILES, "rods_in_block.step"), doc.Name)
    doc.recompute()
    solids = [o for o in t.new(doc, before) if o.TypeId == "Part::Feature"]
    t.run(FULL[0], solids)
    w = t.panel(FULL[1])
    t.check(not w.together.isChecked(), "the option is off")
    t.press(w.buttonMesh)
    t.closePanel()
    want = {}
    for p, m in zip(solids, ("G4_Cu", "G4_Pb", "G4_Fe", "G4_Si", "G4_Al")):
        p.tessellated.material = m
        want[holder(p.tessellated).Label] = m
    gmsh(t, FULL[0], solids, FULL[1], before, together=True)
    got = {v.get("name"): v.find("materialref").get("ref")
           for v in t.export(doc).find("structure").findall("volume")
           if v.get("name") in want}
    t.check(got == want, f"exported: {got}, should be {want}")


@case("TessellateGmshCommand", "parts that touch, meshed together or not")
def _(t):
    """Rods that fit their holes: with the option, Gmsh gets them all at once
    and the facets where they touch are the same.  Without it, one by one;
    the facets can then still be the same, by chance."""
    import Import
    from freecad.gdml import GmshUtils
    mesh, given = GmshUtils._meshCluster, []

    def count(shapes, *args):
        given.append(len(shapes))
        return mesh(shapes, *args)
    for together in (True, False):
        doc, world = t.newDoc()
        before = t.names(doc)
        Import.insert(os.path.join(STEP_FILES, "rods_in_block.step"), doc.Name)
        doc.recompute()
        solids = [o for o in t.new(doc, before) if o.TypeId == "Part::Feature"]
        del given[:]
        GmshUtils._meshCluster = count
        try:
            gmsh(t, FULL[0], solids, FULL[1], before, together=together)
        finally:
            GmshUtils._meshCluster = mesh
        t.check(given == ([5] if together else [1] * 5),
                f"together={together}: Gmsh was given {given} at a time")

        def facets(p):
            o = p.tessellated
            place = holder(o).getGlobalPlacement()
            at = [tuple(round(x, 5) + 0.0 for x in
                        place.multVec(FreeCAD.Vector(v)))
                  for v in o.Proxy.vertex]
            return {frozenset(at[i] for i in f) for f in o.Proxy.facets}

        shared = []
        block = facets(next(p for p in solids if p.Label == "Block"))
        for p in solids:
            m = t.meshOf(p.tessellated)
            t.check(m.isSolid() and not m.hasNonUniformOrientedFacets(),
                    f"{p.Label}: closed, all facets look outward")
            if p.Label == "Block":
                continue
            # of a rod, the round face touches: all but the two ends
            mine = facets(p)
            side = {f for f in mine if len({z for _x, _y, z in f}) > 1}
            same = len(side & block)
            shared.append(same == len(side))
        t.check(all(shared) or not together,
                f"meshed together, all facets are the same: {shared}")


@case("TessellateGmshCommand", "Quadrangular")
def _(t):
    doc, world = t.newDoc()
    p = t.part(world, "Arm_150", bracket())
    made = gmsh(t, "TessellateGmshCommand", p, "AddTessellateWidget",
                t.names(doc), meshType="Quadrangular", maxLen=5,
                accuracy=0.5)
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
                      t.names(doc), maxLen=3),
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
                      accuracy=0.5), *GMSH)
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


def tetrahedra(t, doc, source, **values):
    """Open the panel for source, set its fields and press Mesh."""
    needGmsh()
    t.run("TetrahedronCommand", [source])
    w = t.panel("AddTetrahedronWidget")
    for k, v in values.items():
        getattr(w, k).setValue(v)
    t.press(w.buttonMesh)
    t.closePanel()
    o = t.ofType(source.InList[0].Group, "GDMLTetrahedron")
    t.need(len(o) == 1, f"one GDMLTetrahedron in the volume, not {len(o)}")
    t.check(len(o[0].Proxy.Tetra) > 0, "it has tetrahedra")
    t.check(o[0].tetra == len(o[0].Proxy.Tetra), "the property is up to date")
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


@case("TetrahedronCommand", "a reasonable number by default")
def _(t):
    """Some hundreds for a plain solid, not many thousands because of small
    holes, and the volume not far off."""
    plate = Part.makeBox(100, 60, 5)
    for i in range(5):
        for j in range(3):
            plate = plate.cut(Part.makeCylinder(
                2, 5, Vector(10 + 20 * i, 10 + 20 * j, 0)))
    for name, shape, least, most, rel in (
            ("Block", Part.makeBox(30, 20, 10), 50, 500, 1e-6),
            ("Tiny", Part.makeBox(0.1, 0.1, 0.1), 50, 1000, 1e-6),
            ("Large", Part.makeBox(5000, 3000, 2000), 50, 500, 1e-6),
            ("Rod", Part.makeCylinder(5, 40), 100, 1500, 0.05),
            ("Plate", plate, 500, 5000, 0.01)):
        doc, world = t.newDoc()
        p = t.part(world, name, shape)
        o = tetrahedra(t, doc, p)
        t.check(least <= o.tetra <= most,
                f"{name}: {o.tetra} tetrahedra, not {least} to {most}")
        from freecad.gdml.GDMLMeshSize import tetraVolume as volume
        t.near(volume(o.Proxy.Tetra), shape.Volume, f"{name}: volume", rel)


@case("TetrahedronCommand", "meshed again with another size")
def _(t):
    """In place, from the solid or from its tetrahedra."""
    doc, world = t.newDoc()
    b = gd().makeBox(30, 20, 10, material="G4_Cu", position=(5, 6, 7))
    few = tetrahedra(t, doc, b, size=100)
    t.check(few.tetra < 50, f"{few.tetra} tetrahedra with a large size")
    checkTetra(t, doc, few.tetra, 6000, "G4_Cu")
    n = few.tetra
    more = tetrahedra(t, doc, b, size=5)
    t.check(more == few and more.tetra > n, f"{more.tetra} with a small one")
    checkTetra(t, doc, more.tetra, 6000, "G4_Cu")
    t.run("TetrahedronCommand", [more])
    w = t.panel("AddTetrahedronWidget")
    t.check(w.size.value() == 5, f"the panel shows {w.size.value()}, not 5")
    t.check(f"{more.tetra} tetrahedra" in w.info.text(), w.info.text())
    t.closePanel()
    tetrahedra(t, doc, more, size=100)
    checkTetra(t, doc, n, 6000, "G4_Cu")


@case("TetrahedronCommand", "segments round a circle")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    volume = b.Shape.Volume
    from freecad.gdml.GDMLMeshSize import tetraVolume as total
    off = [1 - total(tetrahedra(t, doc, b, size=20, segments=n).Proxy.Tetra) / volume
           for n in (6, 12, 24)]
    t.check(off[0] > off[1] > off[2] > 0 and off[2] < 0.02,
            f"volume missing: {[round(x, 4) for x in off]}")


@case("TetrahedronCommand", "very many: it asks first")
def _(t):
    needGmsh()
    doc, world = t.newDoc()
    b = gd().makeBox(30, 20, 10, material="G4_Cu")
    before = t.names(doc)
    t.run("TetrahedronCommand", [b])
    w = t.panel("AddTetrahedronWidget")
    w.size.setValue(1)
    said = []

    def no():
        d = modalDialog()
        if d is not None:
            said.append(d.text())
            d.button(QtWidgets.QMessageBox.No).click()

    timer = QtCore.QTimer()
    timer.timeout.connect(no)
    timer.start(50)
    try:
        t.press(w.buttonMesh)
    finally:
        timer.stop()
    t.closePanel()
    t.check(len(said) == 1 and "anyway?" in said[0], f"it asks: {said}")
    t.check(not t.new(doc, before), "with No, nothing is made")
    t.check(getattr(b, "exportFlag", True), "the solid is still exported")


@case("TetrahedronCommand", "from before 2.2.23, meshed again")
def _(t):
    """They have no link to the solid they were made from."""
    doc, world = t.newDoc()
    p = t.part(world, "Block", Part.makeBox(30, 20, 10), PLACED)
    o = tetrahedra(t, doc, p)
    for name in ("meshSize", "meshSegments"):
        o.removeProperty(name)
    p.removeProperty("tetrahedra")
    for source in (o, p):
        t.check(tetrahedra(t, doc, source, size=100) == o, "the same object")
        t.check(p.tetrahedra == o, "it is linked now")
        checkTetra(t, doc, o.tetra, 6000, o.material)
        p.removeProperty("tetrahedra")


@case("TetrahedronCommand", "after Gmsh Tessellate, and before")
def _(t):
    """Only what was made last is exported."""
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    full = ("TessellateGmshCommand", b, "AddTessellateWidget")
    for _i in range(2):
        gmsh(t, *full, t.names(doc))
        tags = {s.tag for s in t.export(doc).find("solids")}
        t.check(tags == {"box", "tessellated"}, f"tessellated: {tags}")
        o = tetrahedra(t, doc, b)
        tags = {s.tag for s in t.export(doc).find("solids")}
        t.check(tags == {"box", "tet"}, f"tetrahedra: {tags}")
        t.check(o.ViewObject.Visibility and not b.ViewObject.Visibility
                and not b.tessellated.ViewObject.Visibility,
                "only the tetrahedra are shown")


def severalTetra(t, doc, select, parts, **values):
    """Mesh select; parts are the solids that have to be cut up."""
    needGmsh()
    t.run("TetrahedronCommand", select)
    w = t.panel("AddTetrahedronWidget")
    for k, v in values.items():
        x = getattr(w, k)
        t.check(x.isEnabled(), f"{k} can be set")
        (x.setChecked if k == "ownSize" else x.setValue)(v)
    t.press(w.buttonMesh)
    text = w.info.text()
    t.closePanel()
    made = t.ofType(doc.Objects, "GDMLTetrahedron")
    t.need(len(made) == len(parts), f"{len(made)} made, not {len(parts)}")
    total = sum(o.tetra for o in made)
    t.check(f"{total} tetrahedra in {len(parts)} objects" in text, text)
    out = t.export(doc)
    t.check(len([s for s in out.find("solids") if s.tag == "tet"]) == total,
            "all are exported")
    from freecad.gdml.GDMLMeshSize import tetraVolume
    for p in parts:
        o = p.tetrahedra
        vol = holder(o)
        t.check(vol == p.InList[0] or vol in p.InList[0].Group,
                f"{o.Label}: in the volume of {p.Label} or next to it")
        t.near(tetraVolume(o.Proxy.Tetra), p.Shape.Volume,
               f"{o.Label}: volume", 0.06)
        t.check(p.exportFlag is False, f"{p.Label} is not exported")
        t.check(not p.ViewObject.Visibility and o.ViewObject.Visibility,
                f"{o.Label} is shown in place of the original")
    return out


@case("TetrahedronCommand", "several objects, a volume or a group")
def _(t):
    doc, world, parts = severalParts(t)
    severalTetra(t, doc, parts, parts)
    sizes = [p.tetrahedra.meshSize.Value for p in parts]
    t.check(len(set(sizes)) == 3, f"each its own size: {sizes}")
    t.check(parts[-1].tetrahedra.material == "G4_Cu", "keeps its material")
    first = [p.tetrahedra.tetra for p in parts]
    # again: the volume, then originals and tetrahedra with one size
    severalTetra(t, doc, [world], parts)
    t.check([p.tetrahedra.tetra for p in parts] == first, "the same again")
    severalTetra(t, doc, [parts[0], parts[0].tetrahedra,
                          parts[1].tetrahedra, parts[2]], parts,
                 ownSize=False, size=6)
    for p, n in zip(parts, first):
        o = p.tetrahedra
        t.check(o.meshSize.Value == 6 and o.tetra != n,
                f"{o.Label}: {n} tetrahedra, then {o.tetra}")
    # and all of them by Gmsh Tessellate
    gmsh(t, FULL[0], [parts[0].tetrahedra, parts[1], parts[2]], FULL[1],
         t.names(doc))
    checkSeveral(t, doc, parts)
    tags = {s.tag for s in t.export(doc).find("solids")}
    t.check(tags == {"box", "tessellated"}, f"no tetrahedra left: {tags}")


def checkPoints(t, root, what):
    """No point is written twice, and there is none that is not used."""
    at = {p.get("name"): tuple(p.get(c) for c in "xyz")
          for p in root.find("define").iter("position")}
    used = {}
    for solid in root.find("solids"):
        if solid.tag == "tet":      # those of one object share their points
            key = solid.get("name").rpartition("_")[0]
        elif solid.tag == "tessellated":
            key = solid.get("name")
        else:
            continue
        for x in solid.iter():
            used.setdefault(key, set()).update(
                x.get(f"vertex{n}") for n in range(1, 5)
                if x.get(f"vertex{n}"))
    t.need(used, f"{what}: has meshes")
    for key, names in used.items():
        t.check(len({at[n] for n in names}) == len(names),
                f"{what}: {key} has {len(names)} points, of which "
                f"{len({at[n] for n in names})} are different")
    total = sum(len(names) for names in used.values())
    meshed = [n for n in at if any(n.startswith(k) for k in used)]
    t.check(len(meshed) == total, f"{what}: {len(meshed)} points written, "
                                  f"{total} used")


@case("TetrahedronCommand", "a STEP file: a volume for each")
def _(t):
    """As with Gmsh Tessellate: next to the original, where that is, and it
    can be a sensitive detector."""
    doc, world, solids = stepModel(t)
    severalTetra(t, doc, solids, solids)
    before = t.names(doc)
    severalTetra(t, doc, [world], solids)
    t.check(not t.new(doc, before), "meshed again, nothing is added")
    from freecad.gdml.GDMLMeshSize import tetraVolume as total
    for p in solids:
        o = p.tetrahedra
        vol = holder(o)
        t.check(vol.Group == [o], f"{vol.Label} holds only {o.Label}")
        t.check(vol.Label.replace("_", "-") == "LV-" + p.Label, vol.Label)
        t.check(vol in p.InList[0].Group, f"{vol.Label}: next to the original")
        box = FreeCAD.BoundBox()
        for corners in o.Proxy.Tetra:
            for v in corners:
                box.add(vol.getGlobalPlacement().multVec(v))
        want = t.globalShape(p).optimalBoundingBox()
        for a in ("XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax"):
            t.check(abs(getattr(box, a) - getattr(want, a)) < 0.3,
                    f"{o.Label}: {a} {getattr(box, a)}, {getattr(want, a)}")
        t.near(total(o.Proxy.Tetra), p.Shape.Volume, o.Label, 0.06)

        def fill(d):
            d.auxvalue.setText("Det" + p.Label)
            d.buttonSet.click()
        t.run("SetSensDetCommand", [vol], [fill])
    root = t.export(doc)
    checkPoints(t, root, "tetrahedra")
    names = [a.get("auxvalue") for a in root.iter("auxiliary")
             if a.get("auxtype") == "SensDet"]
    for p in solids:
        t.check(names.count("Det" + p.Label) == p.tetrahedra.tetra,
                f"{p.Label}: each tetrahedron is a sensitive detector")
    assemblies = {x.get("name") for x in root.iter("assembly")}
    t.check({holder(p.tetrahedra).Label for p in solids} <= assemblies,
            f"each volume is exported: {assemblies}")


@case("TetrahedronCommand", "a STEP file: with Gmsh Tessellate, one volume")
def _(t):
    """Both meshes of a solid are in the same volume, whichever is first."""
    doc, world, solids = stepModel(t)
    first, second = solids[:2], solids[2:]
    gmsh(t, FULL[0], first, FULL[1], t.names(doc))
    severalTetra(t, doc, second, second)
    vols = [holder(p.tessellated) for p in first] + [
        holder(p.tetrahedra) for p in second]
    before = t.names(doc)
    gmsh(t, FULL[0], second, FULL[1], before)
    t.run("TetrahedronCommand", first)
    t.press(t.panel("AddTetrahedronWidget").buttonMesh)
    t.closePanel()
    new = [o.Label for o in t.new(doc, before) if o.TypeId == "App::Part"]
    t.check(not new, f"no more volumes are made: {new}")
    for p, vol in zip(first + second, vols):
        t.check(holder(p.tessellated) == vol == holder(p.tetrahedra),
                f"{p.Label}: both are in {vol.Label}")
    root = t.export(doc)
    checkPoints(t, root, "both")
    tags = [s.tag for s in root.find("solids")]
    t.check(tags.count("tessellated") == len(second)
            and tags.count("tet") == sum(p.tetrahedra.tetra for p in first),
            "only what was made last is exported")


@case("TetrahedronCommand", "a STEP file cut up by 2.2.27")
def _(t):
    """Those had no volume of their own.  Meshing again gives them one."""
    doc, world, solids = stepModel(t)
    severalTetra(t, doc, solids, solids)
    for p in solids:
        o = p.tetrahedra
        vol = holder(o)
        o.Proxy.setTetra(o, [[vol.Placement.multVec(v) for v in corners]
                             for corners in o.Proxy.Tetra])
        p.InList[0].addObject(o)
        doc.removeObject(vol.Name)
    doc.recompute()
    severalTetra(t, doc, solids, solids)
    for p in solids:
        vol = holder(p.tetrahedra)
        t.check(vol != p.InList[0] and vol.Group == [p.tetrahedra],
                f"{p.Label}: in {vol.Label}")
        box = FreeCAD.BoundBox()
        for corners in p.tetrahedra.Proxy.Tetra:
            for v in corners:
                box.add(vol.getGlobalPlacement().multVec(v))
        want = t.globalShape(p).optimalBoundingBox()
        t.check((box.Center - want.Center).Length < 0.3,
                f"{p.Label}: {box.Center}, not {want.Center}")


@case("TessellateGmshCommand", "each point is exported once")
def _(t):
    """It was written again for every facet."""
    doc, world = t.newDoc()
    p = t.part(world, "Frame", bracket(), PLACED)
    tube = gd().makeTube(5, 10, 20, material="G4_Cu")
    gmsh(t, FULL[0], [p, tube], FULL[1], t.names(doc))
    root = t.export(doc)
    checkPoints(t, root, "Gmsh")
    facets = len(list(root.iter("triangular")))
    points = len(list(root.find("define").iter("position")))
    # a closed surface of triangles: about half as many points as facets
    t.check(points < 0.6 * facets, f"{points} points for {facets} facets")


@case("TetrahedronCommand", "one of several fails")
def _(t):
    needGmsh()
    doc, world, parts = severalParts(t)
    bad = t.part(world, "Bad", Part.makeBox(5, 5, 5))
    from freecad.gdml import GmshUtils
    mesh = GmshUtils.meshTetrahedra

    def refuse(obj, *args):
        if obj == bad:
            raise Exception("Gmsh says no")
        return mesh(obj, *args)

    said = []

    def read():
        d = modalDialog()
        if d is not None:
            said.append(d.text())
            d.close()

    t.run("TetrahedronCommand", [parts[0], bad, parts[1], parts[2]])
    w = t.panel("AddTetrahedronWidget")
    timer = QtCore.QTimer()
    timer.timeout.connect(read)
    timer.start(50)
    GmshUtils.meshTetrahedra = refuse
    try:
        t.press(w.buttonMesh, quiet=False)
    finally:
        GmshUtils.meshTetrahedra = mesh
        timer.stop()
    t.closePanel()
    t.check(len(said) == 1 and "Bad: Gmsh says no" in said[0], f"{said}")
    t.check(len(t.ofType(doc.Objects, "GDMLTetrahedron")) == 3, "three made")
    t.check(getattr(bad, "exportFlag", True), "Bad is still exported")


@case("TetrahedronCommand", "what it cannot do")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(30, 20, 10, material="G4_Cu")
    p = t.part(world, "Face", Part.makePlane(10, 10))
    said = []
    hear = [lambda w: said.append(w.text())]
    t.run("TetrahedronCommand", [p], hear, quiet=False)
    t.check("Select a solid" in said[-1], f"it says: {said[-1]}")
    t.check(not FreeCADGui.Control.activeDialog(), "no panel is open")
    o = tetrahedra(t, doc, b)
    doc.removeObject(o.Name)
    t.export(doc, warnings=True)
    with open(t.gdml + ".log", encoding="utf-8") as f:
        t.check("tessellation that replaced it is gone" in f.read(),
                "the export warns when the tetrahedra are deleted")
    o = tetrahedra(t, doc, b)
    doc.removeObject(b.Name)
    t.run("TetrahedronCommand", [o], hear, quiet=False)
    t.check("cannot be meshed again" in said[-1], f"it says: {said[-1]}")


# -------------------------------------------------------------- reset world
def worldSize(t, world):
    box = world.Group[0]
    t.need(getattr(box.Proxy, "Type", "") == "GDMLBox",
           f"the first thing in {world.Label} is {box.Label}, not its box")
    return [box.x, box.y, box.z]


def checkSize3(t, got, want, what, rel=1e-3):
    for name, g, w in zip("xyz", got, want):
        t.check(abs(g - w) < rel * w, f"{what}: {name} is {g}, not {w}")


@case("ResetWorldCommand", "larger and smaller")
def _(t):
    """1.3 times what is needed for a box round the origin, each time."""
    doc, world = t.newDoc()
    a = gd().makeBox(20, 40, 60, material="G4_Al", position=(100, 0, 0))
    vol = a.InList[0]
    want = [1.3 * x for x in (220, 40, 60)]
    for _i in range(2):
        t.run("ResetWorldCommand")
        checkSize3(t, worldSize(t, world), want, "a box")
    vol.Placement = FreeCAD.Placement(
        Vector(0, 0, 50), FreeCAD.Rotation(Vector(0, 0, 1), 90))
    doc.recompute()
    t.run("ResetWorldCommand")
    checkSize3(t, worldSize(t, world), [1.3 * x for x in (40, 20, 160)],
               "turned")
    world.Group[0].lunit = "cm"
    link = world.newObject("App::Link", "Again")
    link.LinkedObject = vol
    link.Placement = FreeCAD.Placement(Vector(0, 300, 0), FreeCAD.Rotation())
    doc.recompute()
    t.run("ResetWorldCommand")
    checkSize3(t, worldSize(t, world), [0.13 * x for x in (40, 640, 160)],
               "in cm, with a link")


@case("ResetWorldCommand", "a tessellation, opened again")
def _(t):
    """The Shape of one by Gmsh is empty then."""
    doc, world = t.newDoc()
    b = gd().makeBox(20, 40, 60, material="G4_Al", position=(100, 0, 0))
    gmsh(t, FULL[0], b, FULL[1], t.names(doc))
    t.export(doc)
    path = os.path.splitext(t.gdml)[0] + ".FCStd"
    doc.saveAs(path)
    FreeCAD.closeDocument(doc.Name)
    doc = FreeCAD.openDocument(path)
    t.run("ResetWorldCommand")
    world = [o for o in doc.RootObjects if o.TypeId == "App::Part"][0]
    checkSize3(t, worldSize(t, world), [1.3 * x for x in (220, 40, 60)],
               "opened again")


@case("ResetWorldCommand", "a STEP file, opened and tessellated")
def _(t):
    """The outer volume is the world, not the one made first, and gets the
    box.  All solids are tessellated, the first too."""
    for command in ("TessellateGmshCommand", "TessellateCommand"):
        doc, world, solids = stepModel(t, opened=True)
        if command == "TessellateCommand":
            t.run(command, solids)
        else:
            gmsh(t, command, [world], FULL[1], t.names(doc))
            checkVolumes(t, doc, solids)
        size = worldSize(t, world)
        boxes = [o for o in doc.Objects if "WorldBox" in o.Name]
        t.check(len(boxes) == 1, f"{len(boxes)} world boxes")
        t.check([o for o in doc.RootObjects if o.TypeId == "App::Part"]
                == [world], "one volume is the outer one")
        for p in solids:
            t.check(p.exportFlag is False, f"{p.Label} is tessellated")
        t.run("ResetWorldCommand")
        checkSize3(t, worldSize(t, world), size,
                   "about the same as it was given", 0.02)
        total = FreeCAD.BoundBox()
        for p in solids:
            total.add(t.globalShape(p).BoundBox)
        for a, low, high in (("x", total.XMin, total.XMax),
                             ("y", total.YMin, total.YMax),
                             ("z", total.ZMin, total.ZMax)):
            half = getattr(world.Group[0], a) / 2
            t.check(-half < low and high < half, f"{a}: all is inside")


@case("ResetWorldCommand", "a STEP file tessellated before 2.2.25")
def _(t):
    """The world box had gone into an inner volume."""
    doc, world, solids = stepModel(t, opened=True)
    gmsh(t, FULL[0], [world], FULL[1], t.names(doc))
    size = worldSize(t, world)
    box = world.Group[0]
    inner = next(p.InList[0] for p in solids if p.InList[0] != world)
    world.removeObject(box)
    inner.addObject(box)
    box.x = box.y = box.z = 100
    t.run("ResetWorldCommand")
    t.check(box in world.Group and box not in inner.Group, "moved back")
    checkSize3(t, worldSize(t, world), size, "the right size", 0.02)
    checkVolumes(t, doc, solids)


@case("ResetWorldCommand", "what it cannot do")
def _(t):
    said = []
    hear = [lambda w: said.append(w.text())]
    FreeCAD.newDocument("Empty")
    t.run("ResetWorldCommand", (), hear, quiet=False)
    t.check("no volume" in said[-1], said[-1])
    doc, world = t.newDoc()
    t.run("ResetWorldCommand", (), hear, quiet=False)
    t.check("nothing in the world" in said[-1], said[-1])


STEP_FILES = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "STEP_files")


@case("ResetWorldCommand", "STEP files imported next to the world")
def _(t):
    """As File, Import does: what is made of them has to go in the world, or
    it is not exported, and Reset World found nothing."""
    import Import
    for name, number, volume in (
            ("calorimeter", 10, 750000), ("shielded_detector", 4, 1248358),
            ("rods_in_block", 5, 144000), ("overlaps", 4, 18000)):
        for command in ("TessellateGmshCommand", "TessellateCommand"):
            doc, world = t.newDoc()
            before = t.names(doc)
            Import.insert(os.path.join(STEP_FILES, name + ".step"), doc.Name)
            doc.recompute()
            solids = [o for o in t.new(doc, before)
                      if o.TypeId == "Part::Feature"]
            t.need(len(solids) == number, f"{name}: {len(solids)} solids")
            if command == "TessellateCommand":
                t.run(command, solids)
            else:
                gmsh(t, command, solids, FULL[1], before)
            what = f"{name}, {command}"
            t.check([o for o in doc.RootObjects if o.TypeId == "App::Part"]
                    == [world], f"{what}: all volumes are in the world")
            t.run("ResetWorldCommand")
            half = world.Group[0].x / 2
            high = max(t.globalShape(p).BoundBox.XMax for p in solids)
            t.check(high < half < 1.5 * high, f"{what}: world {2 * half}")
            root = t.export(doc)
            n = len(root.findall("solids/tessellated"))
            t.check(n == number, f"{what}: {n} exported, not {number}")
            from freecad.gdml.GDMLMeshSize import meshObjects, meshSize
            total = sum(meshSize(m)["volume"]
                        for m in meshObjects(doc.Objects))
            t.near(total, volume, f"{what}: volume", 0.015)


@case("ResetWorldCommand", "volumes and a part that are not in the world")
def _(t):
    """As made by 2.2.24 from a STEP file with one part."""
    doc, world = t.newDoc()
    part = doc.addObject("Part::Feature", "Alone")
    part.Shape = Part.makeBox(30, 40, 50)
    doc.recompute()
    said = []
    t.run("ResetWorldCommand", (), [lambda w: said.append(w.text())],
          quiet=False)
    t.check("Alone" in said[0], f"it says what to put in: {said}")
    gmsh(t, FULL[0], part, FULL[1], t.names(doc))
    vol = holder(part.tessellated)
    world.removeObject(vol)
    vol.Placement = FreeCAD.Placement(Vector(100, 0, 0), FreeCAD.Rotation())
    doc.recompute()
    t.run("ResetWorldCommand")
    t.check(vol in world.Group, "the volume is put in the world")
    checkSize3(t, worldSize(t, world), [1.3 * x for x in (260, 80, 100)],
               "and the world contains it")


# ---------------------------------------------------------- check overlaps
def overlaps(t, select=()):
    """The rows of the Check Overlaps table: [{heading: text}]."""
    rows = []

    def read(d):
        x = d.table
        heads = [x.horizontalHeaderItem(c).text()
                 for c in range(x.columnCount())]
        rows.extend(dict(zip(heads, (x.item(r, c).text()
                                     for c in range(x.columnCount()))))
                    for r in range(x.rowCount()))
        if rows:
            x.selectRow(0)
            t.check(len(FreeCADGui.Selection.getSelection()) == 2,
                    "a row that is clicked selects its two volumes")
    t.run("CheckOverlapsCommand", select, [read], quiet=False)
    return rows


def checkOverlap(t, rows, what, *want):
    """want: (the two volumes, problem, depth in mm, start of the cause)"""
    t.check(len(rows) == len(want), f"{what}: {len(rows)} found, not "
                                    f"{len(want)}: {rows}")
    for names, kind, depth, cause in want:
        r = [r for r in rows if {r["Volume"], r["With"]} == set(names)]
        if not t.check(len(r) == 1, f"{what}: {names} is found once"):
            continue
        r = r[0]
        t.check(r["Problem"] == kind, f"{what}: {names} {r['Problem']}")
        t.near(float(r["Depth (mm)"]), depth, f"{what}: {names} depth", 0.05)
        t.check(r["Cause"].startswith(cause), f"{what}: {r['Cause']}")


@case("CheckOverlapsCommand", "STEP files for Geant4, tessellated")
def _(t):
    """Geant4 finds the same, see STEP_files/README.md."""
    import Import
    wrong = [(("LV_Left", "LV_Right"), "overlap", 1, "in the model")]
    for name, number in (("calorimeter", 0), ("shielded_detector", 0),
                         ("rods_in_block", 0), ("overlaps", 2)):
        doc, world = t.newDoc()
        before = t.names(doc)
        Import.insert(os.path.join(STEP_FILES, name + ".step"), doc.Name)
        doc.recompute()
        solids = [o for o in t.new(doc, before) if o.TypeId == "Part::Feature"]
        gmsh(t, FULL[0], solids, FULL[1], before, together=True)
        t.run("ResetWorldCommand")
        rows = overlaps(t)
        t.check(len(rows) == number, f"{name}: {rows}")
        if name == "overlaps":
            twice = [r for r in rows if r["Cause"] == "the same part twice"]
            t.check(len(twice) == 1 and "Twice" in twice[0]["Volume"],
                    f"{name}: {twice}")
            checkOverlap(t, [r for r in rows if r not in twice], name, *wrong)
        if name == "rods_in_block":     # coarse, each by itself: they cut
            gmsh(t, FULL[0], solids, FULL[1], before, together=False,
                 accuracy=1)
            rows = overlaps(t)
            t.check(rows and all(r["Cause"] == "made by the facets"
                                 and "LV_Block" in (r["Volume"], r["With"])
                                 for r in rows), f"meshed alone: {rows}")
            gmsh(t, FULL[0], solids, FULL[1], before, together=True,
                 accuracy=1)
            t.check(not overlaps(t), "none when meshed together")


@case("CheckOverlapsCommand", "GDML solids, volumes in volumes, links")
def _(t):
    doc, world = t.newDoc()
    box = gd().makeBox
    outer = box(50, 50, 50, material="G4_Al").InList[0]
    inner = box(10, 10, 10, material="G4_Cu", parent=outer,
                position=(20, 0, 0)).InList[0]       # touches it from inside
    near = box(10, 50, 50, material="G4_Cu", position=(30, 0, 0)).InList[0]
    doc.recompute()
    t.check(not overlaps(t), "volumes that touch do not overlap")
    inner.Placement.Base.x = 22
    doc.recompute()
    checkOverlap(t, overlaps(t), "moved out",
                 ((inner.Label, outer.Label), "sticks out of", 2, ""))
    inner.Placement.Base.x = 0
    near.Placement = FreeCAD.Placement(
        Vector(29, 0, 0), FreeCAD.Rotation(Vector(1, 0, 0), 90))
    link = world.newObject("App::Link", "Again")
    link.LinkedObject = near
    link.Placement = FreeCAD.Placement(Vector(-28, 0, 0), FreeCAD.Rotation())
    doc.recompute()
    both = [((near.Label, outer.Label), "overlap", 1, "in the model"),
            ((f"{near.Label} (Again)", outer.Label), "overlap", 2,
             "in the model")]
    checkOverlap(t, overlaps(t), "moved in, and a link", *both)
    checkOverlap(t, overlaps(t, [outer, near]), "two selected", both[0])
    world.Group[0].x = 62
    doc.recompute()
    checkOverlap(t, [r for r in overlaps(t) if r["Problem"] != "overlap"],
                 "a small world",
                 ((near.Label, world.Label), "sticks out of", 3, ""),
                 ((f"{near.Label} (Again)", world.Label), "sticks out of", 2,
                  ""))


@case("CheckOverlapsCommand", "a boolean, and nothing to check")
def _(t):
    """The parts of a boolean are in the same place, which is right."""
    doc, world = t.newDoc()
    said = []
    t.run("CheckOverlapsCommand", (), [lambda w: said.append(w.text())])
    t.check("no volumes" in said[0], f"it says: {said}")
    gd().makeSubtraction(gd().makeBox(20, 20, 20, material="G4_Al"),
                         gd().makeBox(5, 5, 40, material="G4_Al"))
    gd().makeBox(5, 5, 5, material="G4_Cu")      # in the hole
    doc.recompute()
    t.check(not overlaps(t), "no overlaps")


# ---------------------------------------------------------------- mesh size
def meshSizes(t, select=()):
    """The rows of the Mesh Size table, {object: {heading: text}}."""
    rows = {}

    def read(d):
        x = d.table
        heads = [x.horizontalHeaderItem(c).text()
                 for c in range(x.columnCount())]
        for r in range(x.rowCount()):
            row = [x.item(r, c).text() for c in range(x.columnCount())]
            rows[row[0]] = dict(zip(heads, row))

    out = t.run("MeshSizeCommand", select, [read])
    for name in rows:
        t.check(any(f"Object {name}," in text for _k, text in out),
                f"{name} is in the Report View")
    return rows


def checkSize(t, row, what, **want):
    for k, v in want.items():
        k = {"Short": "Min edge (mm)", "Long": "Max edge (mm)",
             "Volume": "Volume (mm³)", "Change": "Volume change",
             "From": "Made from"}.get(k, k)
        t.check(row[k] == v, f"{what}: {k} is {row[k]}, should be {v}")


@case("MeshSizeCommand", "each kind of mesh")
def _(t):
    """A box of 30 x 40 x 10: 8 points and 12 triangles, whose longest edge
    is 50."""
    doc, world = t.newDoc()
    b = gd().makeBox(30, 40, 10, material="G4_Cu", position=(5, 6, 7))
    before = t.names(doc)
    t.run("TessellateCommand", [b])
    tess = t.ofType(t.new(doc, before), "GDMLTessellated")[0]
    m = doc.addObject("Mesh::Feature", "Plain")
    m.Mesh = t.meshOf(tess)
    doc.recompute()
    rows = meshSizes(t, [m, tess])
    t.need(set(rows) == {m.Label, tess.Label}, f"rows: {list(rows)}")
    checkSize(t, rows[m.Label], "mesh", Kind="Mesh", Elements="12",
              Points="8", Short="10", Long="50", Volume="12000")
    checkSize(t, rows[tess.Label], "tessellated", Kind="Facets", Points="8",
              Short="10", Volume="12000")

    made = t.ofType(gmsh(t, "TessellateGmshCommand", b, "AddTessellateWidget",
                         t.names(doc), maxLen=100),
                    *GMSH)[0]
    checkSize(t, meshSizes(t, [made])[made.Label], "Gmsh", Kind="Facets",
              Elements=str(made.numFacets), Points=str(made.numVertex),
              Volume="12000", Change="+0.00 %", From=b.Label)
    tet = tetrahedra(t, doc, b, size=100)
    checkSize(t, meshSizes(t, [tet])[tet.Label], "tetrahedra",
              Kind="Tetrahedra", Elements=str(tet.tetra), Volume="12000",
              Change="+0.00 %", From=b.Label)
    # the solid stands for what was made from it; its volume and nothing at
    # all for everything in them
    for select, want in (([b], {made, tet}),
                         ([b.InList[0]], {tess, made, tet}),
                         ([], {tess, made, tet, m})):
        rows = meshSizes(t, select)
        t.check(set(rows) == {o.Label for o in want}, f"rows: {list(rows)}")


@case("MeshSizeCommand", "opened again, and the volume that is missing")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeTube(0, 10, 20, material="G4_Cu")
    gmsh(t, "TessellateGmshCommand", b, "AddTessellateWidget", t.names(doc))
    tetrahedra(t, doc, b)
    first = meshSizes(t)
    t.need(len(first) == 2, f"rows: {list(first)}")
    for name, row in first.items():
        change = float(row["Volume change"].split()[0])
        t.check(-15 < change < -0.1, f"{name}: volume change {change} %")
    t.export(doc)
    path = os.path.splitext(t.gdml)[0] + ".FCStd"
    doc.saveAs(path)
    FreeCAD.closeDocument(doc.Name)
    FreeCAD.openDocument(path)
    t.check(meshSizes(t) == first, "the same after opening it again")


@case("MeshSizeCommand", "no mesh")
def _(t):
    doc, world = t.newDoc()
    b = gd().makeBox(10, 10, 10, material="G4_Al")
    for select, where in (([], "document"), ([b], "selection")):
        said = []
        t.run("MeshSizeCommand", select, [lambda w: said.append(w.text())])
        t.check(f"no mesh in the {where}" in " ".join(said), f"{said}")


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
