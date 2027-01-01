# -*- coding: utf-8 -*-
"""
Make the STEP files in this folder: small assemblies of the kind that is
simulated with Geant4, with known volumes.  Run with freecadcmd.

  calorimeter        layers of absorber and scintillator that touch: flat faces
  shielded_detector  a crystal in a can in a lead shield, with gaps of 0.5 mm
  rods_in_block      rods that fit their holes exactly: curved faces that touch
  overlaps           wrong on purpose: two blocks that overlap by 1 mm, and one
                     part that is there twice
"""
import os
import sys

import FreeCAD
import Import
import Part
from FreeCAD import Placement, Rotation, Vector

try:
    HERE = os.path.dirname(os.path.abspath(__file__))
except NameError:
    HERE = os.getcwd()
HERE = os.environ.get("STEP_OUT", HERE)


def cylinder(r, h, z=0, x=0, y=0):
    return Part.makeCylinder(r, h, Vector(x, y, z))


def write(name, parts, groups=()):
    """parts: [(label, shape, group or None)]"""
    doc = FreeCAD.newDocument(name)
    top = doc.addObject("App::Part", name)
    sub = {g: top.newObject("App::Part", g) for g in groups}
    for label, shape, group in parts:
        o = sub.get(group, top).newObject("Part::Feature", label)
        o.Shape = shape
    doc.recompute()
    Import.export([top], os.path.join(HERE, name + ".step"))
    FreeCAD.closeDocument(name)


layers = []
for i in range(5):
    lead = Part.makeBox(100, 100, 5)
    lead.Placement = Placement(Vector(0, 0, 15 * i), Rotation())
    tile = Part.makeBox(100, 100, 10)
    tile.Placement = Placement(Vector(0, 0, 15 * i + 5), Rotation())
    layers += [(f"Absorber{i + 1}", lead, "Absorbers"),
               (f"Scintillator{i + 1}", tile, "Scintillators")]
write("calorimeter", layers, ("Absorbers", "Scintillators"))

crystal = cylinder(25, 50)
can = cylinder(27.5, 53, -0.5).cut(cylinder(25.5, 51, -0.5))
window = cylinder(27.5, 1, -2)
shield = cylinder(60, 120, -40).cut(cylinder(28, 120, -10)).cut(
    cylinder(10, 40, -45))
write("shielded_detector",
      [("Crystal", crystal, "Detector"), ("Can", can, "Detector"),
       ("Window", window, "Detector"), ("Shield", shield, None)],
      ("Detector",))

block = Part.makeBox(60, 60, 40)
rods = []
for i in range(4):
    x, y = 15 + 30 * (i % 2), 15 + 30 * (i // 2)
    block = block.cut(cylinder(5, 40, 0, x, y))
    rods.append((f"Rod{i + 1}", cylinder(5, 40, 0, x, y), "Rods"))
write("rods_in_block", [("Block", block, None)] + rods, ("Rods",))

twice = Part.makeBox(10, 10, 10, Vector(50, 0, 0))
write("overlaps",
      [("Left", Part.makeBox(20, 20, 20), None),
       ("Right", Part.makeBox(20, 20, 20, Vector(19, 0, 0)), None),
       ("Twice", twice, None), ("TwiceAgain", twice.copy(), None)])
sys.stdout.flush()
