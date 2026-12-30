"""What the command tests in command_cases.py are written with.

A test runs a menu command as a user does: select objects, run the command,
fill in its dialog or task panel, press its button.  Then it checks the
result, and everything FreeCAD printed on the way counts too: a Python error
in a command only shows in the Report View, so it fails the test.

    @case("SetSensDetCommand", "a volume")
    def _(t):
        doc, world = t.newDoc()
        ...
        t.run("SetSensDetCommand", [part], dialogs=[fill])
        t.check(part.SensDet == "tracker", "SensDet is set")

Pure FreeCAD + standard library.
"""
import os
import re
import sys
import traceback
import xml.etree.ElementTree as ET

import FreeCAD
import FreeCADGui
from PySide import QtCore, QtWidgets

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from known_bugs import KNOWN                  # noqa: E402
from compare import duplicateNames            # noqa: E402
from compare_headless import danglingRefs     # noqa: E402

CONSOLE_LOG = os.environ.get("AT_CONSOLE_LOG", "")
OUT = os.environ.get("AT_OUT", "")

CASES = []


def case(command, what):
    def add(fn):
        key = f"{command}: {what}"
        CASES.append({"command": command, "what": what, "key": key,
                      "known": KNOWN.get(key), "fn": fn})
        return fn
    return add


# Greyed out in the menu; their code is still tested, as documents made with
# them have to open, mesh again and export.
DISABLED = {"TessGmshMinCommand": "TessGmshMinFeature",
            "TessGmshMinQuadCommand": "TessGmshMinQuadFeature"}


class Failed(Exception):
    """Nothing after this can work."""


class Skipped(Exception):
    """The test needs something that is not here."""


class Missing(Exception):
    """The same, and it was required: a failure, whatever known_bugs.py says."""


# --- gmsh --------------------------------------------------------------------
GMSH = os.environ.get("AT_GMSH", "auto")      # auto, require or skip


def gmshState():
    """(usable, version or what is wrong) of gmsh in this FreeCAD's Python."""
    version = f"{sys.version_info.major}.{sys.version_info.minor}"
    try:
        import gmsh
        if not gmsh.isInitialized():
            gmsh.initialize()
        return True, gmsh.option.getString("General.Version")
    except Exception as e:
        return False, (f"not usable in FreeCAD's Python {version}: "
                       f"{(str(e) or repr(e)).splitlines()[0]}")


def needGmsh():
    """Skip the test when gmsh is missing, or when asked to."""
    if GMSH == "skip":
        raise Skipped("AT_GMSH=skip")
    usable, state = gmshState()
    if not usable:
        if GMSH == "require":
            raise Missing(f"gmsh is {state}")
        raise Skipped(f"gmsh is {state}")


# --- errors ------------------------------------------------------------------
_hooked = []


def _hook(kind, value, tb):
    # exceptions in Qt slots (a dialog's button) end here
    _hooked.append("".join(traceback.format_exception(kind, value, tb)))


sys.excepthook = _hook


def _mark():
    return os.path.getsize(CONSOLE_LOG) if os.path.isfile(CONSOLE_LOG) else 0


_ENTRY = re.compile(r"(?:^|(?<=\s))(Msg|Err|Wrn|Log): ")
_IGNORE = re.compile(r"3DconnexionNavlib|^-+$|^\s*$")


def _consoleSince(mark):
    """[(kind, text)] that FreeCAD printed since mark."""
    if not os.path.isfile(CONSOLE_LOG):
        return []
    with open(CONSOLE_LOG, "rb") as f:
        f.seek(mark)
        parts = _ENTRY.split(f.read().decode("utf-8", "replace"))
    return [(k, b.strip()) for k, b in zip(parts[1::2], parts[2::2])]


def _errors(entries):
    out = []
    for kind, body in entries:
        if ("Traceback (most recent" in body
                or (kind == "Err" and not _IGNORE.search(body))):
            last = [x for x in body.splitlines() if x.strip()]
            out.append(last[-1].strip()[:300] if last else body[:300])
    return out


def pump(ms=0):
    loop = QtCore.QEventLoop()
    QtCore.QTimer.singleShot(ms, loop.quit)
    (getattr(loop, "exec", None) or loop.exec_)()


def modalDialog():
    """The open modal dialog.  Qt's activeModalWidget() does not know those
    that call show() before exec(), as several GDML dialogs do."""
    w = QtWidgets.QApplication.activeModalWidget()
    if w is not None:
        return w
    for w in QtWidgets.QApplication.topLevelWidgets():
        if isinstance(w, QtWidgets.QDialog) and w.isVisible() and w.isModal():
            return w
    return None


# --- one test ----------------------------------------------------------------
class Test:
    def __init__(self, c):
        self.case = c
        self.name = re.sub(r"[^\w.-]+", "_", c["key"])
        self.failures = []
        self.unexpected = []          # dialogs nobody asked for
        self.where = {}               # where part() put things
        self.startMark = _mark()

    # checks ---------------------------------------------------------------
    def check(self, ok, what):
        if not ok:
            self.failures.append(what)
        return bool(ok)

    def need(self, ok, what):
        if not self.check(ok, what):
            raise Failed(what)
        return ok

    def near(self, got, want, what, rel=1e-3, abs_=1e-6):
        ok = got is not None and abs(got - want) <= max(abs_, rel * abs(want))
        return self.check(ok, f"{what}: {got if got is None else round(got, 6)}"
                              f", should be {round(want, 6)}")

    def nearBox(self, got, want, what, tol=1e-3):
        g = [got.XMin, got.YMin, got.ZMin, got.XMax, got.YMax, got.ZMax]
        w = [want.XMin, want.YMin, want.ZMin, want.XMax, want.YMax, want.ZMax]
        return self.check(
            max(abs(a - b) for a, b in zip(g, w)) <= tol,
            f"{what}: at {[round(x, 2) for x in g]}, "
            f"should be {[round(x, 2) for x in w]}")

    # running a command ----------------------------------------------------
    def run(self, command, select=(), dialogs=(), quiet=True, timeout=60):
        """Select, run the command as the menu does, and answer its modal
        dialogs with the functions in dialogs, one for each, in order.
        quiet: any error printed fails the test.  Returns what was printed,
        [(kind, text)]."""
        FreeCADGui.Selection.clearSelection()
        for o in select:
            FreeCADGui.Selection.addSelection(o)
        todo, failed = list(dialogs), []
        mark, hooked = _mark(), len(_hooked)
        seen = {}

        def answer():
            w = modalDialog()
            if w is None or id(w) in seen:
                return
            seen[id(w)] = w                # keeps it alive, so ids stay unique
            if todo:
                try:
                    todo.pop(0)(w)
                except Exception:
                    failed.append(traceback.format_exc())
            else:
                text = w.text() if isinstance(w, QtWidgets.QMessageBox) else ""
                self.unexpected.append(f"{w.windowTitle()} {text}".strip())
            if w.isVisible():
                w.close()

        timer = QtCore.QTimer()
        timer.timeout.connect(answer)
        timer.start(50)
        try:
            if command in DISABLED:
                self._runDisabled(command)
            else:
                FreeCADGui.runCommand(command, 0)
            pump(20)
        finally:
            timer.stop()
        self.check(not todo, f"{command}: {len(todo)} expected dialog(s) did "
                             "not open")
        for f in failed:
            self.failures.append("in the dialog: " + f.strip().splitlines()[-1])
        for u in self.unexpected:
            self.failures.append(f"unexpected dialog: {u[:200]}")
        self.unexpected = []
        return self._after(mark, hooked, quiet)

    @staticmethod
    def _runDisabled(command):
        """FreeCAD does not run a command that is greyed out: call its code."""
        from freecad.gdml import GDMLCommands
        try:
            getattr(GDMLCommands, DISABLED[command])().Activated()
        except Exception:
            sys.excepthook(*sys.exc_info())

    def press(self, button, quiet=True):
        """Press a button of a task panel."""
        mark, hooked = _mark(), len(_hooked)
        self.need(button.isEnabled(), f"button '{button.text()}' is enabled")
        button.click()
        pump(20)
        return self._after(mark, hooked, quiet)

    def _after(self, mark, hooked, quiet):
        out = _consoleSince(mark)
        errs = [h.strip().splitlines()[-1] for h in _hooked[hooked:]]
        errs += [e for e in _errors(out) if e not in errs]
        self.lastErrors = errs
        if quiet:
            for e in dict.fromkeys(errs):
                self.failures.append(f"error: {e}")
        return out

    def panel(self, className):
        """The open task panel's widget, by the name of its class."""
        for w in FreeCADGui.getMainWindow().findChildren(QtWidgets.QWidget):
            if type(w).__name__ == className:
                return w
        raise Failed(f"task panel {className} did not open")

    def closePanel(self):
        FreeCADGui.Control.closeDialog()
        pump(20)

    # documents ------------------------------------------------------------
    def newDoc(self):
        """A GDML document with an empty 400 mm world.  Returns it and the
        world volume."""
        from freecad.gdml import GDMLDesign, exportGDML
        doc = GDMLDesign.newDocument("CommandTest", worldSize=(400, 400, 400))
        pump()
        return doc, exportGDML.findWorld(doc)

    def part(self, world, label, shape, placement=None):
        """A plain Part::Feature in a volume of its own, as from a STEP file."""
        doc = world.Document
        vol = world.newObject("App::Part", "Vol_" + label)
        o = vol.newObject("Part::Feature", label)
        o.Label = label
        o.Shape = shape
        if placement is not None:
            o.Placement = placement
        doc.recompute()
        self.where[o.Name] = self.globalShape(o).BoundBox
        return o

    @staticmethod
    def new(doc, before):
        """Objects added since before = list of names."""
        return [o for o in doc.Objects if o.Name not in before]

    @staticmethod
    def names(doc):
        return [o.Name for o in doc.Objects]

    @staticmethod
    def meshOf(o):
        """A tessellated solid as a mesh in global coordinates.  The Gmsh
        ones have no FreeCAD shape, by design: read their facets."""
        import Mesh
        tris = []
        if getattr(o.Proxy, "Type", None) == "GDMLSampledTessellated":
            pts, facets, i = o.vertsList, [], 0
            for n in o.vertsPerFacet:
                facets.append(o.indexList[i:i + n])
                i += n
        elif o.Shape is not None and not o.Shape.isNull():
            s = o.Shape.copy()
            s.Placement = FreeCAD.Placement()
            pts, facets = s.tessellate(0.05)
        else:
            pts = [FreeCAD.Vector(*x) for x in o.Proxy.vertex]
            facets = o.Proxy.facets
        for f in facets:
            for i in range(1, len(f) - 1):
                tris += [pts[f[0]], pts[f[i]], pts[f[i + 1]]]
        m = Mesh.Mesh(tris)
        m.transform(o.getGlobalPlacement().toMatrix())
        return m

    def volumeOf(self, o):
        s = getattr(o, "Shape", None)
        if s is not None and not s.isNull() and s.Solids \
                and self.proxyType(o) != "GDMLSampledTessellated":
            return s.Volume
        return abs(self.meshOf(o).Volume)

    @staticmethod
    def globalShape(o):
        s = o.Shape.copy()
        s.Placement = o.getGlobalPlacement()
        return s

    @staticmethod
    def proxyType(o):
        return getattr(getattr(o, "Proxy", None), "Type", None)

    def ofType(self, objs, *types):
        return [o for o in objs if self.proxyType(o) in types]

    # GDML -----------------------------------------------------------------
    def export(self, doc, warnings=False):
        """Export the world, check the file and return its root element."""
        from freecad.gdml import exportGDML
        path = os.path.join(OUT, "exported_gdml", self.name + ".gdml")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        exportGDML.exportWorld(exportGDML.findWorld(doc), path)
        self.gdml = path
        with open(path + ".log", encoding="utf-8") as f:
            log = [x.strip() for x in f if x.startswith(("WARNING", "ERROR"))]
        if not warnings:
            for x in log:
                self.failures.append("export: " + x[:250])
        for r in danglingRefs(path):
            self.failures.append("export: undefined " + r)
        for d in duplicateNames(path):
            self.failures.append("export: defined twice: " + d)
        return ET.parse(path).getroot()

    def reimport(self):
        """{volume name: (solid object, material)} of the exported file, read
        back into a new document."""
        from freecad.gdml import exportGDML, importGDML
        doc = FreeCAD.newDocument("Reimport")
        # not insert(): in the GUI that asks how to import
        importGDML.processGDML(doc, False, self.gdml, False, 1, False)
        doc.recompute()
        out = {}
        world = exportGDML.findWorld(doc)
        for o in doc.Objects:
            if o.TypeId == "App::Part" and o is not world:
                solids = [s for s in o.Group if hasattr(s, "Shape")
                          and s.TypeId not in ("App::Part", "App::Link")
                          and not any(p in o.Group for p in s.InList
                                      if p is not o)]
                if solids:
                    out[o.Label] = (solids[0], getattr(solids[0], "material",
                                                       None))
        return out

    def roundTrip(self, doc, volumes, rel=1e-3):
        """Export, read back, and compare the volumes (mm3) of the solids."""
        root = self.export(doc)
        back = sorted(round(self.volumeOf(s), 3)
                      for s, _ in self.reimport().values())
        want = sorted(volumes)
        ok = len(back) == len(want) and all(
            abs(a - b) <= rel * max(abs(b), 1e-9) for a, b in zip(back, want))
        self.check(ok, f"volumes after export and import: {back}, should be "
                       f"{[round(v, 3) for v in want]}")
        return root


def closeAll():
    try:
        FreeCADGui.Control.closeDialog()
    except Exception:
        pass
    for n in list(FreeCAD.listDocuments()):
        FreeCAD.closeDocument(n)
    pump(10)


def runCase(c):
    """Run one test.  Returns (status, [failures])."""
    t = Test(c)
    try:
        c["fn"](t)
    except Skipped as e:
        return "SKIPPED", [str(e)]
    except Missing as e:
        return "FAIL", [str(e)]
    except Failed:
        pass
    except Exception:
        lines = traceback.format_exc().strip().splitlines()
        at = [x.strip() for x in lines if x.startswith("  File")][-1]
        t.failures.append(f"test stopped: {lines[-1]} - {at}")
    finally:
        closeAll()
    failures = list(dict.fromkeys(t.failures))
    if c["known"]:
        return ("KNOWN_BUG" if failures else "FIXED"), failures
    return ("FAIL" if failures else "OK"), failures
