"""CST Studio Suite integration for the Kolam-Knot antenna.

1. make_history(p, stage): the CST model as a list of (name, VBA) history blocks: units, materials, substrate,
   ground with DGS, radiator, port, boundaries, monitors and solver settings. The geometry comes from the same
   generator (kolam_geometry.py) that the openEMS simulations use, so both solvers see identical copper.
2. write_macro(path, ...): the blocks as one VBA macro (.bas) to run in CST (Home -> Macros -> Run).
3. write_python_driver(path, ...): a script for CST's own Python (cst.interface / cst.results) that builds the
   model, runs the time-domain solver and exports S11 to CSV.
4. find_cst(): looks for CST installations on Windows.
5. read_s11_export(path): reads S11 from a CST ASCII export, or from the CSV the driver writes.
"""
import glob
import math
import os
import re
from pathlib import Path

import numpy as np
from shapely.geometry import MultiPolygon, Polygon
from shapely.geometry.polygon import orient

import kolam_geometry as kg

CU = 0.035  # copper thickness (mm)
STAGE_NAMES = {1: "Stage 1: reference circular patch", 2: "Stage 2: continuous kolam path",
               3: "Stage 3: coupled-gap kolam knot", 4: "Stage 4: knot + complementary DGS (K24 family)",
               5: "V2 guide layout: alpha-loop kolam knot + DGS"}


def stage_geometry(p, stage):
    """(top copper, ground) for a stage. Stage 4 uses the DGS ground; L_gnd > 0 gives a partial ground.
    Stage 5 is the guide-layout V2 from kolam_v2.py (p must be a kolam_v2.V2Params)."""
    if stage == 5:  # guide-layout V2 (kolam_v2.py)
        import kolam_v2 as kv
        return kv.radiator(p), kv.ground(p, True)
    if stage == 1:
        top, dgs = kg.stage1_patch(p), False
    elif stage == 2:
        top, dgs = kg.stage2_continuous_path(p), False
    elif stage == 3:
        top, dgs = kg.stage3_knot(p)[0], False
    else:
        top, dgs = kg.stage3_knot(p)[0], True
    return top, kg.ground(p, dgs)


def _polys(g):
    if g.is_empty:
        return []
    return list(g.geoms) if isinstance(g, MultiPolygon) else [g]


def _f(v):
    return f"{v:.4f}".rstrip("0").rstrip(".") if abs(v) > 1e-9 else "0"


def _polygon_block(name, curve, ring, z):
    pts = list(ring.coords)
    if pts[0] != pts[-1]:
        pts.append(pts[0])
    lines = [f'With Polygon3D', '     .Reset', '     .Version 10', f'     .Name "{name}"', f'     .Curve "{curve}"']
    lines += [f'     .Point "{_f(x)}", "{_f(y)}", "{_f(z)}"' for x, y in pts]
    lines += ['     .Create', 'End With']
    return "\n".join(lines)


def _extrude_block(solid, curve, poly, material, thickness, component="antenna"):
    return "\n".join([
        'With ExtrudeCurve', '     .Reset', f'     .Name "{solid}"', f'     .Component "{component}"',
        f'     .Material "{material}"', f'     .Thickness "{_f(thickness)}"', '     .Twistangle "0.0"',
        '     .Taperangle "0.0"', '     .DeleteProfile "True"', f'     .Curve "{curve}:{poly}"', '     .Create',
        'End With'])


def _sheet_solids(prefix, geom, z, material, simplify=0.01):
    """Extruded copper for a planar shape with holes: each outer ring is extruded, each hole is extruded and
    subtracted. Rings are oriented counter-clockwise so the extrusion runs towards +z."""
    blocks = []
    for i, pg in enumerate(_polys(geom.simplify(simplify, preserve_topology=True))):
        pg = orient(pg, 1.0)
        curve, poly, solid = f"c_{prefix}{i}", "outline", f"{prefix}_{i}"
        blocks.append((f"define curve: {solid}", _polygon_block(poly, curve, pg.exterior, z)))
        blocks.append((f"define extrudeprofile: antenna:{solid}",
                       _extrude_block(solid, curve, poly, material, CU)))
        for j, hole in enumerate(pg.interiors):
            hc, hs = f"c_{prefix}{i}h{j}", f"{prefix}_{i}_hole{j}"
            hp = Polygon(hole)
            blocks.append((f"define curve: {hs}", _polygon_block("outline", hc, orient(hp, 1.0).exterior, z)))
            blocks.append((f"define extrudeprofile: antenna:{hs}",
                           _extrude_block(hs, hc, "outline", material, CU)))
            blocks.append((f"boolean subtract: {solid} - {hs}",
                           f'Solid.Subtract "antenna:{solid}", "antenna:{hs}"'))
    return blocks


def make_history(p, stage=4, fmin=1.5, fmax=3.5, ff=(2.40, 2.44, 2.48), er=4.4, tand=0.02):
    """Ordered (name, VBA) blocks, grouped as CST builds a model. Copper is PEC, as in the openEMS model."""
    top, gnd = stage_geometry(p, stage)
    h, W, L = p.h_sub, p.W_sub, p.L_sub
    B = []
    B.append(("define units", "\n".join([
        'With Units', '     .Geometry "mm"', '     .Frequency "GHz"', '     .Time "ns"', 'End With'])))
    B.append(("define frequency range", f'Solver.FrequencyRange "{_f(fmin)}", "{_f(fmax)}"'))
    B.append(("define background", "\n".join([
        'With Background', '     .ResetBackground', '     .Type "Normal"', 'End With'])))
    B.append(("define boundaries", "\n".join(
        ['With Boundary'] + [f'     .{a} "expanded open"' for a in ("Xmin", "Xmax", "Ymin", "Ymax", "Zmin", "Zmax")]
        + ['End With'])))
    B.append(("define material: FR4_kolam", "\n".join([
        'With Material', '     .Reset', '     .Name "FR4_kolam"', '     .FrqType "all"', '     .Type "Normal"',
        f'     .Epsilon "{er}"', '     .Mu "1.0"', f'     .TanD "{tand}"', '     .TanDFreq "2.44"',
        '     .TanDGiven "True"', '     .TanDModel "ConstTanD"', '     .Colour "0.30", "0.55", "0.30"',
        '     .Create', 'End With'])))
    B.append(("define brick: antenna:substrate", "\n".join([
        'With Brick', '     .Reset', '     .Name "substrate"', '     .Component "antenna"',
        '     .Material "FR4_kolam"', f'     .Xrange "{_f(-W/2)}", "{_f(W/2)}"', f'     .Yrange "{_f(-L/2)}", "{_f(L/2)}"',
        f'     .Zrange "0", "{_f(h)}"', '     .Create', 'End With'])))
    B += _sheet_solids("ground", gnd, -CU, "PEC")
    B += _sheet_solids("radiator", top, h, "PEC")
    # waveguide port on the feed edge: 6x feed width wide, ground to 6x substrate height
    pw = max(6 * p.W_f, 10.0) / 2
    fx = getattr(p, "feed_x", 0.0)
    B.append(("define port: 1", "\n".join([
        'With Port', '     .Reset', '     .PortNumber "1"', '     .NumberOfModes "1"', '     .AdjustPolarization "False"',
        '     .PolarizationAngle "0.0"', '     .ReferencePlaneDistance "0"', '     .TextSize "50"',
        '     .Coordinates "Free"', '     .Orientation "ymin"', '     .PortOnBound "True"', '     .ClipPickedPortToBound "False"',
        f'     .Xrange "{_f(fx - pw)}", "{_f(fx + pw)}"', f'     .Yrange "{_f(-L/2)}", "{_f(-L/2)}"',
        f'     .Zrange "{_f(-CU)}", "{_f(h + 5 * h)}"', '     .Create', 'End With'])))
    for f in ff:
        B.append((f"define farfield monitor: farfield (f={_f(f)})", "\n".join([
            'With Monitor', '     .Reset', f'     .Name "farfield (f={_f(f)})"', '     .Domain "Frequency"',
            '     .FieldType "Farfield"', f'     .MonitorValue "{_f(f)}"', '     .ExportFarfieldSource "False"',
            '     .Create', 'End With'])))
        B.append((f"define monitor: h-field (f={_f(f)})", "\n".join([
            'With Monitor', '     .Reset', f'     .Name "h-field (f={_f(f)})"', '     .Dimension "Volume"',
            '     .Domain "Frequency"', '     .FieldType "Hfield"', f'     .MonitorValue "{_f(f)}"', '     .Create',
            'End With'])))
    B.append(("define time domain solver parameters", "\n".join([
        'Mesh.SetCreator "High Frequency"', 'With Solver', '     .Method "Hexahedral"',
        '     .SteadyStateLimit "-40"', '     .StimulationPort "All"', '     .StimulationMode "All"',
        '     .MeshAdaption "False"', '     .AutoNormImpedance "True"', '     .NormingImpedance "50"',
        '     .CalculateModesOnly "False"', '     .SParaSymmetry "False"', 'End With'])))
    return B


def group_blocks(blocks):
    """Group history blocks by the step of the CST workflow they belong to (for the GUI tree)."""
    order = ["1. Project setup (units, frequency, background)", "2. Boundaries", "3. Materials",
             "4. Substrate", "5. Ground plane + DGS slot", "6. Kolam-knot radiator + feed", "7. Waveguide port",
             "8. Field monitors", "9. Solver settings"]
    out = {k: [] for k in order}
    for name, code in blocks:
        if name.startswith(("define units", "define frequency", "define background")):
            k = order[0]
        elif "boundaries" in name:
            k = order[1]
        elif "material" in name:
            k = order[2]
        elif "substrate" in name:
            k = order[3]
        elif "ground" in name:
            k = order[4]
        elif "radiator" in name:
            k = order[5]
        elif "port" in name:
            k = order[6]
        elif "monitor" in name:
            k = order[7]
        else:
            k = order[8]
        out[k].append((name, code))
    return out


def write_macro(path, blocks, title="Kolam-Knot antenna"):
    body = []
    for name, code in blocks:
        body.append(f"    ' ---- {name}")
        body.extend("    " + ln for ln in code.splitlines())
        body.append("")
    txt = (f"' {title}: CST Studio Suite model generated by cst_bridge.py\n"
           "' Run in CST: Home -> Macros -> Run (or paste into a new VBA macro). Starts from an empty MW&RF project.\n"
           "Option Explicit\n\nSub Main ()\n" + "\n".join(body) + "\n    Rebuild\nEnd Sub\n")
    Path(path).write_text(txt, encoding="utf-8")
    return path


DRIVER = r'''r"""Build, solve and export the Kolam-Knot antenna with CST's Python API.
Run with CST's own Python, e.g.
  "C:\Program Files (x86)\CST Studio Suite 2024\AMD64\python\python.exe" {name}
Writes {csv} (frequency in GHz, S11 in dB, Re/Im Zin is not available here so S11 real/imag are stored).
"""
import os, sys, glob, csv
CST_DIR = r"{cst_dir}"
for c in [os.path.join(CST_DIR, "AMD64", "python_cst_libraries")] + glob.glob(r"C:\Program Files*\CST Studio Suite *\AMD64\python_cst_libraries"):
    if os.path.isdir(c):
        sys.path.append(c)
        break
import cst.interface
import cst.results

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.join(HERE, "{cst_file}")
BLOCKS = {blocks!r}

de = cst.interface.DesignEnvironment()
prj = de.new_mws()
for name, code in BLOCKS:
    print("history:", name, flush=True)
    prj.model3d.add_to_history(name, code)
prj.save(PROJECT, allow_overwrite=True)
print("solving (time domain) ...", flush=True)
prj.model3d.run_solver()
prj.save(PROJECT, allow_overwrite=True)

rf = cst.results.ProjectFile(PROJECT, allow_interactive=True)
item = rf.get_3d().get_result_item(r"1D Results\S-Parameters\S1,1")
f = item.get_xdata()
s = item.get_ydata()
import math
with open(os.path.join(HERE, "{csv}"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["f_GHz", "S11_dB", "S11_re", "S11_im"])
    for fi, si in zip(f, s):
        w.writerow([fi, 20 * math.log10(max(abs(si), 1e-12)), si.real, si.imag])
print("S11 written to {csv}", flush=True)
'''


def write_python_driver(path, blocks, cst_dir="", cst_file="kolam_K24.cst", csv_name="cst_K24_s11.csv"):
    Path(path).write_text(DRIVER.format(name=Path(path).name, csv=csv_name, cst_dir=cst_dir or "",
                                        cst_file=cst_file, blocks=blocks), encoding="utf-8")
    return path


def find_cst():
    """CST installations on this PC: list of (folder, python.exe or None)."""
    pats = [r"C:\Program Files (x86)\CST Studio Suite *", r"C:\Program Files\CST Studio Suite *",
            r"C:\Program Files\Dassault Systemes\*\CST Studio Suite*",
            r"C:\Program Files (x86)\CST STUDIO SUITE *"]
    found = []
    for pat in pats:
        for d in sorted(glob.glob(pat), reverse=True):
            py = os.path.join(d, "AMD64", "python", "python.exe")
            found.append((d, py if os.path.exists(py) else None))
    return found


def read_s11_export(path):
    """(f_GHz, S11_dB) from a CST ASCII export (Frequency / GHz, S1,1 in dB or linear magnitude),
    a CST 'Real/Imag' export, or the driver CSV. Frequencies in MHz or Hz are converted."""
    txt = Path(path).read_text(encoding="utf-8", errors="ignore")
    rows = []
    for ln in txt.splitlines():
        ln = ln.strip()
        if not ln or ln[0] in "#!-" or re.match(r"^[A-Za-z\"]", ln):
            continue
        parts = re.split(r"[,\s;]+", ln)
        try:
            rows.append([float(x) for x in parts if x != ""])
        except ValueError:
            continue
    a = np.array([r for r in rows if len(r) >= 2 and len(r) == len(rows[0])])
    if a.size == 0:
        raise ValueError("no numeric data found")
    f = a[:, 0]
    if f.max() > 1e6:
        f = f / 1e9
    elif f.max() > 1000:
        f = f / 1e3
    if a.shape[1] >= 3 and "S11_dB" not in txt[:200] and np.all(np.abs(a[:, 1]) <= 1.5) and np.all(np.abs(a[:, 2]) <= 1.5):
        s = 20 * np.log10(np.hypot(a[:, 1], a[:, 2]) + 1e-12)  # real / imaginary columns
    elif np.all(a[:, 1] >= 0) and np.all(a[:, 1] <= 1.0001):
        s = 20 * np.log10(a[:, 1] + 1e-12)  # linear magnitude
    else:
        s = a[:, 1]
    return f, s


if __name__ == "__main__":
    import design24 as D24
    p = kg.KolamParams(**D24.PARAMS)
    b = make_history(p, 4)
    os.makedirs("cst", exist_ok=True)
    write_macro(f"cst/kolam_{D24.NAME}.bas", b, f"Kolam-Knot antenna {D24.NAME} (2.4 GHz ISM)")
    write_python_driver("cst/cst_build_and_solve.py", b)
    print(len(b), "history blocks -> cst/")
