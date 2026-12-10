"""One-command runner for the Kolam-Knot Coupled Resonator Antenna project (2.4 GHz ISM band, IoT).

Usage:  python run_project.py <step>

Steps (run them in this order the first time):
  check       check that Python packages and openEMS are installed               (seconds)
  geometry    draw the design stages and the final design K24, export DXF        (seconds)
  reference   simulate the reference circular patch at 2.4 GHz                   (~1 min)
  stages      simulate stages 2-4 at the K24 size with the full ground           (~10-20 min)
  final       simulate K24: S11, gain, efficiency, 2D and 3D patterns, currents  (~10-20 min)
  tolerance   +/- manufacturing-tolerance check of K24                           (~15-30 min)
  analysis    surface-current plot and equivalent circuit of K24                 (~1 min, after final)
  optimize    full AI optimization (global DOE + trust-region surrogate rounds)  (~1.5-3 h)
  v2          guide-layout V2 (design_v2.json): layouts, DXF, strand coordinates, CST macros,
              guide-style figure, fine-mesh S11 + gain + patterns, full-ground comparison (~10-20 min)
  v2tune      re-tune V2 with pattern search (opt_v2guide.py)                    (~1-1.5 h)
  all         everything above except optimize

Times are for a 2-core machine; a faster PC is quicker.
Results: out/ (layouts), sim/ (reference), final24/ (stages, K24, tolerance), mech24/ (currents, circuit),
opt24/ (optimization data); V2 guide layout: out_v2/, final_v2/, fig_v2/, cst/kolam_V2_guide*.bas, opt_v2guide/.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import design24 as D  # noqa: E402

PY = sys.executable
T = D.NAME


def sim(*args):
    cmd = [PY, str(HERE / "simulate.py"), *map(str, args)]
    print("\n>>", " ".join(cmd[1:]), flush=True)
    subprocess.run(cmd, check=True, cwd=HERE)


def run(script, *args):
    cmd = [PY, str(HERE / script), *map(str, args)]
    print("\n>>", " ".join(cmd[1:]), flush=True)
    subprocess.run(cmd, check=True, cwd=HERE)


def check():
    missing = []
    for mod in ("numpy", "scipy", "matplotlib", "shapely", "ezdxf", "h5py", "sklearn", "pymoo", "CSXCAD", "openEMS"):
        try:
            __import__(mod)
        except Exception as e:  # noqa: BLE001
            missing.append(f"{mod} ({e.__class__.__name__}: {e})")
    if missing:
        print("Missing or broken packages:\n  " + "\n  ".join(missing))
        print("See RUN_GUIDE.md, steps 1-3.")
        sys.exit(1)
    print("All Python packages found, including the openEMS and CSXCAD bindings.")


def geometry():
    run("design_calc.py", "2.4")
    run("kolam_geometry.py", "out")


def reference():
    sim(1, "--res", 0.5, "--fmin", 1, "--fmax", 4, "--tag", "s1_ref_final", "--ff", 2.44)


def stages():
    for s in (2, 3, 4):
        sim(s, "--res", 0.3, "--fmin", D.SIM["fmin"], "--fmax", D.SIM["fmax"], "--out", "final24",
            "--tag", f"stage{s}_full", "--set", *D.sets(D.FULL_GROUND))


def final():
    sim(4, "--res", 0.25, "--fmin", D.SIM["fmin"], "--fmax", D.SIM["fmax"], "--out", "final24",
        "--tag", f"{T}_verify", "--ff", *D.FF, "--jdump", 2.44, "--set", *D.sets())
    run("plot_patterns.py", f"final24/{T}_verify_patterns.csv", f"final24/{T}_patterns_report.png",
        f"Final design {T}: directivity patterns (dBi), theta = 0 is broadside (+z)")


def tolerance():
    cases = {"L_center": 0.2, "R_curve": 0.1, "g_couple": 0.1, "L_gnd": 0.2, "W_trace": 0.05}
    for k, d in cases.items():
        for sgn in (-1, 1):
            v = round(D.PARAMS[k] + sgn * d, 4)
            sim(4, "--res", 0.3, "--fmin", D.SIM["fmin"], "--fmax", D.SIM["fmax"], "--out", "final24",
                "--tag", f"{T}_tol_{k}{'+' if sgn > 0 else '-'}{d}", "--set", *D.sets({**D.PARAMS, k: v}))
    # substrate permittivity spread of FR-4 (4.3-4.5) is a material input of simulate.py when supported


def analysis():
    (HERE / "mech24").mkdir(exist_ok=True)
    h5 = HERE / "final24" / f"{T}_verify_run" / "Jt_top.h5"
    if not h5.exists():
        final()
    run("plot_currents.py", h5, f"mech24/{T}_surface_currents.png", *D.sets())
    run("equivalent_circuit.py", f"final24/{T}_verify_s11.csv", "mech24", 1.5, 3.5, 2.2, 2.7, T)


def optimize():
    run("opt24.py", "make", 28)
    run("opt24.py", "run", 2)
    run("opt24.py", "infill", 1, 4)
    run("opt24.py", "run", 2)
    run("opt24_local.py", "make", 10)
    run("opt24.py", "run", 2)
    for r in (1, 2, 3):
        run("opt24_local.py", "infill", r, 4)
        run("opt24.py", "run", 2)
    run("opt24.py", "status")


def v2():
    import json
    d = json.loads((HERE / "design_v2.json").read_text())
    sets = [f"{k}={v}" for k, v in d["params_mm"].items()]
    sim(5, "--res", 0.25, "--fmin", 1.5, "--fmax", 3.5, "--out", "final_v2", "--tag", "V2G_verify",
        "--ff", 2.40, 2.44, 2.48, "--set", *sets)
    full = [x if not x.startswith("L_gnd=") else "L_gnd=0" for x in sets]
    sim(5, "--res", 0.5, "--fmin", 1.5, "--fmax", 3.5, "--out", "final_v2", "--tag", "V2G_fullground", "--set", *full)
    run("build_v2.py")


def v2tune():
    run("opt_v2guide.py", "search", 3)


STEPS = {"check": check, "geometry": geometry, "reference": reference, "stages": stages, "final": final,
         "tolerance": tolerance, "analysis": analysis, "optimize": optimize,
         "v2": v2, "v2tune": v2tune}

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in [*STEPS, "all"]:
        print(__doc__)
        sys.exit(1)
    if sys.argv[1] == "all":
        for name in ("check", "geometry", "reference", "stages", "final", "tolerance", "analysis"):
            print(f"\n===== {name} =====")
            STEPS[name]()
    else:
        STEPS[sys.argv[1]]()
