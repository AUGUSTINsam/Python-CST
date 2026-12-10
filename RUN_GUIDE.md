# How to run the Kolam-Knot antenna project on your own PC

Everything uses free software: Python plus the openEMS FDTD simulator. You need a 64-bit PC with 8 GB of RAM or more and about 10 GB of free disk space (each simulation writes a temporary `*_run` folder of a few hundred MB; you can delete those folders afterwards).

---

## Windows 10/11

### Step 1: Install Python
1. Install Python 3 (64-bit) from python.org. During install, tick **"Add python.exe to PATH"**.
2. Pick the Python version that matches the openEMS Python wheels (see Step 2.3). If the wheels are for Python 3.13, install Python 3.13.

### Step 2: Install openEMS
1. Go to the openEMS GitHub releases page (github.com/thliebig/openEMS-Project/releases) and download the latest Windows build labelled **"msvc"**.
2. Unzip it so that you have `C:\opt\openEMS` (the folder that contains `openEMS.exe`).
3. Open **Command Prompt** and check which Python wheels came with it:
   ```
   dir C:\opt\openEMS\python
   ```
   You will see files like `CSXCAD-...-cp313-...whl` and `openEMS-...-cp313-...whl`. `cp313` means Python 3.13, `cp311` means 3.11, and so on. Your Python must match.
4. Install the wheels (use the exact file names you saw):
   ```
   cd C:\opt\openEMS\python
   pip install CSXCAD-<version>-cp313-cp313-win_amd64.whl
   pip install openEMS-<version>-cp313-cp313-win_amd64.whl
   ```
5. Tell Python where openEMS is, then **close and reopen** Command Prompt:
   ```
   setx OPENEMS_INSTALL_PATH C:\opt\openEMS
   ```

### Step 3: Install the other Python packages
```
pip install numpy scipy matplotlib h5py shapely ezdxf scikit-learn pymoo PySide6
```

### Step 4: Unzip the project and check
Unzip `kolam_knot_project.zip` (for example to `C:\kolam`), then:
```
cd C:\kolam\kolam
python run_project.py check
```
It should print: `All Python packages found, including the openEMS and CSXCAD bindings.`

---

## Ubuntu / Linux (alternative)
```
sudo apt-get install build-essential cmake git libhdf5-dev libvtk9-dev libboost-all-dev libcgal-dev libtinyxml-dev python3-dev python3-venv cython3
git clone --recursive https://github.com/thliebig/openEMS-Project.git
cd openEMS-Project
./update_openEMS.sh ~/opt/openEMS --python --disable-GUI
source ~/opt/openEMS/venv/bin/activate
pip install scipy matplotlib h5py shapely ezdxf scikit-learn pymoo
```
Then `cd` into the project folder and run `python run_project.py check`.

---

## Running the project

Run these one at a time from the project folder. Each step saves its results (CSV data and PNG plots) in a subfolder.

| Command | What it does | Time* | Results in |
|---|---|---|---|
| `python run_project.py geometry` | Draws the design stages and the final design K24, exports DXF layouts | seconds | `out/` |
| `python run_project.py reference` | Reference circular patch at 2.4 GHz | ~1 min | `sim/` |
| `python run_project.py stages` | Design stages 2–4 at the K24 size with full ground | ~10–20 min | `final24/` |
| `python run_project.py final` | Final design K24: S11, gain, efficiency, 2D + 3D patterns, currents | ~10–20 min | `final24/` |
| `python run_project.py tolerance` | 10 manufacturing-tolerance variants of K24 | ~30–60 min | `final24/` |
| `python run_project.py analysis` | Surface-current plot and equivalent circuit (after `final`) | ~1 min | `mech24/` |
| `python run_project.py optimize` | Full AI optimization: 28 global + 5 + 10 + 12 trust-region simulations | 1.5–3 h | `opt24/` |
| `python run_project.py all` | Everything except `optimize` | ~1–2 h | all of the above |

*Times are for a 2-core machine; a modern 4–8 core PC is faster. Keep the PC plugged in and stop it from sleeping during long runs.

The results of every step are already included in the zip, so the app shows everything without running anything. Run the steps only to reproduce the results on your own PC.

### What you should see (to confirm your setup is right)
| Step | Expected result |
|---|---|
| reference | −10 dB band 2.402–2.473 GHz (misses the top of the ISM band), gain about 2.6 dBi |
| final | −10 dB band about 2.342–2.540 GHz, worst S11 in 2.400–2.4835 GHz about −13.5 dB, realized gain 3.44 / 3.55 / 3.39 dBi at 2.40 / 2.44 / 2.48 GHz |
| tolerance | all 10 variants cover 2.400–2.4835 GHz; worst about −11.1 dB (R_curve +0.1 mm) |
| analysis | about 33 % of the current on the parasitic half; series L0–C0 resonance near 2.436 GHz |

Small differences (a few MHz) between machines or openEMS versions are normal.

### Running a single custom simulation
```
python simulate.py 4 --res 0.25 --fmin 1.5 --fmax 3.5 --tag my_test --set L_gnd=9.2 R_curve=8.6
```
- Stage numbers: `1` circular patch, `2` continuous path, `3` coupled-gap knot, `4` knot with DGS.
- Any parameter from `kolam_geometry.py` (KolamParams) can be changed with `--set name=value`; parameters you do not set take the default values, so for K24 pass all of K24's values (see `design24.py`).
- Add `--ff 2.40 2.44 2.48` for gain and radiation patterns (2D and 3D) at those frequencies.
- `python ism.py summary final24/K24_verify_s11.csv` prints the 2.4 GHz ISM-band metrics of any result.

---

## Kolam Antenna Studio (the GUI application)

The project includes a desktop application that shows the whole work visually: the antenna layout with
dimensions, a rotatable 3D model, S11 / return loss / VSWR / impedance / Smith chart for every simulated
design, 2D and 3D radiation patterns, the trained AI model with live predictions, surface currents, the
equivalent circuit, live openEMS simulations, and CST model generation and comparison.

**Install once** (after Steps 1–4 above):
```
py -3.13 -m pip install PySide6
```

**Start it:** double-click `Run_Kolam_App.bat` in the project folder, or in CMD:
```
cd C:\kolam
py -3.13 kolam_app.py
```

| Tab | What to show the client |
|---|---|
| Overview | ISM coverage, bandwidth, gain, efficiency; S11 from the reference patch and the client's drawing to K24 |
| Antenna Design | Choose any stage (reference patch → knot → final K24); edit dimensions; dimensioned layout; export DXF |
| 3D Model | Rotatable model: substrate, kolam-knot radiator, partial ground with DGS slot, port |
| S-Parameters | Tick any of the ~70 simulated designs; S11, return loss, VSWR, Zin, Smith chart with the ISM band shaded; ISM table |
| Radiation | 2D pattern cuts and full 3D pattern at 2.40 / 2.44 / 2.48 GHz; gain and efficiency table |
| AI Optimization | All 55 designs; press 1 to train the trust-region AI model (a few seconds), move the sliders for live predictions, press 3 to run NSGA-II |
| How It Works | Surface currents, current share of each copper section, equivalent circuit vs full-wave |
| Simulation Lab | Runs a new openEMS simulation of the current design with a live log; result is added to S-Parameters |
| CST Studio | The CST model as a history list (VBA); export macro / Python script; build and solve in CST if installed; import CST S11 and compare with openEMS |

**CST on the same PC:** the CST Studio tab detects CST under `C:\Program Files (x86)\CST Studio Suite <year>`.
If CST's Python is found, "Build and solve in CST now" creates the model, runs the time-domain solver and
imports S11 automatically. Otherwise use "Export CST macro" and run it in CST (Home → Macros → Run), then
export S11 (right-click the S1,1 plot → Export → ASCII) and use "Import CST S11 result". The macro and Python
route need a full CST licence; for the Learning Edition use CST_GUIDE.md.

Ready-made files: `cst/kolam_K24.bas` (macro for K24) and `cst/cst_build_and_solve.py` (Python API script).

## Troubleshooting
| Problem | Fix |
|---|---|
| `ImportError: DLL load failed` when importing CSXCAD/openEMS (Windows) | Check that `OPENEMS_INSTALL_PATH` points to the folder with `openEMS.exe`, then reopen Command Prompt |
| `pip` says the wheel "is not a supported wheel on this platform" | Your Python version doesn't match the wheel (`cp313` = Python 3.13). Install the matching Python |
| A run stops with a memory error | Close other programs, or use a coarser mesh (`--res 0.3`) for quick tests only |
| Disk filling up | Delete the `*_run` folders inside `sim/`, `final24/`, `opt24/` after a run (the CSV and PNG results stay) |
| Results differ a lot from the table above | Make sure you did not change `KolamParams` defaults in `kolam_geometry.py`, and run `python run_project.py check` again |
