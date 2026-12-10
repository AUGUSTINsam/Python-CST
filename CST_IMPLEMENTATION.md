# CST implementation: which file to run

All macros are generated from the same geometry code as the openEMS simulations (`kolam_v2.py` / `kolam_geometry.py`
via `cst_bridge.py`), so CST and openEMS see identical copper. Regenerate them with `python build_v2.py`.

| File | Design | Ground | openEMS result | Use |
|---|---|---|---|---|
| `cst/kolam_V2_guide.bas` | **V2 guide layout (final)** | Partial, L_gnd 13.0 mm, bottom DGS crescent | −10 dB band 2.287–2.712 GHz; worst in ISM -17.1 dB; -33.4 dB at 2.497 GHz | **Run this first** |
| `cst/kolam_V2_guide_fullground.bas` | V2 guide layout | Full ground with all DGS slots (guide panel b) | best -3.5 dB at 2.660 GHz, no −10 dB band | Comparison, shows why the partial ground is used |
| `cst/cst_V2_build_and_solve.py` | V2 final, via CST Python API | Partial | – | Optional; writes `cst/cst_V2_guide_s11.csv` |
| `cst/kolam_K24.bas`, `cst/cst_build_and_solve.py` | Previous design K24 | Partial, L_gnd 8.995 mm | −10 dB band 2.342–2.540 GHz | Previous design |

## Steps on the Windows PC with CST Studio Suite
1. Open CST Studio Suite → New Project → Microwaves & RF → (any template) → finish. Units are set by the macro.
2. Home → Macros → Run (or "Load VBA Macro") → choose `cst/kolam_V2_guide.bas`. The history list fills with the
   substrate, ground, radiator (8 copper sections + feed), waveguide port, far-field monitors (2.40/2.44/2.48 GHz)
   and solver settings (1.5–3.5 GHz, −40 dB steady state).
3. Check the model: top view should look like `fig_v2/V2_guide_layout_sheet.png` panel (a); bottom like panel (b).
4. Simulation → Start (time domain solver).
5. 1D Results → S-Parameters → S1,1 → right-click → Export → ASCII → save as `cst/cst_V2_guide_s11.txt`
   (or `.csv`). The app's CST tab imports it and compares it with openEMS.
6. Optional: run `kolam_V2_guide_fullground.bas` in a new project and export as `cst/cst_V2_fullground_s11.txt`.

Alternative to steps 2–5: run `cst/cst_V2_build_and_solve.py` with CST's own Python
(`<CST folder>\AMD64\python\python.exe cst_V2_build_and_solve.py`). It searches the usual CST install folders; set
`CST_DIR` at the top of the file if CST is elsewhere. The script's CST API calls have not been run on a CST licence
yet, so the macro is the safer route.

## What to expect and how to compare
- openEMS uses a 50 Ω lumped port; the macro uses a waveguide port at the board edge. Expect small shifts at the band
  edges (typically a few tens of MHz). The ISM band should stay below −10 dB with good margin (openEMS worst -17.1 dB).
- If the CST dip is shifted, compare first with mesh refinement (CST adaptive mesh or more lines per wavelength)
  before changing dimensions.

## Guide sample figure
`reference/guide_sample_V2_figure.jpg` is the guide's sample. It is marked "Not to Scale" and gives no numbers. The
strand coordinates were therefore defined in `kolam_v2.py` (alpha-loop lobes, double bands, woven crossings with
g_couple, fourfold rotational symmetry) and tuned to the 2.4 GHz ISM band. The coordinates of every strand are in
`out_v2/V2_strand_coordinates.csv`.
