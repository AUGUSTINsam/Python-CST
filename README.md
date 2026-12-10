# Kolam-Knot Coupled Resonator Antenna with Complementary DGS: 2.4 GHz ISM band (IoT)

Software-only design, AI-assisted optimization and simulation of a printed kolam-knot antenna for 2.4 GHz IoT links (Wi-Fi 802.11b/g/n, Bluetooth LE, Zigbee: 2.400–2.4835 GHz) on FR-4 (εr 4.4, tanδ 0.02, h 1.6 mm).

**Final design: V2 guide layout** (see below). **Start here:** double-click `Run_Kolam_App.bat` (Windows) or run `python kolam_app.py` to open the Kolam Antenna Studio app. Setup and commands: `RUN_GUIDE.md`. CST: `CST_GUIDE.md` and `cst/`.

## Final design: V2 guide layout (simulated, openEMS, 0.25 mm mesh)
The radiator follows the guide's sample figure "Kolam-Knot Coupled Resonator Antenna (V2)". The figure gives parameter
names only and is marked "Not to Scale", so the strand coordinates were defined here (`kolam_v2.py`):
- four alpha-loop lobes (ring radius R_curve), with fourfold rotational symmetry as in the figure's feature list;
- double bands (two parallel strands, pitch s_band) along the sides of the central diamond aperture (L_center);
- woven crossings cut with the coupling gap g_couple, giving 8 coupled copper sections;
- feed on the bottom lobe.

The whole knot is rotated by -5.66° about the board centre. This puts all four ring centres exactly on the
board's centre lines, so the feed, the bottom ring and the DGS crescents are aligned. The DGS uses the guide's shapes:
four crescents (R_dgs, W_slot) and a concave central diamond (L_dgs).

| Result | Value |
|---|---|
| −10 dB band | 2.287–2.712 GHz (425 MHz) |
| ISM band 2.400–2.4835 GHz | covered; worst S11 -17.1 dB (VSWR ≤ 1.32); S11 at 2.44 GHz -21.8 dB |
| Best match | -33.4 dB at 2.497 GHz |
| Realized gain at 2.40 / 2.44 / 2.48 GHz | 2.21 / 2.32 / 2.40 dBi |
| Radiation efficiency | about 91 % |
| Board | 73.0 × 73.0 × 1.6 mm FR-4, partial ground L_gnd = 13.0 mm |
| Tolerance (0.5 mm mesh) | g_couple ±0.1, W_trace ±0.05, R_curve ±0.1 mm: 6/6 cover the ISM band, worst -21.9 dB |

**Ground choice.** The guide's panel (b) shows a full ground. With the same radiator on a full ground, the best match
is -3.5 dB at 2.660 GHz and there is no −10 dB band. Larger full-ground DGS slots
reached only ~35 MHz against the 83.5 MHz required. The final design therefore uses a partial ground, as K24 did. Only
the bottom DGS crescent lies under that ground. The full-ground version is kept for comparison
(`cst/kolam_V2_guide_fullground.bas`, `out_v2/V2_guide_full_ground.dxf`).

Dimensions (mm): W_sub = L_sub 73.039, h 1.6, W_f 5.0, L_f 6.364, W_trace 2.388, R_curve 8.75,
s_band 2.988, g_couple 0.823, L_center 10.25, W_slot 3.5, L_dgs 12.0,
R_dgs 10.0, dgs_offset 0.0, L_gnd 13.0; knot rotation -5.665°; ring centres at ±21.405 on the axes.
Source of truth: `design_v2.json`. Strand coordinates: `out_v2/V2_strand_coordinates.csv` and `out_v2/V2_geometry_report.json`.

How V2 was found:
1. An initial geometry scaled from the figure's proportions, then a sensitivity sweep (`opt_v2guide.py sweep`).
2. Tests of full ground against partial ground.
3. Pattern search over W_f, L_gnd, W_trace, R_curve, L_center, g_couple and s_band (0.5 mm mesh), with minimum gaps of 0.5 mm for etching and mesh resolution.
4. The knot was rotated to align rings, feed and DGS with the board axes, then re-tuned.
5. Verified on a 0.25 mm mesh.

Rebuild everything with `python run_project.py v2`.

W_f = 5.0 mm is the tuned feed width for the 50 Ω port (input impedance 48.0 +7.8 j Ω at 2.44 GHz). It is
not the textbook 3.08 mm line, because the feed is short (6.4 mm) and part of the matching.

## Previous design K24 (simulated, openEMS, 0.25 mm mesh)
| Result | Value |
|---|---|
| −10 dB band | 2.342–2.540 GHz (198 MHz, 8.1 %) |
| ISM band 2.400–2.4835 GHz | covered; worst S11 −13.5 dB, VSWR ≤ 1.54; margin 58 / 57 MHz |
| Best match | −41.3 dB at 2.413 GHz |
| Realized gain at 2.40 / 2.44 / 2.48 GHz | 3.44 / 3.55 / 3.39 dBi |
| Radiation efficiency | 86–91 % |
| Board | 73.0 × 73.0 × 1.6 mm FR-4 |
| Tolerance | all 10 variants cover the ISM band (worst −11.1 dB) |

Dimensions: `design24.py` (single source of truth for every script and the app).

## How it was found
1. Global search: 28 Latin-hypercube designs over 7 variables (`opt24.py`).
2. Global surrogate (PCA + Gaussian processes on S11) + NSGA-II: 5 designs; unreliable because of several resonance families.
3. Trust region around the designs that reached 2.4 GHz (`opt24_local.py`): 10 local designs + 3 adaptive infill rounds × 4.
4. Selected L2_3 (70.9 mm board); scaled ×1.0297 to centre the band after fine-mesh verification → K24.
5. Verified: mesh convergence (0.30 / 0.25 / 0.22 mm), far field + 3D pattern, 10-variant tolerance, surface currents, equivalent circuit.

## Files
| File / folder | What it is |
|---|---|
| `kolam_app.py`, `Run_Kolam_App.bat` | Desktop app (PySide6): design, 3D model, S-parameters, radiation, AI optimization, mechanism, live simulation, CST |
| `kolam_geometry.py` | Parametric kolam-knot + DGS generator; DXF export |
| `simulate.py` | openEMS FDTD simulation of any stage (`--ff` for far field + 3D pattern, `--jdump` for currents) |
| `design24.py`, `ism.py` | Final design parameters; ISM-band metrics |
| `opt24.py`, `opt24_local.py` | AI-assisted optimization (global and trust-region stages) |
| `cst_bridge.py`, `cst/` | CST model generation: VBA macro, CST Python API script, S11 import |
| `run_project.py` | One-command runner for every step |
| `make_figures24.py`, `fig24/` | Report and slide figures |
| `kolam_v2.py`, `design_v2.json` | V2 guide-layout geometry generator and final V2 dimensions/results |
| `opt_v2guide.py`, `opt_v2guide/` | V2 tuning (sweep and pattern search) and all its simulations |
| `build_v2.py`, `make_figures_v2.py` | Build all V2 outputs; guide-style figure sheet |
| `out_v2/` | V2 DXF layouts, strand coordinates (CSV/JSON) |
| `final_v2/` | V2 fine-mesh verification (S11, gain, patterns) and full-ground comparison |
| `fig_v2/` | V2 figure sheets, S11 comparison, patterns |
| `reference/` | The guide's sample figure |
| `out/` | Layouts (DXF, PNG) of the stages and K24 |
| `sim/` | Reference circular patch at 2.4 GHz |
| `final24/` | Stages 2–4, K24 verification, mesh convergence, tolerance |
| `opt24/` | All 55 optimization simulations, surrogate validation (`summary.json`) |
| `mech24/` | Surface currents and equivalent circuit |

All results are simulated in openEMS. CST cross-verification (run `cst/kolam_V2_guide.bas`, see `CST_IMPLEMENTATION.md`) and measurement are pending.
