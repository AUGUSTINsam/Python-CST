# Rebuilding the 2.4 GHz Kolam-Knot antenna (K24) in CST Studio Suite

> **Final design is now the V2 guide layout.** Build it in CST with the macro `cst/kolam_V2_guide.bas` (see `CST_IMPLEMENTATION.md`); its curved, woven geometry is not practical to draw by hand. The manual steps below rebuild the previous design K24.

This guide rebuilds the final 2.4 GHz ISM design K24 from simple shapes (lines, arcs, blocks, cylinders), so it also works in the free CST Learning Edition, which cannot import DXF files or run macros. All coordinates are in mm and were generated from the same geometry used in the openEMS simulations: they reproduce it to within 0.053 % of copper area.

**Full CST licence (college lab):** you can skip the manual steps entirely. Run the macro `cst/kolam_K24.bas` (Home → Macros → Run) or use the CST Studio tab of the Kolam Antenna Studio app. Another option is to import `out/K24_final_2p4GHz.dxf` (layers TOP_COPPER, GROUND) and extrude it by 0.035 mm.

**Learning Edition limit:** it caps the number of mesh cells. If the solver refuses to run, use the college licence for the final run.

## Part 1: New project
1. Open CST Studio Suite, choose **New Template**, then **Microwaves & RF/Optical → Antennas → Planar (Patch, Slot, etc.)**, workflow **Time Domain**.
2. Units: **mm**, **GHz**, **ns**.
3. Frequency range: **1.5 to 3.5 GHz**.
4. Field monitors: **Farfield** at 2.40, 2.44 and 2.48 GHz; optionally **H-field / surface current** at 2.44 GHz.
5. Finish. The template sets open boundaries and the background material.

## Part 2: Materials
1. Load **FR-4 (lossy)** from the library and **edit it to εr = 4.4, tanδ = 0.02** (CST's default is 4.3 / 0.025) so it matches the openEMS model.
2. Use **Copper (annealed)** or **PEC** for the radiator, feed and ground (openEMS used PEC).

## Part 3: Substrate, ground and DGS slot
Board centred at the origin; substrate from z = 0 to z = 1.6; copper 0.035 mm thick.

| Shape (Modeling → Shapes) | Name | x (min, max) | y (min, max) | z (min, max) | Material |
|---|---|---|---|---|---|
| Brick | substrate | −36.5195, 36.5195 | −36.52, 36.52 | 0, 1.6 | FR-4 (lossy) |
| Brick | ground | −36.5195, 36.5195 | −36.52, −27.525 | −0.035, 0 | Copper |

**DGS slot (the part of the bottom crescent inside the ground):**
1. Cylinder **cres_outer**: axis z, outer radius 11.98, inner radius 0, centre (x = 0, y = −23.5), z from −0.035 to 0, Copper.
2. Cylinder **cres_inner**: axis z, outer radius 11.98, inner radius 0, centre (x = 0, y = −19.478), same z, Copper.
3. Boolean: **cres_outer − cres_inner** (select cres_outer, Modeling → Boolean → Subtract, pick cres_inner). The result is a crescent.
4. Boolean: **ground − cres_outer** (the crescent). The ground now has a curved slot along its top edge, under the bottom loop.

## Part 4: The kolam-knot radiator
A 1.588 mm-wide copper trace on top of the substrate (z = 1.6 to 1.635), built from 8 straight lines and 4 arcs.

**Drawing plane:** Modeling → WCS → Move Local WCS by dz = 1.6, then activate the local WCS.

**Straight lines** (Modeling → Curves → Line), from point 1 to point 2:

| Line | Point 1 (x, y) | Point 2 (x, y) | Role |
|---|---|---|---|
| L1 | (−13.427, −6.051) | (6.051, 13.427) | long diagonal, continuous |
| L3 | (−6.051, −13.427) | (13.427, 6.051) | long diagonal, continuous |
| L2a | (−6.051, 13.427) | (−1.037, 8.414) | stub of top loop |
| L2b | (1.037, 6.339) | (6.339, 1.037) | centre link C |
| L2c | (8.414, −1.037) | (13.427, −6.051) | stub of right loop |
| L4a | (−13.427, 6.051) | (−8.414, 1.037) | stub of left loop |
| L4b | (−6.339, −1.037) | (−1.037, −6.339) | centre link D |
| L4c | (1.037, −8.414) | (6.051, −13.427) | stub of bottom loop |

The gaps between L2a/L2b, L2b/L2c, L4a/L4b and L4b/L4c are the four coupling gaps at the crossings (0.673 mm of clear space either side of the crossing line). Do not draw lines across them.

**Arcs** (Modeling → Curves → Arc), each 270°, counter-clockwise, radius 8.557:

| Arc | Centre (x, y) | Start point (x, y) | Must end at (x, y) |
|---|---|---|---|
| Top loop | (0, 19.478) | (6.051, 13.427) | (−6.051, 13.427) |
| Right loop | (19.478, 0) | (13.427, −6.051) | (13.427, 6.051) |
| Bottom loop | (0, −19.478) | (−6.051, −13.427) | (6.051, −13.427) |
| Left loop | (−19.478, 0) | (−13.427, 6.051) | (−13.427, −6.051) |

If an arc goes the short way round (90° instead of 270°), flip its orientation.

**Turn curves into copper:** for every line and arc, Modeling → Curves → **Trace from Curve**, width **1.588**, thickness **0.035**, material **Copper**, sitting on top of the substrate (z 1.6 to 1.635). Then **Boolean → Add** all traces into one solid named `radiator`. CST keeps it as four separate copper pieces: the driven half, the parasitic half and two centre links.

**Feed line:** Brick **feed**, x from −1.015 to 1.015, y from −36.52 to −27.241, z from 1.6 to 1.635, Copper. Add it to `radiator`. It overlaps the bottom of the bottom loop by half a trace width, which is intended.

## Part 5: Port
Simulation → **Waveguide Port** on the board edge at y = −36.52:
- Normal: y; position y = −36.52
- x from −6.0921 to 6.0921; z from −0.035 to 9.6
- 1 mode; normalize S-parameters to 50 Ω.

The openEMS model used an ideal 50 Ω lumped port at the same edge; expect small differences at the band edges.

## Part 6: Solve
1. Boundaries: **open (add space)** on all six sides.
2. Solver: **Time Domain**, accuracy −40 dB.
3. Mesh: check in the mesh view that each 0.673 mm gap is at least 2 cells wide.
4. Start the solver.

## Part 7: Check the results against openEMS
| Result | openEMS (reference, 0.25 mm mesh) | Where in CST |
|---|---|---|
| −10 dB band | 2.342–2.540 GHz (198 MHz, 8.1 %) | 1D Results → S-Parameters → S1,1 (dB) |
| ISM band 2.400–2.4835 GHz | covered; worst S11 -13.5 dB | same plot |
| Best match | -41.3 dB at 2.413 GHz | same plot |
| Realized gain at 2.40 / 2.44 / 2.48 GHz | 3.44 / 3.55 / 3.39 dBi | Farfields → Realized Gain |
| Radiation efficiency | 86 / 89 / 91 % | Farfield summary |

A shift of a few tens of MHz in the band edges is normal: CST models 35 µm copper and a waveguide port, while openEMS used a zero-thickness PEC sheet and a lumped port. The band has about 58 MHz of margin on each side of the ISM band, so such a shift still leaves the ISM band covered.

**Signs of a modelling error:** no matched band near 2.4 GHz, the band split into pieces, or a resonance far away. Check, in this order: the four gaps are open; every arc runs 270°; the traces are on top of the substrate; the ground ends at y = −27.525 with the crescent slot cut; FR-4 is εr 4.4.

## Exporting for the report
- S11: right-click the S1,1 plot → Export → ASCII, then use **Import CST S11 result** in the app's CST Studio tab to overlay it on the openEMS curve.
- Patterns: Farfields → 1D polar plots at φ = 0° and φ = 90°, matching the openEMS figures.
