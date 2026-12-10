# Builds Scale_Assumptions_and_References_Kolam.docx (python-docx). Usage: python docs_build_scale_document.py
from docx import Document
from docx.shared import Pt, Cm
doc = Document()
for s in doc.sections:
    s.left_margin = s.right_margin = Cm(2.2)
doc.styles["Normal"].font.name = "Calibri"; doc.styles["Normal"].font.size = Pt(10.5)
def T(header, rows, widths):
    t = doc.add_table(rows=1, cols=len(header)); t.style = "Table Grid"
    for i, h in enumerate(header):
        c = t.rows[0].cells[i]; c.text = ""; r = c.paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(9.5)
    for row in rows:
        cells = t.add_row().cells
        for i, v in enumerate(row):
            cells[i].text = ""; cells[i].paragraphs[0].add_run(str(v)).font.size = Pt(9.5)
    for row in t.rows:
        for i, w in enumerate(widths): row.cells[i].width = Cm(w)
    doc.add_paragraph()
def P(t): doc.add_paragraph(t)

doc.add_heading("Kolam-Knot Antenna: Scale Values, Assumptions and References", 1)
P("Purpose: the guide's sample gives parameter names but no numbers. This note sets out the scale values we can "
  "justify from standard practice and published sources, gives the values of the V2 guide layout verified by simulation, and lists "
  "every assumption and reference.")

doc.add_heading("1. Fixed inputs (from standards and the client brief)", 2)
T(["Item", "Value used", "Basis / source"], [
    ["Operating band", "2.400 - 2.4835 GHz (centre 2.4418 GHz)", "ISM band limits in ITU-R allocation and Wi-Fi/Bluetooth/Zigbee use; see references R1-R3"],
    ["Required -10 dB bandwidth", "83.5 MHz minimum", "Band width of the ISM band itself (2.4835 - 2.400 GHz)"],
    ["Substrate", "FR-4, er = 4.4, tan d = 0.02, h = 1.6 mm", "Common FR-4 values and the project brief; R4 uses er 4.3 at 1.6 mm, close enough to validate the equations"],
    ["Board", "73.04 x 73.04 mm", "Board size of K24, kept for V2; both simulated on it"],
    ["Feed", "50 ohm microstrip", "Standard RF system impedance"],
], [4, 5.5, 7.5])

doc.add_heading("2. Standard reference patch (textbook equations)", 2)
P("The rectangular patch equations used are the standard transmission-line model (Balanis, Antenna Theory, as "
  "reproduced in R5 and R6): width W, effective permittivity, length extension dL, and physical length L. "
  "Computed at 2.44 GHz on our FR-4 substrate:")
T(["Quantity", "Result", "Note"], [
    ["Patch width W", "37.39 mm", "W = c/(2f) x sqrt(2/(er+1))"],
    ["Effective permittivity", "4.082", "from er and W/h"],
    ["Length extension dL", "0.739 mm", "from the empirical dL/h relation"],
    ["Patch length L", "28.93 mm", "L = c/(2f sqrt(eff)) - 2dL"],
    ["50 ohm feed width", "3.08 mm", "Hammerstad impedance approximation for er 4.4, h 1.6 mm"],
], [4.5, 3, 9.5])
P("Interpretation: a plain rectangular patch at this frequency needs about 37 x 29 mm, roughly 40% of the board "
  "width. The knot design fits a 73 mm board because the radiating path is folded into the loops. The "
  "patch equations therefore give a size comparison, not the knot dimensions.")

doc.add_heading("3. Scale values adopted for the guide's V2 layout", 2)
P("The guide's figure has the parameter names below but no numbers. The geometry was defined from these names "
  "(kolam_v2.py: four alpha-loop lobes, double bands, woven crossings, fourfold rotational symmetry, knot rotated "
  "-5.66 deg so the rings, feed and DGS lie on the board centre lines) and the values were found by "
  "simulation-driven tuning to the 2.4 GHz ISM band, then verified on a fine 0.25 mm mesh in openEMS. Each value is "
  "therefore a design result, not a copy of the figure (which is marked Not to Scale).")
T(["Guide symbol", "Value (mm)", "Meaning / how it was set", "Verified?"], [
    ["Wsub = Lsub", "73.039", "Board size kept from K24 (verified board)", "Yes: V2 fine-mesh simulation"],
    ["h (substrate)", "1.6", "Standard FR-4 thickness", "Yes"],
    ["Wf (feed)", "5.000", "Feed width tuned for the 50 ohm port (short feed is part of the match; not the 3.08 mm textbook line)", "Yes: Zin 48.0 +7.8j ohm at 2.44 GHz"],
    ["Lf (feed length)", "6.364", "From the board edge to the bottom lobe on the board centre line", "Yes: part of the simulated model"],
    ["Wtrace", "2.388", "Radiator trace width (tuned)", "Yes"],
    ["Rcurve", "8.750", "Centreline radius of each ring lobe (tuned); ring centres at +/-21.405 on the axes", "Yes"],
    ["s_band (added)", "2.988", "Pitch of the two strands of each double band; gap 0.60 mm (min 0.5 mm for etching)", "Yes"],
    ["gcouple", "0.823", "Gap at every woven crossing and open strand end (min 0.5 mm)", "Yes"],
    ["Lcenter", "10.250", "Central aperture, vertex to vertex between inner strand edges", "Yes"],
    ["Rdgs", "10.000", "DGS crescent radius (concentric with the ring above it)", "Yes"],
    ["Wslot", "3.500", "DGS crescent width", "Yes"],
    ["Ldgs", "12.000", "Central concave DGS diamond, tip to tip", "Present only in the full-ground variant"],
    ["dgs_offset (added)", "0.000", "Crescent centres relative to the ring centres", "Yes"],
    ["L_gnd (added)", "13.000", "Partial ground length from the feed edge (0 = full ground)", "Yes"],
], [3.2, 2.2, 7.6, 4])

doc.add_heading("4. Verification and open differences", 2)
B = doc.add_paragraph
B("Patch equations agree with published 2.4 GHz FR-4 designs (R5, R6): the 37-39 mm patch widths in those sources are consistent with our 37.4 mm result.")
B("V2 guide layout meets the ISM requirement in simulation (openEMS, 0.25 mm mesh): -10 dB band 2.287-2.712 GHz (425 MHz, covering the 83.5 MHz needed with wide margin); worst S11 inside 2.400-2.4835 GHz -17.1 dB; S11 -21.8 dB at 2.44 GHz; best -33.4 dB at 2.497 GHz; realized gain 2.2-2.4 dBi; radiation efficiency about 91%. Tolerance check (0.5 mm mesh): all 6 variants cover the band, worst -21.9 dB.")
B("Ground choice: the guide's panel (b) shows a full ground. With a full ground the same radiator reaches only -3.5 dB (no -10 dB band), and larger full-ground DGS slots gave only about 35 MHz of bandwidth. The final design therefore uses a partial ground (L_gnd 13.0 mm), as K24 did; only the bottom DGS crescent lies under it. The full-ground version is kept as a comparison (CST macro and DXF).")
B("Feed width: Wf 5.0 mm differs from the textbook 50 ohm line (3.08 mm) because the feed is only 6.4 mm long and acts as part of the matching network; the simulated input impedance near 50 ohm is the verification.")
B("The figure's exact strand positions cannot be measured (Not to Scale, inconsistent crossings). The layout reproduces its topology and features; the dimensions above are the defined and verified values.")
B("CST cross-check: run cst/kolam_V2_guide.bas in CST and compare S11 (pending; needs a CST licence).")
B("Previous design K24 (for reference): -10 dB band 2.342-2.540 GHz, S11 -41.3 dB at 2.413 GHz, Wf 2.031 mm, L_gnd 8.995 mm.")

doc.add_heading("5. References", 2)
refs = [
 "R1. ISM radio band overview, including 2.4 GHz allocation: https://en.wikipedia.org/wiki/2.4GHz",
 "R2. Standard WLAN channels and the 2.4000-2.4835 GHz band limits: https://sbprojects.net/knowledge/tables/wlan.php",
 "R3. ISM band limits for 2.4 GHz (2400-2483.5 MHz) and Bluetooth/Zigbee use: https://www.rfcafe.com/references/ai/electronics-technology-principles/ism-industrial-scientific-medical-frequency-bands-ai.htm",
 "R4. FR-4 patch example at 2.4 GHz with er 4.3 and h 1.6 mm (MathWorks): https://www.mathworks.com/help/antenna/ug/impedance-analysis-of-2-by-2-patch-array.html",
 "R5. Patch width and effective-permittivity equations, Balanis reference: https://www.ece.mcmaster.ca/faculty/nikolova/antenna_dload/current_lectures/L21_Mstrip2.pdf",
 "R6. Rectangular patch at 2.4 GHz, design equations and dimensions (student report): https://www.slideshare.net/JoshuaLaPlant1/reportp3edited",
 "R7. Rectangular patch at 2.4 GHz on FR-4 with DGS, CST simulation: https://ir.uitm.edu.my/37188/1/37188.pdf",
 "R8. DGS for bandwidth enhancement at 2.4 GHz (conventional 76 MHz vs 290 MHz with DGS): https://issuu.com/ijraset/docs/32979",
 "R9. Crescent-slot patch with DGS for broad bandwidth: https://doaj.org/article/417ce77b4ba441a085828134b5deca49",
 "R10. DGS 2.4 GHz rectangular patch, size reduction 60%: https://ir.uitm.edu.my/38034/1/38034.pdf",
]
for r in refs: doc.add_paragraph(r)
P("Note on sources: R6, R7, R8 and R10 are student reports or conference-style papers, not peer-reviewed journal articles. "
  "The equations in R5 are the standard textbook model. Before submission, cite the original textbook (C. A. Balanis, "
  "Antenna Theory) and the journal papers for the DGS results, and check each link.")
doc.save("Scale_Assumptions_and_References_Kolam.docx")
print("saved")
