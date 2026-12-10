"""Starting dimensions for the Kolam-Knot Coupled Resonator Antenna (V2).

Assumed until the client confirms: f0 = 2.4 GHz, FR-4 (er = 4.4, tan d = 0.02), h = 1.6 mm, 35 um copper.
Usage: python3 design_calc.py [f0_GHz]
"""
import math
import sys

C0 = 299_792_458.0


def circular_patch_radius(f0, er, h):
    """Balanis closed form for the physical radius a of a circular patch (TM11 mode). SI units."""
    h_cm = h * 100
    F = 8.791e9 / (f0 * math.sqrt(er))          # cm
    a_cm = F / math.sqrt(1 + (2 * h_cm) / (math.pi * er * F) * (math.log(math.pi * F / (2 * h_cm)) + 1.7726))
    return a_cm / 100


def microstrip_eeff(w, h, er):
    """Hammerstad effective permittivity."""
    u = w / h
    if u <= 1:
        return (er + 1) / 2 + (er - 1) / 2 * ((1 + 12 / u) ** -0.5 + 0.04 * (1 - u) ** 2)
    return (er + 1) / 2 + (er - 1) / 2 * (1 + 12 / u) ** -0.5


def microstrip_z0(w, h, er):
    u = w / h
    e = microstrip_eeff(w, h, er)
    if u <= 1:
        return 60 / math.sqrt(e) * math.log(8 / u + u / 4)
    return 120 * math.pi / (math.sqrt(e) * (u + 1.393 + 0.667 * math.log(u + 1.444)))


def width_for_z0(z0, h, er):
    lo, hi = 0.01e-3, 20e-3
    for _ in range(100):
        mid = (lo + hi) / 2
        if microstrip_z0(mid, h, er) > z0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def main():
    f0 = float(sys.argv[1]) * 1e9 if len(sys.argv) > 1 else 2.4e9
    er, h = 4.4, 1.6e-3
    lam0 = C0 / f0

    a = circular_patch_radius(f0, er, h)
    wf = width_for_z0(50, h, er)
    eeff_f = microstrip_eeff(wf, h, er)
    lg_feed = lam0 / math.sqrt(eeff_f)

    w_trace = 1.5e-3
    eeff_t = microstrip_eeff(w_trace, h, er)
    lg_trace = lam0 / math.sqrt(eeff_t)

    print(f"Design frequency            : {f0/1e9:.3f} GHz  (free-space wavelength {lam0*1e3:.1f} mm)")
    print(f"Substrate                   : FR-4, er = {er}, h = {h*1e3:.2f} mm")
    print("--- Stage 1: reference circular patch ---")
    print(f"Patch radius a              : {a*1e3:.2f} mm  (diameter {2*a*1e3:.2f} mm)")
    print(f"Patch area                  : {math.pi*a*a*1e6:.0f} mm^2")
    print("--- Feed ---")
    print(f"50-ohm line width W_f       : {wf*1e3:.2f} mm  (check Z0 = {microstrip_z0(wf, h, er):.1f} ohm)")
    print(f"Guided wavelength (feed)    : {lg_feed*1e3:.1f} mm, quarter-wave = {lg_feed/4*1e3:.1f} mm")
    print("--- Kolam trace resonators (W_trace = 1.5 mm) ---")
    print(f"Trace Z0                    : {microstrip_z0(w_trace, h, er):.1f} ohm, eeff = {eeff_t:.2f}")
    print(f"Guided wavelength (trace)   : {lg_trace*1e3:.1f} mm")
    print(f"Half-wave resonator length  : {lg_trace/2*1e3:.1f} mm  (target length of each coupled arm)")
    print(f"Full-wave loop length       : {lg_trace*1e3:.1f} mm  (target perimeter of the continuous kolam path)")
    print(f"Suggested substrate size    : {lam0*0.36*1e3:.0f} x {lam0*0.36*1e3:.0f} mm  (about 0.36 lambda0, to be optimized)")


if __name__ == "__main__":
    main()
