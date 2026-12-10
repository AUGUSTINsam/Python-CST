"""The final 2.4 GHz ISM design (K24): the single source of truth for all scripts and the app.

K24 = optimized design L2_3 (trust-region AI optimization, opt24_local.py) scaled by 1.0297 so the band is centred
on the ISM band after fine-mesh verification (0.5 mm optimization mesh -> 0.25/0.22 mm verification mesh).
"""
NAME = "K24"
ISM = (2.400, 2.4835)  # GHz: Wi-Fi 802.11b/g/n, Bluetooth / BLE, Zigbee (IEEE 802.15.4)

PARAMS = {  # mm
    "W_sub": 73.039, "L_sub": 73.039, "h_sub": 1.6,
    "L_center": 14.7532, "R_curve": 8.5571, "W_trace": 1.588, "g_couple": 0.673,
    "W_f": 2.0307, "L_gnd": 8.995,
    "R_dgs": 11.98, "W_slot": 4.022, "dgs_offset": 4.022, "L_dgs": 15.916,
}
FULL_GROUND = {**PARAMS, "L_gnd": 0.0}       # same radiator with the client's full ground (stages 2-4)
FF = (2.40, 2.44, 2.48)                     # far-field frequencies (band edges and centre), GHz
SIM = dict(fmin=1.5, fmax=3.5)


def sets(d=PARAMS):
    return [f"{k}={v}" for k, v in d.items()]
