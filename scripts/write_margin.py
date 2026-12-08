"""Write margin of the 6T SRAM cell (bitline-sweep method) vs access-transistor width.

Method: full 6T cell, WL = VDD, BLB = VDD, cell starts storing Q=1.
Sweep BL from VDD down to 0 V. The BL voltage where Q falls below QB is the
write-trip voltage. Write margin = V_trip itself: the BL voltage at which the cell flips
during the downward sweep. Higher V_trip = the cell flips earlier = easier to write.
If the cell never flips down to BL = 0, the cell is NOT writable.

Also computes read SNM for the same sizes, so you can see the read/write trade-off.

Usage (from the sram_project folder):   python write_margin.py
Needs: snm.py, sweep.py, sram_half_cell.cir, sky130_18v_tt.spice in the same folder.
"""
import re
import subprocess
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from snm import snm_from_vtc
from sweep import NGSPICE

HERE = Path(__file__).parent
VDD = 1.8
L = 0.15
WPU, WPD = 0.42, 0.84
WAC_LIST = [0.42, 0.50, 0.60, 0.70, 0.84]

NETLIST = """* 6T SRAM full cell: write-trip sweep, SKY130 tt
.include "sky130_18v_tt.spice"
Vdd  vdd 0 {vdd}
Vwl  wl  0 {vdd}
Vblb blb 0 {vdd}
Vbl  bl  0 {vdd}
* left inverter: output Q, input QB
XMpu1 q  qb vdd vdd sky130_fd_pr__pfet_01v8 w={wpu} l={l}
XMpd1 q  qb 0   0   sky130_fd_pr__nfet_01v8 w={wpd} l={l}
XMac1 bl  wl q  0   sky130_fd_pr__nfet_01v8 w={wac} l={l}
* right inverter: output QB, input Q
XMpu2 qb q  vdd vdd sky130_fd_pr__pfet_01v8 w={wpu} l={l}
XMpd2 qb q  0   0   sky130_fd_pr__nfet_01v8 w={wpd} l={l}
XMac2 blb wl qb 0   sky130_fd_pr__nfet_01v8 w={wac} l={l}
.nodeset v(q)={vdd} v(qb)=0
.dc Vbl {vdd} 0 -0.005
.control
run
wrdata {out} v(q) v(qb)
quit
.endc
.end
"""


def trip_voltage(vbl, q, qb):
    """BL voltage where Q first drops below QB (linear interpolation), or None."""
    d = q - qb
    idx = np.where(d < 0)[0]
    if len(idx) == 0:
        return None
    i = idx[0]
    if i == 0:
        return vbl[0]
    x0, x1, y0, y1 = vbl[i - 1], vbl[i], d[i - 1], d[i]
    return x0 + (0 - y0) * (x1 - x0) / (y1 - y0)


def ngspice(cir):
    subprocess.run([NGSPICE, "-b", "-o", cir.with_suffix(".log").name, cir.name],
                   cwd=HERE, check=True)


def write_margin(wac):
    tag = f"w{wac}"
    out = f"write_{tag}.txt"
    cir = HERE / f"write_{tag}.cir"
    cir.write_text(NETLIST.format(vdd=VDD, l=L, wpu=WPU, wpd=WPD, wac=wac, out=out))
    ngspice(cir)
    d = np.loadtxt(HERE / out)
    vbl, q, qb = d[:, 0], d[:, 1], d[:, 3]   # wrdata: (x, q, x, qb)
    vt = trip_voltage(vbl, q, qb)
    return (None if vt is None else vt), vt


def read_snm(wac):
    tag = f"r{wac}"
    txt = (HERE / "sram_half_cell.cir").read_text()
    txt = re.sub(r"\.param WAC=[\d.]+", f".param WAC={wac}", txt)
    txt = txt.replace("snm_read.txt", f"snm_read_{tag}.txt")
    txt = txt.replace("snm_hold.txt", f"snm_hold_{tag}.txt")
    cir = HERE / f"readsnm_{tag}.cir"
    cir.write_text(txt)
    ngspice(cir)
    d = np.loadtxt(HERE / f"snm_read_{tag}.txt")
    return snm_from_vtc(d[:, 0], d[:, 1])[0]


def self_test():
    v = np.linspace(1.8, 0, 361)
    q = np.where(v > 0.6, 1.8, 0.0)       # fake cell that flips at BL = 0.6 V
    qb = 1.8 - q
    t = trip_voltage(v, q, qb)
    assert abs(t - 0.6) < 0.01, t
    assert trip_voltage(v, np.full_like(v, 1.8), np.zeros_like(v)) is None
    print("self-test OK (trip-voltage finder)")


def main():
    self_test()
    rows = []
    for wac in WAC_LIST:
        wm, vt = write_margin(wac)
        rs = read_snm(wac)
        beta, gamma = WPD / wac, WPU / wac
        if wm is None:
            print(f"WAC={wac}: beta={beta:.2f} gamma={gamma:.2f}  WRITE FAILS (never flips), read SNM {rs*1000:.0f} mV")
            rows.append((wac, beta, gamma, np.nan, rs))
        else:
            print(f"WAC={wac}: beta={beta:.2f} gamma={gamma:.2f}  trip BL={vt:.3f} V, write margin {wm*1000:.0f} mV, read SNM {rs*1000:.0f} mV")
            rows.append((wac, beta, gamma, wm, rs))
    arr = np.array(rows)
    np.savetxt(HERE / "write_margin.csv", arr, delimiter=",",
               header="wac_um,beta,gamma,write_margin_V,read_snm_V", comments="")
    plt.figure(figsize=(5.5, 4))
    plt.plot(arr[:, 0], arr[:, 3] * 1000, "o-", label="write margin (V_trip)")
    plt.plot(arr[:, 0], arr[:, 4] * 1000, "s-", label="read SNM")
    plt.xlabel("access transistor width W_AC (um)")
    plt.ylabel("margin (mV)")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(HERE / "write_vs_read.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
