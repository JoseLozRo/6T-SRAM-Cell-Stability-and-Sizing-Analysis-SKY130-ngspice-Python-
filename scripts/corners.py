"""Hold SNM, read SNM and write margin across process corners and temperatures.

Usage (from the sram_project folder):
    python corners.py          # runs 5 corners x 3 temperatures = 15 cases
    python corners.py --dry    # only writes the netlists, does not run ngspice

Needs: snm.py, sweep.py, write_margin.py, sram_half_cell.cir, sky130_18v_tt.spice.
It builds sky130_18v_<corner>.spice from your tt include file by swapping
'__tt.corner' for '__<corner>.corner', and reports any corner file it cannot find.
"""
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from snm import snm_from_vtc
import write_margin as wm

HERE = Path(__file__).parent
CORNERS = ["tt", "ss", "ff", "sf", "fs"]   # sf = slow NMOS / fast PMOS, fs = the reverse
TEMPS = [-40, 27, 125]
WAC = 0.42
INC_TT = '.include "sky130_18v_tt.spice"'
DRY = "--dry" in sys.argv


def make_include(c):
    txt = (HERE / "sky130_18v_tt.spice").read_text().replace("__tt.corner", f"__{c}.corner")
    (HERE / f"sky130_18v_{c}.spice").write_text(txt)
    missing = []
    for m in re.finditer(r'^\s*\.include\s+"?([^"\s]+)"?', txt, re.M):
        p = m.group(1)
        if "corner.spice" in p and "mismatch" not in p and not Path(p).exists():
            missing.append(p)
    return missing


def with_corner(netlist, c, t):
    return netlist.replace(INC_TT, f'.include "sky130_18v_{c}.spice"\n.temp {t}')


def one_case(c, t):
    tag = f"{c}_{t}"
    half = (HERE / "sram_half_cell.cir").read_text()
    half = with_corner(half, c, t)
    half = half.replace("snm_hold.txt", f"snm_hold_{tag}.txt").replace("snm_read.txt", f"snm_read_{tag}.txt")
    cir_h = HERE / f"corner_half_{tag}.cir"
    cir_h.write_text(half)

    full = wm.NETLIST.format(vdd=wm.VDD, l=wm.L, wpu=wm.WPU, wpd=wm.WPD, wac=WAC, out=f"write_{tag}.txt")
    full = with_corner(full, c, t)
    cir_w = HERE / f"corner_write_{tag}.cir"
    cir_w.write_text(full)
    if DRY:
        return None
    wm.ngspice(cir_h)
    wm.ngspice(cir_w)
    h = np.loadtxt(HERE / f"snm_hold_{tag}.txt")
    r = np.loadtxt(HERE / f"snm_read_{tag}.txt")
    w = np.loadtxt(HERE / f"write_{tag}.txt")
    hold = snm_from_vtc(h[:, 0], h[:, 1])[0]
    read = snm_from_vtc(r[:, 0], r[:, 1])[0]
    vt = wm.trip_voltage(w[:, 0], w[:, 1], w[:, 3])
    return hold, read, (np.nan if vt is None else vt)


def main():
    rows = []
    for c in CORNERS:
        missing = make_include(c)
        if missing:
            print(f"corner {c}: missing model file(s), skipping:")
            for p in missing:
                print("   ", p)
            continue
        for t in TEMPS:
            try:
                res = one_case(c, t)
            except Exception as e:           # keep going, record the failure
                print(f"{c} {t} C: FAILED ({e})")
                res = (np.nan, np.nan, np.nan)
            if res is None:
                continue
            hold, read, wmg = res
            rows.append((c, t, hold, read, wmg))
            print(f"{c} {t:>4} C: hold {hold*1000:5.0f} mV, read {read*1000:5.0f} mV, write {wmg*1000:5.0f} mV")
    if DRY or not rows:
        print("dry run done" if DRY else "no results")
        return
    with open(HERE / "corners.csv", "w") as f:
        f.write("corner,temp_C,hold_snm_V,read_snm_V,write_margin_V\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]},{r[2]:.4f},{r[3]:.4f},{r[4]:.4f}\n")
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.8), sharex=True)
    names = [c for c in CORNERS if any(r[0] == c for r in rows)]
    for t, mk in zip(TEMPS, ["o", "s", "^"]):
        for a, idx, ttl in zip(ax, (3, 4), ("read SNM", "write margin")):
            ys = [next((r[idx] for r in rows if r[0] == c and r[1] == t), np.nan) * 1000 for c in names]
            a.plot(names, ys, marker=mk, label=f"{t} C")
            a.set_title(ttl)
            a.set_xlabel("process corner")
            a.set_ylabel("mV")
            a.grid(alpha=0.3)
    ax[0].legend()
    plt.tight_layout()
    plt.savefig(HERE / "corners.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
