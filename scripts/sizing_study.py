"""Sizing study: pull-down (WPD) and access (WAC) widths vs worst-case read and write margin.

For each (WPD, WAC) pair it measures, WITHOUT mismatch:
    read SNM at the worst read condition   (sf, 125 C)
    write margin at the worst write condition (fs, 125 C)
    both at tt, 27 C for reference
Pull-up width stays WPU. 'total W' is a rough area proxy (sum of the six widths).

Usage (from the sram_project folder, after corners.py created the corner include files):
    python sizing_study.py
    python sizing_study.py --dry     # write netlists only
    python sizing_study.py --show    # also open the plot window
Then shortlist 2-3 sizes and run mismatch on them, e.g.
    python montecarlo.py --n 200 --corner sf --temp 125 --wpd 1.0 --wac 0.5
"""
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from snm import snm_from_vtc
import write_margin as wm

HERE = Path(__file__).parent
INC_TT = '.include "sky130_18v_tt.spice"'
WPU = 0.42
WPD_LIST = [0.84, 1.00, 1.20]
WAC_LIST = [0.42, 0.50, 0.60, 0.70]
READ_COND = ("sf", 125)     # worst read condition measured earlier
WRITE_COND = ("fs", 125)    # worst write condition measured earlier
DRY = "--dry" in sys.argv


def with_corner(txt, c, t):
    return txt.replace(INC_TT, f'.include "sky130_18v_{c}.spice"\n.temp {t}')


def read_snm(c, t, wpd, wac):
    txt = (HERE / "sram_half_cell.cir").read_text()
    txt = re.sub(r"\.param WPD=[\d.]+", f".param WPD={wpd}", txt)
    txt = re.sub(r"\.param WAC=[\d.]+", f".param WAC={wac}", txt)
    txt = txt.replace("snm_hold.txt", "sz_hold.txt").replace("snm_read.txt", "sz_read.txt")
    cir = HERE / "sz_half.cir"
    cir.write_text(with_corner(txt, c, t))
    if DRY:
        return np.nan
    wm.ngspice(cir)
    d = np.loadtxt(HERE / "sz_read.txt")
    return snm_from_vtc(d[:, 0], d[:, 1])[0]


def write_margin(c, t, wpd, wac):
    txt = wm.NETLIST.format(vdd=wm.VDD, l=wm.L, wpu=WPU, wpd=wpd, wac=wac, out="sz_wr.txt")
    cir = HERE / "sz_wr.cir"
    cir.write_text(with_corner(txt, c, t))
    if DRY:
        return np.nan
    wm.ngspice(cir)
    d = np.loadtxt(HERE / "sz_wr.txt")
    vt = wm.trip_voltage(d[:, 0], d[:, 1], d[:, 3])
    return np.nan if vt is None else vt


def main():
    for c in {"tt", READ_COND[0], WRITE_COND[0]}:
        if not (HERE / f"sky130_18v_{c}.spice").exists():
            raise SystemExit(f"missing sky130_18v_{c}.spice - run corners.py first")
    rows = []
    print(" WPD   WAC  beta  gamma totalW | tt: read write | worst: read(sf,125) write(fs,125)  min")
    for wpd in WPD_LIST:
        for wac in WAC_LIST:
            r_tt = read_snm("tt", 27, wpd, wac)
            w_tt = write_margin("tt", 27, wpd, wac)
            r_w = read_snm(*READ_COND, wpd, wac)
            w_w = write_margin(*WRITE_COND, wpd, wac)
            tot = 2 * (WPU + wpd + wac)
            rows.append((wpd, wac, wpd / wac, WPU / wac, tot, r_tt, w_tt, r_w, w_w))
            print(f"{wpd:5.2f} {wac:5.2f} {wpd/wac:5.2f} {WPU/wac:5.2f} {tot:6.2f} | "
                  f"{r_tt*1000:6.0f} {w_tt*1000:6.0f} | {r_w*1000:9.0f} {w_w*1000:12.0f}  {min(r_w, w_w)*1000:5.0f}")
    if DRY:
        print("dry run: wrote sz_half.cir and sz_wr.cir")
        return
    arr = np.array(rows)
    np.savetxt(HERE / "sizing_study.csv", arr, delimiter=",", comments="",
               header="wpd,wac,beta,gamma,total_w,read_tt_V,write_tt_V,read_sf125_V,write_fs125_V")
    best = arr[np.argmax(np.minimum(arr[:, 7], arr[:, 8]))]
    print(f"\nbest worst-case balance: WPD {best[0]}, WAC {best[1]}  "
          f"(read {best[7]*1000:.0f} mV, write {best[8]*1000:.0f} mV, total W {best[4]:.2f} um)")
    fig, ax = plt.subplots(figsize=(6, 4.6))
    sc = ax.scatter(arr[:, 7] * 1000, arr[:, 8] * 1000, c=arr[:, 4], cmap="viridis")
    for r in arr:
        ax.annotate(f"{r[0]:g}/{r[1]:g}", (r[7] * 1000, r[8] * 1000), fontsize=7,
                    xytext=(3, 3), textcoords="offset points")
    base = arr[(arr[:, 0] == 0.84) & (arr[:, 1] == 0.42)]
    if len(base):
        ax.scatter(base[:, 7] * 1000, base[:, 8] * 1000, s=140, facecolors="none", edgecolors="k")
    fig.colorbar(sc, label="total width (um), area proxy")
    ax.set_xlabel("read SNM at sf, 125 C (mV)")
    ax.set_ylabel("write margin at fs, 125 C (mV)")
    ax.set_title("Sizing study: labels are WPD/WAC (um); circle = current design")
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(HERE / "sizing_study.png", dpi=150)
    if "--show" in sys.argv:
        plt.show()


if __name__ == "__main__":
    main()
