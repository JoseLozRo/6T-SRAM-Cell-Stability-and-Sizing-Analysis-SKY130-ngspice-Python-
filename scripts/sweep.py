"""Sweep cell ratio (beta) or VDD for the 6T SRAM half-cell and extract hold/read SNM.

Usage (from the sram_project folder):
    python sweep.py beta
    python sweep.py vdd
Edit NGSPICE below if your path differs.
"""
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from snm import snm_from_vtc

HERE = Path(__file__).parent
NGSPICE = r"C:\Users\Jose\Downloads\ngspice-47_64\Spice64\bin\ngspice_con.exe"
BASE = (HERE / "sram_half_cell.cir").read_text()
WAC = 0.42  # access width stays fixed; beta = WPD / WAC


def run_case(tag, vdd, wpd):
    txt = BASE
    txt = re.sub(r"\.param VDD=[\d.]+", f".param VDD={vdd}", txt)
    txt = re.sub(r"\.param WPD=[\d.]+", f".param WPD={wpd}", txt)
    txt = txt.replace("alter vwl dc = 1.8", f"alter vwl dc = {vdd}")
    txt = txt.replace("snm_hold.txt", f"snm_hold_{tag}.txt")
    txt = txt.replace("snm_read.txt", f"snm_read_{tag}.txt")
    cir = HERE / f"sweep_{tag}.cir"
    cir.write_text(txt)
    subprocess.run([NGSPICE, "-b", "-o", f"sweep_{tag}.log", cir.name],
                   cwd=HERE, check=True)
    out = []
    for mode in ("hold", "read"):
        d = np.loadtxt(HERE / f"snm_{mode}_{tag}.txt")
        out.append(snm_from_vtc(d[:, 0], d[:, 1])[0])
    return out


def main(kind):
    rows = []
    if kind == "beta":
        xs = [1.0, 1.5, 2.0, 3.0, 4.0]
        for b in xs:
            h, r = run_case(f"b{b}", 1.8, round(b * WAC, 3))
            rows.append((b, h, r))
            print(f"beta={b}: hold {h*1000:.0f} mV, read {r*1000:.0f} mV")
        xl = "cell ratio beta = W_PD / W_AC"
    else:
        xs = [1.0, 1.2, 1.4, 1.6, 1.8]
        for v in xs:
            h, r = run_case(f"v{v}", v, 0.84)
            rows.append((v, h, r))
            print(f"VDD={v}: hold {h*1000:.0f} mV, read {r*1000:.0f} mV")
        xl = "VDD (V)"
    arr = np.array(rows)
    np.savetxt(HERE / f"sweep_{kind}.csv", arr, delimiter=",",
               header=f"{kind},hold_snm_V,read_snm_V", comments="")
    plt.figure(figsize=(5.5, 4))
    plt.plot(arr[:, 0], arr[:, 1] * 1000, "o-", label="hold SNM")
    plt.plot(arr[:, 0], arr[:, 2] * 1000, "s-", label="read SNM")
    plt.xlabel(xl)
    plt.ylabel("SNM (mV)")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(HERE / f"snm_vs_{kind}.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "beta")
