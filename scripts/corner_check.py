"""Which corner is really fast or slow? Prints NMOS and PMOS drive current per corner.

Run from the sram_project folder AFTER corners.py has created sky130_18v_<corner>.spice:
    python corner_check.py
Reads: |Id| per micron of width at |Vgs| = |Vds| = 1.8 V, 27 C, L = 0.15 um.
"""
import subprocess
from pathlib import Path

import numpy as np

from sweep import NGSPICE

HERE = Path(__file__).parent
CORNERS = ["tt", "ss", "ff", "sf", "fs"]

NMOS = """* NMOS drive current
.include "sky130_18v_{c}.spice"
.temp 27
Vd d 0 1.8
Vg g 0 1.8
XM d g 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
.dc Vd 1.8 1.8 1
.control
run
wrdata chk_n_{c}.txt i(Vd)
quit
.endc
.end
"""

PMOS = """* PMOS drive current
.include "sky130_18v_{c}.spice"
.temp 27
Vs s 0 1.8
Vg g 0 0
Vd d 0 0
XM d g s s sky130_fd_pr__pfet_01v8 w=1 l=0.15
.dc Vd 0 0 1
.control
run
wrdata chk_p_{c}.txt i(Vd)
quit
.endc
.end
"""


def current(kind, tmpl, c):
    cir = HERE / f"chk_{kind}_{c}.cir"
    cir.write_text(tmpl.format(c=c))
    subprocess.run([NGSPICE, "-b", "-o", f"chk_{kind}_{c}.log", cir.name], cwd=HERE, check=True)
    d = np.atleast_2d(np.loadtxt(HERE / f"chk_{kind}_{c}.txt"))
    return abs(d[0, 1]) * 1e6   # uA per um of width


print("corner   NMOS Id (uA/um)   PMOS Id (uA/um)")
for c in CORNERS:
    if not (HERE / f"sky130_18v_{c}.spice").exists():
        print(f"{c}: missing sky130_18v_{c}.spice (run corners.py first)")
        continue
    try:
        print(f"{c:>4}   {current('n', NMOS, c):>12.1f}   {current('p', PMOS, c):>14.1f}")
    except Exception as e:
        print(f"{c:>4}   FAILED ({e})")
