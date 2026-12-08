"""Monte Carlo of 6T SRAM read SNM and write margin with per-transistor Vth mismatch.

Why gate-offset sources: the SKY130 model draws mismatch from ONE global parameter
(vth0_slope_spectre), so in ngspice every NMOS would get the same shift. Instead we put a
DC source in series with each transistor gate whose value is a Gaussian with
    sigma = A_VT / sqrt(W * L)          (W, L in um; A_VT = vth0_slope from the mismatch file)
A gate shift of d is, to first order, the same as a threshold shift of d.
LIMITS: Vth mismatch only (not tox, voff ...); Gaussian assumption; tt include by default.

Usage (from the sram_project folder):
    python montecarlo.py --n 20            # short timing run first
    python montecarlo.py --n 200
    python montecarlo.py --n 200 --corner sf --temp 125     # a worst-case read condition
    python montecarlo.py --dry             # write one sample's netlists, do not run ngspice
Needs corners.py to have created sky130_18v_<corner>.spice for non-tt corners.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

import write_margin as wm

HERE = Path(__file__).parent
VDD, L = 1.8, 0.15
WPU, WPD, WAC = 0.42, 0.84, 0.42
S2 = np.sqrt(2)

HALF = """* 6T SRAM, two half-cells with independent Vth mismatch (gate-offset sources)
.include "sky130_18v_{c}.spice"
.temp {t}
Vdd vdd 0 {vdd}
Vin in 0 0
Vbl bl 0 {vdd}
Vwl wl 0 0
{devs}
.dc Vin 0 {vdd} 0.005
.control
alter vwl dc = 0
run
wrdata mc_half_hold.txt v(outa) v(outb)
alter vwl dc = {vdd}
run
wrdata mc_half_read.txt v(outa) v(outb)
quit
.endc
.end
"""

HALF_DEV = """VoPU{x} in gpu{x} DC {opu}
VoPD{x} in gpd{x} DC {opd}
VoAC{x} wl gac{x} DC {oac}
XMpu{x} out{x} gpu{x} vdd vdd sky130_fd_pr__pfet_01v8 w={wpu} l={l}
XMpd{x} out{x} gpd{x} 0 0 sky130_fd_pr__nfet_01v8 w={wpd} l={l}
XMac{x} bl gac{x} out{x} 0 sky130_fd_pr__nfet_01v8 w={wac} l={l}"""

WRITE = """* 6T SRAM full cell, write-trip sweep, with Vth mismatch (gate-offset sources)
.include "sky130_18v_{c}.spice"
.temp {t}
Vdd  vdd 0 {vdd}
Vwl  wl  0 {vdd}
Vblb blb 0 {vdd}
Vbl  bl  0 {vdd}
VoPU1 qb gpu1 DC {a_pu}
VoPD1 qb gpd1 DC {a_pd}
VoAC1 wl gac1 DC {a_ac}
VoPU2 q  gpu2 DC {b_pu}
VoPD2 q  gpd2 DC {b_pd}
VoAC2 wl gac2 DC {b_ac}
XMpu1 q  gpu1 vdd vdd sky130_fd_pr__pfet_01v8 w={wpu} l={l}
XMpd1 q  gpd1 0   0   sky130_fd_pr__nfet_01v8 w={wpd} l={l}
XMac1 bl  gac1 q  0   sky130_fd_pr__nfet_01v8 w={wac} l={l}
XMpu2 qb gpu2 vdd vdd sky130_fd_pr__pfet_01v8 w={wpu} l={l}
XMpd2 qb gpd2 0   0   sky130_fd_pr__nfet_01v8 w={wpd} l={l}
XMac2 blb gac2 qb 0   sky130_fd_pr__nfet_01v8 w={wac} l={l}
.nodeset v(q)={vdd} v(qb)=0
.dc Vbl {vdd} 0 -0.005
.control
run
wrdata {out} v(q) v(qb)
quit
.endc
.end
"""


def read_avt():
    """A_VT (V*um) for NMOS and PMOS, parsed from the mismatch files your include file points to."""
    txt = (HERE / "sky130_18v_tt.spice").read_text()
    found = {}
    for m in re.finditer(r'^\s*\.include\s+"?([^"\s]+mismatch\.corner\.spice)"?', txt, re.M):
        p = Path(m.group(1))
        body = p.read_text()
        for kind in ("nfet", "pfet"):
            mm = re.search(rf"sky130_fd_pr__{kind}_01v8__vth0_slope\s*=\s*([0-9.eE+-]+)", body)
            if mm:
                found[kind] = float(mm.group(1))
    if "nfet" not in found or "pfet" not in found:
        raise SystemExit(f"could not find vth0_slope for both devices, got {found}")
    return found["nfet"], found["pfet"]


def snm_two(x, fa, fb):
    uA, vA = (x - fa) / S2, (x + fa) / S2
    uB, vB = (fb - x) / S2, (fb + x) / S2
    uB, vB = uB[::-1], vB[::-1]
    lo, hi = max(uA.min(), uB.min()), min(uA.max(), uB.max())
    u = np.linspace(lo, hi, 4000)
    d = np.interp(u, uA, vA) - np.interp(u, uB, vB)
    return min(d.max() / S2, -d.min() / S2)


def self_test():
    from snm import snm_from_vtc
    x = np.linspace(0, VDD, 721)
    f = VDD / 2 * (1 - np.tanh(8 * (x - VDD / 2)))
    s_sym = snm_from_vtc(x, f)[0]
    s_two = snm_two(x, f, f)
    assert abs(s_sym - s_two) < 1e-3, (s_sym, s_two)
    g = VDD / 2 * (1 - np.tanh(8 * (x - VDD / 2 - 0.15)))     # second inverter shifted
    assert snm_two(x, f, g) < s_two, "mismatch must shrink SNM"
    print(f"self-test OK (symmetric {s_sym*1000:.0f} mV, shifted {snm_two(x, f, g)*1000:.0f} mV)")


def devs_text(x, off):
    return HALF_DEV.format(x=x, opu=f"{off[0]:.6f}", opd=f"{off[1]:.6f}", oac=f"{off[2]:.6f}",
                           wpu=WPU, wpd=WPD, wac=WAC, l=L)


def one_sample(off_a, off_b, c, t, dry=False):
    """off_a, off_b = (pu, pd, ac) gate offsets in volts for half A and half B."""
    devs = devs_text("a", off_a) + "\n" + devs_text("b", off_b)
    cir = HERE / "mc_half.cir"
    cir.write_text(HALF.format(c=c, t=t, vdd=VDD, devs=devs))
    w = []
    for k, (a, b) in enumerate([(off_a, off_b), (off_b, off_a)], 1):   # both write directions
        w.append(HERE / f"mc_wr{k}.cir")
        w[-1].write_text(WRITE.format(c=c, t=t, vdd=VDD, wpu=WPU, wpd=WPD, wac=WAC, l=L,
                                      a_pu=a[0], a_pd=a[1], a_ac=a[2],
                                      b_pu=b[0], b_pd=b[1], b_ac=b[2], out=f"mc_wr{k}.txt"))
    if dry:
        return None
    wm.ngspice(cir)
    h = np.loadtxt(HERE / "mc_half_hold.txt")
    r = np.loadtxt(HERE / "mc_half_read.txt")
    hold = snm_two(h[:, 0], h[:, 1], h[:, 3])
    read = snm_two(r[:, 0], r[:, 1], r[:, 3])
    margins = []
    for k, cw in enumerate(w, 1):
        wm.ngspice(cw)
        d = np.loadtxt(HERE / f"mc_wr{k}.txt")
        vt = wm.trip_voltage(d[:, 0], d[:, 1], d[:, 3])
        margins.append(np.nan if vt is None else vt)
    write = np.nan if np.isnan(margins).any() else min(margins)
    return hold, read, write, margins


def main():
    global WPD, WAC
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--corner", default="tt")
    ap.add_argument("--temp", type=float, default=27)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--wpd", type=float, default=0.84)
    ap.add_argument("--wac", type=float, default=0.42)
    a = ap.parse_args()
    WPD, WAC = a.wpd, a.wac
    self_test()
    avt_n, avt_p = read_avt()
    sig = {"pu": avt_p / np.sqrt(WPU * L), "pd": avt_n / np.sqrt(WPD * L), "ac": avt_n / np.sqrt(WAC * L)}
    print(f"sizes (um): WPU {WPU}, WPD {WPD}, WAC {WAC}")
    print(f"A_VT: NMOS {avt_n*1000:.2f} mV*um, PMOS {avt_p*1000:.2f} mV*um")
    print("sigma(Vth) per device [mV]: " + ", ".join(f"{k} {v*1000:.1f}" for k, v in sig.items()))
    rng = np.random.RandomState(a.seed)
    rows = []
    for i in range(1 if a.dry else a.n):
        off = [tuple(rng.normal(0, sig[k]) for k in ("pu", "pd", "ac")) for _ in range(2)]
        res = one_sample(off[0], off[1], a.corner, a.temp, dry=a.dry)
        if res is None:
            print("dry run: wrote mc_half.cir, mc_wr1.cir, mc_wr2.cir")
            return
        hold, read, write, _ = res
        rows.append((hold, read, write))
        if (i + 1) % 10 == 0 or i == 0:
            print(f"sample {i+1}/{a.n}: hold {hold*1000:.0f} mV, read {read*1000:.0f} mV, write {write*1000:.0f} mV")
    arr = np.array(rows)
    tag = f"{a.corner}_{int(a.temp)}" + ("" if (WPD, WAC) == (0.84, 0.42) else f"_pd{WPD}_ac{WAC}")
    np.savetxt(HERE / f"montecarlo_{tag}.csv", arr, delimiter=",",
               header="hold_snm_V,read_snm_V,write_margin_V", comments="")
    print(f"\n{a.n} samples, corner {a.corner}, {a.temp:g} C (Gaussian Vth mismatch only)")
    names = ["hold SNM", "read SNM", "write margin"]
    for j, nm in enumerate(names):
        v = arr[:, j][~np.isnan(arr[:, j])] * 1000
        fails = int(len(arr) - len(v)) + int((v <= 0).sum())
        mu, sd = v.mean(), v.std(ddof=1)
        ks = "  ".join(f"mu-{k}s={mu-k*sd:6.0f}" for k in (3, 4, 5, 6))
        print(f"{nm:>12}: mean {mu:6.0f} mV, sigma {sd:5.1f} mV, min {v.min():6.0f}, fails {fails}   {ks}")
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for a_, j, nm in zip(ax, (1, 2), ("read SNM", "write margin")):
        v = arr[:, j][~np.isnan(arr[:, j])] * 1000
        a_.hist(v, bins=20)
        a_.axvline(v.mean(), color="k", ls="--")
        a_.set_title(f"{nm} ({a.corner}, {a.temp:g} C)")
        a_.set_xlabel("mV")
        a_.set_ylabel("samples")
    plt.tight_layout()
    plt.savefig(HERE / f"montecarlo_{tag}.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
