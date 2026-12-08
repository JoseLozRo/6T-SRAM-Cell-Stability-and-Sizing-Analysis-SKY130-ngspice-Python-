# 6T SRAM Cell Stability and Sizing Analysis (SKY130, ngspice, Python)

A simulation study of a 6-transistor SRAM bitcell on the open-source SkyWater SKY130 process. It measures hold and read static noise margin (SNM) and write margin across process corners, temperature, and random device mismatch, then resizes the cell to improve the worst case.

Everything is scripted: Python writes the netlists, runs ngspice, extracts the margins, and plots the results.

## Results at a glance

Worst cases found by simulation, 200-sample Monte Carlo (Gaussian Vth mismatch only), VDD = 1.8 V:

| Worst case | Original cell (WPD 0.84, WAC 0.42 um) | Resized cell (WPD 1.2, WAC 0.5 um) |
|---|---|---|
| Read SNM, sf corner, 125 C | 276 +/- 5 mV (6-sigma estimate 244 mV) | **292 +/- 4.5 mV** (6-sigma estimate **265 mV**) |
| Write margin, fs corner, 125 C | 292 +/- 13 mV (6-sigma estimate 217 mV) | **333 +/- 11 mV** (6-sigma estimate **267 mV**) |
| Total transistor width (area proxy) | 3.36 um | 4.24 um (+26%) |

At the nominal corner (tt, 27 C, 1.8 V) the original cell has hold SNM of about 707 mV and read SNM of about 416 mV.

Key findings:

- **Process corners move the margins far more than mismatch does.** Mismatch spreads the margins by about 5 to 13 mV; moving between corners and from 27 C to 125 C shifts them by tens to hundreds of mV.
- **Read is limited at the corner with fast NMOS / slow PMOS (sf) and 125 C. Write is limited at the corner with slow NMOS / fast PMOS (fs) and 125 C.** In these SKY130 model files `sf` means fast NMOS / slow PMOS; this was confirmed by measuring drive current, not assumed from the labels (`corner_check.py`).
- **Read and write pull in opposite directions.** A wider access transistor helps writing and hurts reading; a wider pull-down restores read margin. Widening only the access transistor (0.84 / 0.5) lost read margin faster than it gained write margin, so the pull-down has to grow with it.

## Figures

All figures are in `graphs/`. The raw numbers behind them are in `results/`.

**Nominal behavior (original cell, tt, 27 C)**

| | |
|---|---|
| ![hold butterfly](graphs/butterfly_hold.png) | ![read butterfly](graphs/butterfly_read.png) |
| Hold butterfly curve, SNM = 707 mV | Read butterfly curve, SNM = 416 mV. The curves are squeezed together because the access transistor lifts the low node during a read. |

![SNM vs beta](graphs/snm_vs_beta.png)

*Hold and read SNM against the cell ratio beta = WPD / WAC. A higher beta helps read SNM a lot and costs hold SNM only slightly.*

![SNM vs VDD](graphs/snm_vs_vdd.png)

*Hold and read SNM against supply voltage. Both shrink as VDD drops, and read is always the smaller margin.*

![write vs read](graphs/write_vs_read.png)

*Access transistor width sweep at tt, 27 C. A wider access transistor improves write margin and costs read SNM, which is the central trade-off of the cell.*

**Corners and temperature (original cell)**

![corners](graphs/corners.png)

*Read SNM and write margin at five process corners and three temperatures. Read is lowest at sf and hottest; write is lowest at fs and hottest. Write margin at sf is very large because that corner (fast NMOS, slow PMOS) makes writing easy.*

**Monte Carlo mismatch (200 samples each, dashed line = mean)**

| Condition | Original cell | Resized cell (1.2 / 0.5) |
|---|---|---|
| sf, 125 C (read-limited) | ![](graphs/montecarlo_sf_125.png) | ![](graphs/montecarlo_sf_125_pd1.2_ac0.5.png) |
| fs, 125 C (write-limited) | ![](graphs/montecarlo_fs_125.png) | ![](graphs/montecarlo_fs_125_pd1.2_ac0.5.png) |

The nominal-corner run for the original cell is `graphs/montecarlo_tt_27.png`. The read SNM histograms are skewed toward low values, which is why the Gaussian 6-sigma figures are estimates.

**Sizing study**

![sizing study](graphs/sizing_study.png)

*Each point is one (WPD / WAC) design, with the circle marking the original. Up and to the right is better. Color shows total transistor width.*

I also ran a 1.0 / 0.5 design (`graphs/montecarlo_*_pd1.0_ac0.5.png`). It gives a larger write margin than 1.2 / 0.5 (351 vs 333 mV) but a read margin below the original cell (267 vs 276 mV), so 1.2 / 0.5 is the only one of the three that improves both.

## What the cell is

```
         VDD            VDD
          |              |
        PU_L           PU_R        PU = pull-up PMOS
          |--- Q    QB ---|
        PD_L           PD_R        PD = pull-down NMOS
          |              |
         GND            GND
   BL --AC_L--- Q    QB ---AC_R-- BLB      AC = access NMOS, gated by WL
```

- **Read stability** depends on the ratio beta = WPD / WAC: the pull-down must hold the low node down against the bitline.
- **Write ability** depends on gamma = WPU / WAC: the access transistor must overpower the pull-up to flip the cell.

## Method

| Measurement | How it is done |
|---|---|
| Hold / read SNM | DC sweep of one half-cell's voltage transfer curve (VTC), with the access transistor off (hold) or on with the bitline at VDD (read). The butterfly curve is built from the VTC and its mirror; the SNM is the side of the largest square that fits in the smaller lobe, found by rotating 45 degrees (side = gap / sqrt(2)). |
| Write margin | Full 6T cell. Sweep the bitline voltage from VDD down to 0 with the other bitline at VDD, and record the bitline voltage at which the cell flips (V_trip). A higher V_trip means writing is easier. |
| Corners and temperature | Five process corners (tt, ss, ff, sf, fs) at -40, 27, and 125 C, by swapping the model include file and setting `.temp`. |
| Mismatch | Monte Carlo with Gaussian Vth variation per transistor, sigma = A_VT / sqrt(W L) (Pelgrom), injected as gate-offset voltage sources, because the SKY130 model's global mismatch parameter is zero by default. |
| 6-sigma estimate | mean minus k times sigma from 200 samples. This assumes a Gaussian distribution and extrapolates beyond the data; see limitations. |
| Sizing study | Grid of 3 pull-down widths x 4 access widths (12 designs), evaluated at the worst read and worst write conditions without mismatch, then the best candidates re-run with Monte Carlo. |

## Repository layout

```
6t-sram-stability/
|-- README.md
|-- .gitignore
|-- scripts/     Python scripts, the half-cell netlist, and sky130_18v_tt.spice
|-- graphs/      all figures (.png)
`-- results/     raw data (.csv) behind the figures
```

Scripts write their outputs next to themselves; copy new `.png` files into `graphs/` and `.csv` files into `results/`.

## Files in scripts/

| File | Purpose |
|---|---|
| `sram_half_cell.cir` | Half-cell netlist for hold and read SNM |
| `snm.py` | Butterfly curve and SNM extraction |
| `sweep.py` | Beta and VDD sweeps (`python sweep.py beta` or `vdd`) |
| `write_margin.py` | Write margin (bitline sweep, V_trip) |
| `corners.py` | Corners x temperature sweep; writes `corners.csv`, `corners.png` |
| `corner_check.py` | Drive-current check used to confirm what `sf` and `fs` mean in these model files |
| `montecarlo.py` | Monte Carlo mismatch (`--n --corner --temp --wpd --wac`) |
| `sizing_study.py` | Pull-down x access width grid; writes `sizing_study.csv`, `sizing_study.png` |

## How to run

You need ngspice, Python 3 with NumPy and Matplotlib, and the SKY130 model files from the open-source `skywater-pdk-libs-sky130_fd_pr` repository. The model files are not included here. The SKY130 models come from the SkyWater open-source PDK (Apache 2.0): https://github.com/google/skywater-pdk-libs-sky130_fd_pr.

0. `cd scripts` and run everything from there.
1. Edit `scripts/sky130_18v_tt.spice` so its `.include` lines point at your local copy of the model files (the other corner files are generated by `corners.py`).
2. Edit the `NGSPICE` path at the top of the scripts if ngspice is not on your PATH.
3. Run:

```
python sweep.py beta
python corners.py
python write_margin.py
python sizing_study.py
python montecarlo.py --n 200 --corner sf --temp 125 --wpd 1.2 --wac 0.5
python montecarlo.py --n 200 --corner fs --temp 125 --wpd 1.2 --wac 0.5
```

Run one script at a time: they share temporary files. On a terminal, set `MPLBACKEND=Agg` to stop plot windows from blocking.

## Sizing sweep

Margins without mismatch at the worst read condition (sf, 125 C) and the worst write condition (fs, 125 C). The full grid is in `results/sizing_study.csv` and plotted in `graphs/sizing_study.png`.

| WPD (um) | WAC (um) | beta | gamma | Read SNM, sf 125 C | Write margin, fs 125 C | Total width (um) |
|---|---|---|---|---|---|---|
| 0.84 (original) | 0.42 | 2.00 | 1.00 | 281 mV | 298 mV | 3.36 |
| 1.00 | 0.50 | 2.00 | 0.84 | 272 mV | 358 mV | 3.84 |
| 1.20 | 0.50 | 2.40 | 0.84 | 297 mV | 338 mV | 4.24 |
| 1.20 | 0.70 | 1.71 | 0.60 | 239 mV | 493 mV | 4.64 |

These are nominal values (no mismatch), so they sit about 5 mV above the Monte Carlo means in the table at the top.

Monte Carlo (200 samples) for the three candidate designs, at the same two worst conditions:

| Design (WPD / WAC) | Read SNM, sf 125 C | 6-sigma read | Write margin, fs 125 C | 6-sigma write |
|---|---|---|---|---|
| 0.84 / 0.42 (original) | 276.2 +/- 5.3 mV | 244 mV | 291.9 +/- 12.6 mV | 217 mV |
| 1.00 / 0.50 | 267.3 +/- 4.9 mV | 238 mV | 350.6 +/- 11.3 mV | 283 mV |
| 1.20 / 0.50 (chosen) | 292.3 +/- 4.5 mV | 265 mV | 332.7 +/- 11.0 mV | 267 mV |

The 1.2 / 0.5 design had the best worst-case balance, max over the grid of min(read, write).

## Limitations

- **Vth-only mismatch.** Real variation also includes mobility, length, and width effects. The spread here is likely underestimated.
- **Gaussian extrapolation.** The 6-sigma figures extrapolate from 200 samples assuming a Gaussian. The read histogram is slightly skewed, so treat them as estimates, not guarantees.
- **Open-source process.** SKY130 is a real 130 nm process, but this is not a foundry sign-off flow, and there is no foundry SRAM bitcell here.
- **Widths not checked against SKY130 SRAM design rules.** The transistor widths were chosen for the study, not verified against the process's minimum SRAM sizes.
- **No layout parasitics.** Wire resistance and capacitance, and the real bitline load, are not modeled.
- **Static analysis.** SNM and write margin are DC measures. Dynamic effects such as access time, write time, and read disturb timing are not simulated.
- **One supply voltage.** All results are at 1.8 V.

## Possible next steps

- Rebuild the cell in Cadence Virtuoso with a different 130 nm PDK and compare results.
- Add dynamic read and write simulations (access time, write time).
- Draw a layout and extract parasitics.
