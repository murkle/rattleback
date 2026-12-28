# Genuine 100%-Infill Homogeneous Rattlebacks (Side-Printable & 6-DOF Verified)

A physics-engineered collection of **strictly homogeneous (`100%` infill, zero internal cavities, zero weights, single watertight genus-0 shell)** 3D-printed rattlebacks designed by Bondi / Garcia–Hubbard / Kondo–Nakanishi theory and verified in a custom full 6-DOF rigid-body RK4 contact simulator.

* **Zero cheating**: Constant density everywhere, $\chi = V - E + F = 2$, $0$ open edges, $0$ non-manifold edges, zero hidden internal voids.
* **Side-printable without supports**: Flanks are cleanly clipped along $|y| \le b_{\text{clip}}$ so the part rests on a flat $761\text{–}865\text{ mm}^2$ bed rail with $\le 42.3^\circ$ overhangs, keeping the smooth rolling keel inside continuous XY extruded perimeters rather than coarse Z-layer staircases.

![V1 vs V2 Quick-Snap Performance](docs/v1_vs_v2_quicksnap.png)

---

## Ready-to-Print STL Models

Pick **`_cw_pref.stl`** (prefers clockwise spin; CCW spin reverses to CW) or **`_ccw_pref.stl`** (mirrored chirality). All STLs are exported pre-oriented for **side-printing**.

| Design | Bottom / Top Skew | Dimensions (`L × W × H`) | Mass (`100%` PLA) | Reversal Time (`+12 rad/s`) | Post-Reversal Turn | `4°` Tap Spin | Steady Roll (`-12`/`-16 rad/s`) | Max Overhang | Ready STL (`CW` / `CCW`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Pure-Keel V2 QuickSnap** *(recommended)* | `0.0°` / `-14.0°` | `122.1 × 19.0 × 17.0 mm` | `29.36 g` | **`0.948 s`** *(41.8% faster)* | `1001.8°` (`2.78` turns) | `-886.4°` (`2.46` turns) | **`0.000°`** | `41.73°` | [CW](rattleback_pure_keel_v2_quicksnap_sideprint_cw_pref.stl) / [CCW](rattleback_pure_keel_v2_quicksnap_sideprint_ccw_pref.stl) |
| **Stealth V2 QuickSnap** | `+0.8°` / `-8.8°` | `134.7 × 19.0 × 16.8 mm` | `31.62 g` | **`1.041 s`** | **`1342.5°` (`3.73` turns)** | **`-907.5°` (`2.52` turns)** | **`0.000°`** | `42.25°` | [CW](rattleback_stealth_v2_quicksnap_sideprint_cw_pref.stl) / [CCW](rattleback_stealth_v2_quicksnap_sideprint_ccw_pref.stl) |
| **Pure-Keel V1** *(classic smooth)* | `0.0°` / `-8.5°` | `124.6 × 21.2 × 17.5 mm` | `33.30 g` | `1.630 s` | `1080.1°` (`3.00` turns) | `-641.2°` (`1.78` turns) | `0.000°` | **`39.54°`** | [CW](rattleback_pure_keel_sideprint_cw_pref.stl) / [CCW](rattleback_pure_keel_sideprint_ccw_pref.stl) |
| **Stealth V1** | `+1.5°` / `-4.0°` | `130.8 × 21.2 × 17.5 mm` | `34.66 g` | `1.692 s` | `1191.6°` (`3.31` turns) | `-639.6°` (`1.78` turns) | `0.000°` | `42.30°` | [CW](rattleback_stealth_sideprint_cw_pref.stl) / [CCW](rattleback_stealth_sideprint_ccw_pref.stl) |
| **Symmetric Control** | `0.0°` / `0.0°` | `133.4 × 21.2 × 17.5 mm` | `35.31 g` | None (`0.00°`) | `0.00°` | `0.03°` | `0.784°` (`-12`) | `39.14°` | [CW](rattleback_control_sideprint_cw_pref.stl) / [CCW](rattleback_control_sideprint_ccw_pref.stl) |

* **Pure-Keel (`0.0°` bottom keel)**: The underside curvature has zero skew—spin asymmetry comes strictly from the asymmetrically twisted upper deck shifting the principal axes of inertia ($\xi = -2.55^\circ$ in V2, $-1.92^\circ$ in V1).
* **Stealth (`+0.8°`/`-8.8°` in V2, `+1.5°`/`-4.0°` in V1)**: Uses opposed bottom and top skews so neither surface looks obviously asymmetric, while maximizing total post-reversal spin.
* **Control (`0.0°`/`0.0°`)**: Identical footprint and weight, zero twist—verifies experimentally that slicer artifacts alone are not responsible for reversal.

![Geometry, Side-Print Overhangs, and Axis Misalignment](docs/rattleback_geometry_verification.png)

---

## Printing & Slicing Guide (Bambu Studio / OrcaSlicer / PrusaSlicer)

| Setting | Recommended Value | Why |
| :--- | :--- | :--- |
| **Orientation** | **Keep unrotated (`0°` Z, flat side rail on plate)** | Keeps keel in smooth XY perimeters and maps upper deck to `-Y` (Front) so `Aligned` seam lands on the deck, **not** the keel (`+Y`). |
| **Filament** | Standard rigid **PLA / PLA+** *(avoid Matte/Silk/TPU)* | High stiffness minimizes Hertzian patch area; Matte/Silk add rolling and torsional drag. |
| **Layer Height** | **`0.08 mm`** (`Initial layer: 0.16 mm`) | Crisp keel curvature (`0.16 mm` base improves side-pad adhesion). |
| **Wall Generator** | **Arachne** *(or Classic with slower gap infill)* | Smoothly fills the tapering keel spine and nose tips without jagged gap-infill seams. |
| **Wall Loops** | **`5–6` walls** | Keeps a broad, uniform `45°/-45°` Rectilinear core all the way into the narrower V2 hull. |
| **Infill Density & Pattern** | **`100%` Rectilinear** *(alternating `45°/-45°`)* | Uniform density $\rho$ with orthogonal rasters to average out extrusion directionality (avoid `Concentric` cores along sharp spines). |
| **Flow Ratio** | Calibrated **`~0.98`** (PLA) | Prevents over-extrusion bulging along flanking curves at `100%` density / `0.08 mm` layers. |
| **Supports / Seam** | **Supports: OFF** · **Seam: `Aligned` (unrotated)** | Max overhang is `42.25°`; unrotated `Aligned` keeps Z-seam on the deck (`-Y`), away from the contact apex. |

### Post-Print Polish & Surface Choice
1. **Keel polish**: Wet-sand *only* the middle ~40 mm along the rolling keel apex lightly with `600 -> 1000 -> 1500` grit sandpaper in smooth longitudinal strokes to remove micro-ridges without flattening the curve.
2. **Test surface**: Spin or tap near one end on **smooth glass, polished stone, ceramic tile, or slick laminate** (textured wood grain adds rolling drag).

---

## Why It Works (Physics Summary)

By aligning a smooth quadratic keel $z_{\text{bot}}(x,y) = \frac{1}{2}\mathbf{x}^\top Q_{\text{bot}}\mathbf{x}$ under a skewed quadratic upper deck $z_{\text{top}}(x,y) = H - \frac{1}{2}\mathbf{x}^\top Q_{\text{top}}\mathbf{x}$, the principal inertia axes rotate by $\xi \approx -1.9^\circ \text{ to } -2.55^\circ$ relative to the keel's principal curvature directions.

Tuning the Bondi dimensionless pitch curvature onto $\theta \approx 0.65\text{–}0.68$ keeps the pitch-coupling coefficient $K_p$ high (`1.254` on Pure-Keel V2) while keeping the rolling instability coefficient $K_r \lesssim 0.10$, suppressing late-time rolling oscillations in the preferred spin direction (`0.000°` late roll at `-12` and `-16 rad/s`).

![6-DOF Simulation Curves](docs/rattleback_physics_simulation.png)

---

## Regenerating Meshes & Running Simulations

### Standalone Python STL Generator (zero external dependencies)
```bash
python3 generate_rattleback.py --design pure_v2 --prefer cw
python3 generate_rattleback.py --design stealth_v2 --prefer cw
python3 generate_rattleback.py --design pure --prefer ccw --scale 1.0
```
Presets: `pure_v2`, `stealth_v2`, `pure`, `stealth`, `control`. Supports `--scale`, `--prefer cw|ccw`, `--orient side|flat`, and audits watertightness + Euler $\chi = 2$ + side-print overhangs automatically.

### Full C++ Builder & 6-DOF RK4 Simulator
```bash
g++ -O3 -std=c++17 build_deliverables.cpp -o build_deliverables
./build_deliverables
```
Rebuilds all 10 verified STLs, runs topology/physics audits, integrates 6-DOF rigid-body motion across standard, slow, fast, minimal-perturbation, slick-glass, high-damping, low-rolling-resistance, and tap-from-rest regimes, and exports CSV traces (`*_ccw_spin.csv`, `*_cw_spin.csv`, `*_tap.csv`).

---

## Repository Contents

* `build_deliverables.cpp` — C++ mesh generator, Euler/manifold auditor, Bondi/Kondo analyzer, and 6-DOF RK4 contact simulator
* `generate_rattleback.py` — Pure-stdlib parametric STL generator (`V1`, `V2`, custom scales)
* `make_visuals.py` — Verification geometry and simulation trace renderer
* `rattleback_*.stl` — Verified `360×64` side-printable `100%`-infill STL meshes (`Pure-Keel`, `Stealth`, `V2 QuickSnap`, `Control`, `CW`/`CCW`)
* `rattleback_*.csv` — 6-DOF time-series simulation traces
* `docs/` — Geometry verification, 6-DOF simulation, and V1-vs-V2 comparison figures
* `verify_candidates.cpp`, `sweep_kr.cpp`, `optimize_designs.cpp`, `optimize_debug.cpp`, `robustness_check.cpp`, `check_traces.cpp`, `debug_ovh.cpp`, `sim_design.cpp` — Parameter sweeps and diagnostic test harnesses used during design optimization
