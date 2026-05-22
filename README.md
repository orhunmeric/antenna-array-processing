# Antenna Array Signal Processing

MATLAB script implementing and visualising **Uniform Linear Array (ULA)** beamforming — from conventional delay-and-sum to adaptive **MVDR (Capon)** beamforming — at 900 MHz.

---

## Overview

| Property | Value |
|---|---|
| **Carrier frequency** | 900 MHz |
| **Array type** | Uniform Linear Array (ULA) |
| **Default elements** | M = 8 |
| **Default spacing** | d = λ/2 |
| **Beamformers** | Conventional, MVDR (Capon), Modified MVDR |

---

## Steps Covered

### Steps 1–4 — Conventional beamforming basics

- Computes the beamforming/steering vector **w** for a given look direction θ₁
- Builds the M × S steering matrix **V** over −90° to +90°
- Computes the array factor AF = |**w**ᴴ **V**|
- Validates against the closed-form **Dirichlet kernel** reference
- Plots both linear and polar patterns side-by-side

### Step 5a — Effect of number of elements M

Sweeps M ∈ {2, 8, 20, 50} (fixed d/λ = 0.5, θ₁ = 0°) in a 2×2 polar subplot grid.  
Increasing M narrows the main lobe and increases directivity (max AF = √M).

### Step 5b — Effect of element spacing d/λ

Sweeps d/λ ∈ {0.25, 0.5, 1.0, 2.0} (fixed M = 8, θ₁ = 0°).  
Prints the theoretical grating-lobe angles for each spacing.  
Shows that d/λ > 0.5 introduces ambiguous grating lobes in the visible region.

### Step 6 — Null locations and optimal d/λ

Derives the condition for no grating lobes:

```
d/λ ≤ 1 / (1 + |sin θ₁|)
```

For θ₁ = 0° this reduces to the well-known result d/λ = 0.5.

### Step 7 — First-null beamwidth (FNBW)

- Computes FNBW for M = 8, d/λ = 0.5, **θ₁ = 30°**
- Finds the minimum M required so that the upper first null stays inside the visible region when **θ₁ = 60°**

### Steps 8–12 — MVDR beamformer (5 interferers)

Implements the MVDR (Capon / minimum variance distortionless response) beamformer:

```
w_MVDR = R_y⁻¹ a(θ₁) / [a(θ₁)ᴴ R_y⁻¹ a(θ₁)]
```

- UE at θ₁ = 0°; interferers at 20°, −40°, 60°, −75°, 80°
- Spatial covariance: **R_y** = **A Aᴴ** + σ²**I** (σ² = 10⁻⁵)
- Polar plot with dashed lines marking interferer DoAs — confirms deep nulls at each

### Step 13 — MVDR sensitivity to near-source interference

Repeats the MVDR calculation with the first interferer moved to 10° and then 5° from the UE.  
Demonstrates how spatial resolution degrades as an interferer approaches the look direction.

### Step 14 — Modified MVDR with 31 uniformly-spaced interferers

Dense interferer grid (−90° to +90° in 6° steps) plus the UE:

```
w_mod = R_y⁻¹ a(θ₁) / ‖R_y⁻¹ a(θ₁)‖₂    (ℓ₂-normalised, not MVDR-normalised)
```

Compares against conventional beamforming.  
When interferers blanket the full angular space, the modified MVDR pattern becomes nearly **omnidirectional** — the beamformer can no longer distinguish signal from interference directions.

---

## Outputs

The script opens six figures:

| Figure | Content |
|---|---|
| *Exercise 1 - Steps 1-4* | Linear AF vs Dirichlet reference + polar plot |
| *Step 5a - Vary M* | 2×2 polar subplots for M = 2, 8, 20, 50 |
| *Step 5b - Vary d/λ* | 2×2 polar subplots for d/λ = 0.25, 0.5, 1, 2 |
| *Steps 8-12: MVDR Beamformer* | MVDR polar pattern with interferer DoA markers |
| *Step 13 (×2)* | MVDR pattern with first interferer at 10° and at 5° |
| *Step 14 - Modified MVDR vs Conventional* | Side-by-side polar comparison |

Console output prints λ, d, max(AF), FNBW values, grating-lobe angles, and minimum M for Step 7.

---

## How to Run

Open `antenna_array_procesing.m` in MATLAB and press **Run** (or type the script name in the Command Window).  
No toolboxes beyond the base MATLAB installation are required — `diric()` is part of the Signal Processing Toolbox.

---

## Key Equations

| Concept | Formula |
|---|---|
| Spatial frequency | Ψ = 2π (d/λ) sin θ |
| Steering vector | **a**(θ) = (1/√M) \[1, e^{jΨ}, …, e^{j(M-1)Ψ}\]ᵀ |
| Conventional BF | **w** = **a**(θ₁) |
| Array factor | AF(θ) = \|**w**ᴴ **a**(θ)\| |
| MVDR weight | **w** = **R_y**⁻¹ **a**(θ₁) / \[**a**ᴴ **R_y**⁻¹ **a**\] |
| First-null angles | θ_null = arcsin(sin θ₁ ± 1/(M · d/λ)) |
| Grating-lobe condition | d/λ < 1 / (1 + \|sin θ₁\|) |
