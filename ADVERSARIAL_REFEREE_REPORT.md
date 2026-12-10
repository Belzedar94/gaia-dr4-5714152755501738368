# Independent Adversarial Refereeing Report — Gaia DR4 5714152755501738368 (`1RXS J080229.6-191133`)

**Author:** David Jiménez Alba (`@noemascope` / `@Belzedar94`)  
**Date:** 2026-12-10  
**Offline verifier:** `python3 scripts/reproduce_all_numbers.py`

| Check | Hypothesis Tested | Result | Quantitative Proof |
|---|---|---|---|
| **E1** | Could the 2004 ASAS-3 fading step be zero-point drift or a neighbor blend? | **PASS** | 433 Grade-A `MAG_0` epochs resolve a **`+0.253 +/- 0.008m` (`31.6 sigma`)** step in 2004; 3 same-field ASAS-3 controls stay within `+/- 0.009m`; nearest `G<17` neighbor is `45.2"` away. |
| **E2** | Is the 2014-2026 recovery ordinary ISM dust or an ultra-gray occultation? | **PASS** | `Delta W1 / Delta G = 0.70`, `Delta W2 / Delta G = 0.49` (`6-10x` flatter than `R_V=3.1` dust), returning smoothly to a pure 5269 K photosphere (`W1-W2 = -0.02`) in 2025-2026 SPHEREx DR1. |
| **E3** | Did X-rays turn on during egress or persist for 30 years? | **PASS** | ROSAT (1990-91, `L_X = 1.6 +/- 0.7e31 erg/s`) and eROSITA DR1 (2020, `1.51 +/- 0.25e31 erg/s`) match identically across 3 decades. |
| **E4** | Is Gaia DR3->DR4 proper-motion acceleration real? | **PASS (SELF-CORRECTION!)** | 18 local bright stars (`11.6<G<13.4`) expose a `-0.053 +/- 0.064 mas/yr` frame shift, reducing astrometric acceleration to `1.4 sigma`; spectroscopic binarity (`rv_renormalised_gof = 36.64`) remains rock-solid. |
