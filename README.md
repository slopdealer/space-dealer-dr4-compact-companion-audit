# Contact-binary contamination, 94% turnover from DR3 and 80 triple candidates in the Gaia DR4 compact-companion table, with a colour-amplitude diagnostic (AS-016)

> **Wording revised 9 December 2026.** The title and summary now state what was measured and credit earlier work. Earlier archived versions keep the title they were published under.

Author: Sean Russell (Space Dealer, Slop Dealer Research Institute, Perth, WA, Australia)

## Summary of Findings

We perform a complete all-sky audit of all **6,224** entries in Gaia DR4's `gaiadr4.vari_compact_companion` table against Gaia DR4's own `vari_eclipsing_binary`, `nss_two_body_orbit`, `nss_masses`, `bh_two_body_orbit`, `vari_cepheid`, `vari_long_period_variable`, and `gaia_source` catalogs, together with Gaia DR3 `vari_compact_companion` (`6,306` rows), IRSA 2MASS/AllWISE, MAST GALEX, and NASA HEASARC (`eRASS1`, `2RXS`, `NVSS`).

1. **94.3% DR3-to-DR4 Turnover and Two Archive Orphans:** Only **357** sources (`5.74%`) survive from Gaia DR3 (`6,306` rows) into Gaia DR4 (`6,224` rows); `5,867` are new. Two `vari_compact_companion` IDs (`4058301511312028160` and `4063102425816664320`) are absent from `gaiadr4.gaia_source`. Zero entries overlap `gaiadr4.bh_two_body_orbit` (`0 / 126`).
2. **Internal Self-Contradiction Across Short-Period Entries:** **5,309 / 6,224** (`85.30%`) are simultaneously published in `gaiadr4.vari_eclipsing_binary` (`5,040` double-eclipsing with median secondary/primary depth ratio `0.849`), and **3,705 / 6,224** (`59.53%`) sit in `gaiadr4.nss_two_body_orbit`, including `3,649` `EclipsingBinary` fits of which `3,165` (`86.7%`) have both primary and secondary Roche fill factors `>= 0.8` (luminous over-contact twins). Below `P = 1.0 d` (`N = 5,157`), `93.4%` (`4,818`) are already eclipsing binaries; at `P >= 2.0 d` (`N = 663`), `78.3%` (`519`) are pure non-EB ellipsoidal survivors alongside `26` of `28` `ELL + SB1` systems.
3. **80 Hierarchical Triple Systems:** Cross-matching against astrometric `Orbital` solutions isolates **80** triple systems (`79 / 80` with `P_out / P_in > 50`, `51` carrying simultaneous `NSS EclipsingBinary + Orbital` solutions; median `P_in = 0.62 d`, median `P_out = 1,097 d`; `0 / 80` X-ray/radio hits).
4. **Exact `J2017.5` Quadrature Lock and Chromatic-Dilution Separation of 28 `ELL + SB1` Binaries:** All `28` `ELL + SB1` / `EclipsingSpectroSB1` systems are absent from DR3 `vari_compact_companion` (`0 / 28`) and `25 / 28` had no DR3 NSS orbit. Among `26` period-locked binaries (`|dP/P| < 1%`), **25 / 26** (`96.2%`) lock to exact ellipsoidal-spectroscopic conjunction quadrature within `|Delta phi| < 0.05` (median `0.0177 = 6.4 deg`, KS `D = 0.784, p = 1.88e-17`). Combining the Eggleton Roche period-density mass `M1_Roche` with Gaia's chromatic ellipsoidal ratio `A2_BP / A2_RP` reveals a sharp anti-correlation between nominal Gaia `FLAME` `m2_lower` and `M1_Roche / M1_FLAME` (`Spearman rho = -0.816, p = 6.51e-7`): the **7** most severely under-filled systems (`M1_Roche / M1_FLAME < 0.25`, including `DR4 3401898906303342848` `8.54 -> 3.79 M_sun`, `A2_BP/A2_RP = 0.604` and `DR4 256444495724097024` `4.76 -> 1.19 M_sun`, `0.743`) exhibit suppressed `A2_BP / A2_RP` (median `0.918` vs `1.170` for `15` Roche-consistent giants; Mann-Whitney `p = 3.31e-3`), which is consistent with, but does not show, stripped donors with hotter companions: the period-density mass is a lower bound for under-filling stars, and `DR4 3401898906303342848` is an RS CVn variable in VSX.
5. **Quiescent Roche-Consistent Cool-Giant Compact-Companion Candidates:** Applying both Roche-density consistency and undiluted chromatic gravity darkening isolates X-ray-quiet (`0 / 181` eRASS1/2RXS/NVSS) cool-giant targets led by lower-mass-gap candidate **`DR4 4262419694582401920`** (`P = 17.48 d`, `f_M = 1.263 M_sun`, `M1_Roche = 1.01 M_sun`, `M2_Roche,min = 2.50 M_sun`, `A2_BP/A2_RP = 1.037`) and high-latitude circularized binary **`DR4 6438289399868305664`** (both are already catalogued: ZTF J190651.53-011900.6, an eclipsing binary at the same period, and ASAS-SN-V J184850.96-644309.3) (`b = -24.1 deg`, `P = 36.13 d`, `e = 0.013`, `58` RVS epochs, `M1_Roche = 0.97 M_sun`, `M2_Roche,min = 1.61 M_sun`, `A2_BP/A2_RP = 1.135`), alongside `DR4 4256559572479222528` (`2.17 M_sun`, reddened plane) and `DR4 5262470153293287040` (`1.25 M_sun`, `b = -24.5 deg`).

## Verification

Run the standalone zero-dependency verifier:

```bash
python code/verify_dr4_vcc_audit_bundle.py
```

Expected output: `SUMMARY: 16/16 PASS`.

## Acknowledgements

This work uses public data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); the eROSITA all-sky survey (eRASS1) on the Spectrum-Roentgen-Gamma mission; the WISE and NEOWISE missions, with data from the NASA/IPAC Infrared Science Archive; the Two Micron All Sky Survey; the GALEX mission; the NVSS, FIRST, VLASS and LoTSS radio surveys. Earlier designations and papers for individual objects are credited in the tables and notes above.
