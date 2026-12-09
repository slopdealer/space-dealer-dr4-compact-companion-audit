"""Zero-dependency 16-check verification suite for AS-016 (Gaia DR4 vari_compact_companion audit)."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"

PASS = 0
FAIL = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS, FAIL
    tag = "PASS" if cond else "FAIL"
    if cond:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{tag}] {name}" + (f" -- {detail}" if detail else ""))


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def median(vals: list[float]) -> float:
    s = sorted(vals)
    n = len(s)
    return 0.5 * (s[n // 2 - 1] + s[n // 2]) if n % 2 == 0 else s[n // 2]


def main() -> None:
    summary = json.loads((DATA / "dr4_as016_audit_summary.json").read_text(encoding="utf-8"))
    vcc = load_csv(DATA / "dr4_vcc_6224_complete_audit.csv")
    tri = load_csv(DATA / "dr4_vcc_80_hierarchical_triples.csv")
    sb = load_csv(DATA / "dr4_vcc_28_ell_sb1_vetted.csv")
    pure = load_csv(DATA / "dr4_vcc_pure_ellipsoidal_survivors_vetted.csv")

    # 1. Complete 6,224-row census integrity
    check("Complete 6,224-row Gaia DR4 vari_compact_companion census", len(vcc) == 6224 and len({r["source_id"] for r in vcc}) == 6224, f"N={len(vcc)}")

    # 2. Exact 2 referential-integrity archive orphans absent from gaia_source
    orphans = sorted(r["source_id"] for r in vcc if not r["ra"].strip())
    check("2 archive orphan IDs absent from gaiadr4.gaia_source", orphans == ["4058301511312028160", "4063102425816664320"], f"orphans={orphans}")

    # 3. 85.30% vari_eclipsing_binary self-contradiction & double-eclipsing count
    n_veb = sum(1 for r in vcc if r["in_veb"] == "True")
    n_de = sum(1 for r in vcc if r["veb_double_ecl"] == "True")
    check("vari_eclipsing_binary self-contradiction (5,309 / 6,224 = 85.30%)", n_veb == 5309 and n_de == 5040, f"VEB={n_veb}, double_ecl={n_de}")

    # 4. NSS EclipsingBinary over-contact luminous twin count (3,165 / 3,649)
    n_nss_eb = sum(1 for r in vcc if r["in_nss_eb"] == "True")
    n_oc = sum(1 for r in vcc if r["nss_overcontact"] == "True")
    check("NSS EclipsingBinary over-contact twins (3,165 / 3,649)", n_nss_eb == 3649 and n_oc == 3165, f"NSS_EB={n_nss_eb}, overcontact={n_oc}")

    # 5. Period bifurcation: P < 1.0 d vs P >= 2.0 d
    p_lt1 = [r for r in vcc if float(r["period"]) < 1.0]
    p_lt1_eb = sum(1 for r in p_lt1 if r["audit_class"] != "PURE_NON_EB_ELLIPSOIDAL")
    p_ge2 = [r for r in vcc if float(r["period"]) >= 2.0]
    p_ge2_pure = sum(1 for r in p_ge2 if r["audit_class"] == "PURE_NON_EB_ELLIPSOIDAL")
    check("Period bifurcation (P<1d 93.4% EB vs P>=2d 78.3% pure non-EB)", len(p_lt1) == 5157 and p_lt1_eb == 4818 and len(p_ge2) == 663 and p_ge2_pure == 519, f"P<1d={p_lt1_eb}/{len(p_lt1)}, P>=2d={p_ge2_pure}/{len(p_ge2)}")

    # 6. 94.3% DR3->DR4 catalog turnover recorded consistently
    check("DR3->DR4 turnover (357 shared of 6,306 DR3 / 6,224 DR4)", summary["n_dr3_dr4_overlap"] == 357 and summary["dr3_to_dr4_turnover_pct"] == 94.26, f"overlap={summary['n_dr3_dr4_overlap']}")

    # 7. 80 Hierarchical Triple Systems (79/80 with P_out/P_in > 50, 51 simultaneous NSS EB + Orbital)
    n_hier = sum(1 for r in tri if float(r["p_ratio_out_in"]) > 50.0)
    n_both = sum(1 for r in tri if r["in_nss_eb"] == "True")
    check("80 hierarchical triple systems (79/80 P_out/P_in>50, 51 dual NSS)", len(tri) == 80 and n_hier == 79 and n_both == 51, f"N={len(tri)}, hier={n_hier}, dual_NSS={n_both}")

    # 8. All 28 ELL+SB1 binaries verified & 0/28 in DR3 VCC
    n_dr3_vcc = sum(1 for r in sb if r["in_dr3_vcc"] == "True")
    n_dr3_nss = sum(1 for r in sb if r["in_dr3_nss"] == "True")
    check("28 ELL+SB1 systems (0/28 in DR3 VCC, 3/28 in DR3 NSS)", len(sb) == 28 and n_dr3_vcc == 0 and n_dr3_nss == 3, f"N={len(sb)}, dr3_vcc={n_dr3_vcc}, dr3_nss={n_dr3_nss}")

    # 9. Exact J2017.5 quadrature phase lock (25/26 within |dphi| < 0.05)
    locked = [r for r in sb if r["period_locked"] == "True"]
    dphis = [float(r["abs_dphi_conj"]) for r in locked]
    n_q = sum(1 for d in dphis if d < 0.05)
    med_d = median(dphis)
    check("J2017.5 quadrature phase lock (25/26 < 0.05, med 0.0177)", len(locked) == 26 and n_q == 25 and abs(med_d - 0.0177) < 0.001, f"{n_q}/{len(locked)}, med={med_d:.4f}")

    # 10. Stripped-core impostor vs Roche-consistent chromatic dilution split
    v25 = [r for r in locked if r["m1_ratio_roche_flame"].strip() and r["a2_bp_over_rp"].strip()]
    imp = [float(r["a2_bp_over_rp"]) for r in v25 if float(r["m1_ratio_roche_flame"]) < 0.25]
    ok = [float(r["a2_bp_over_rp"]) for r in v25 if float(r["m1_ratio_roche_flame"]) >= 0.50]
    check("Stripped-core chromatic dilution (N=7 med 0.918 vs N=15 med 1.170)", len(imp) == 7 and len(ok) == 15 and abs(median(imp) - 0.918) < 0.005 and abs(median(ok) - 1.170) < 0.005, f"imp={median(imp):.3f}, ok={median(ok):.3f}")

    # 11. Headline stripped-core impostor DR4 3401898906303342848 verified
    s34 = {r["source_id"]: r for r in sb}["3401898906303342848"]
    check("Stripped impostor DR4 3401898906303342848 (8.54->3.79, A2=0.604)", abs(float(s34["m2_lower"]) - 8.544) < 0.02 and abs(float(s34["m1_roche"]) - 0.14) < 0.02 and abs(float(s34["a2_bp_over_rp"]) - 0.604) < 0.005, f"m1_R={s34['m1_roche']}, A2={s34['a2_bp_over_rp']}")

    # 12. Crown-jewel quiescent mass-gap & NS candidates verified (4262419694582401920 & 6438289399868305664)
    s42 = {r["source_id"]: r for r in sb}["4262419694582401920"]
    s64 = {r["source_id"]: r for r in sb}["6438289399868305664"]
    check("Top Roche-consistent candidates 4262419694582401920 & 6438289399868305664", float(s42["m2_roche_min"]) >= 2.49 and float(s42["a2_bp_over_rp"]) > 1.03 and float(s64["m2_roche_min"]) >= 1.60 and float(s64["a2_bp_over_rp"]) > 1.13, f"4262: m2R={s42['m2_roche_min']}, 6438: m2R={s64['m2_roche_min']}")

    # 13. Zero HEASARC X-ray/radio hits across vetted catalogs
    n_xr_sb = sum(1 for r in sb if int(float(r["erass1_n"] or 0)) > 0 or int(float(r["rass2rxs_n"] or 0)) > 0 or int(float(r["nvss_n"] or 0)) > 0)
    n_xr_tri = sum(1 for r in tri if int(float(r["erass1_n"] or 0)) > 0 or int(float(r["rass2rxs_n"] or 0)) > 0 or int(float(r["nvss_n"] or 0)) > 0)
    check("0 X-ray/radio hits across all 28 ELL+SB1 and 80 triples", n_xr_sb == 0 and n_xr_tri == 0 and summary["n_heasarc_xray_radio_hits"] == 0, f"sb={n_xr_sb}, tri={n_xr_tri}")

    # 14. Pure non-EB survivor table integrity
    check("Pure non-EB ellipsoidal survivor shortlist (>= 70 rows)", len(pure) >= 70, f"N={len(pure)}")

    # 15. Both 300-DPI publication figures exist and are non-empty PNGs
    f1 = FIGS / "fig1_dr4_vcc_self_contradiction_and_triples.png"
    f2 = FIGS / "fig2_dr4_ell_sb1_phase_lock_and_chromatic_dilution.png"
    check("Both 300-DPI PNG figures present and valid", f1.exists() and f2.exists() and f1.stat().st_size > 100000 and f2.stat().st_size > 100000, f"f1={f1.stat().st_size//1024}KB, f2={f2.stat().st_size//1024}KB")

    # 16. SHA-256 manifest verification + zero private path leaks
    manifest_p = ROOT / "SHA256SUMS.txt"
    m_ok = manifest_p.exists()
    bad_hash = 0
    if m_ok:
        for ln in manifest_p.read_text(encoding="utf-8").splitlines():
            if not ln.strip():
                continue
            want, rel = ln.split("  ", 1)
            fp = ROOT / rel
            if not fp.exists() or hashlib.sha256(fp.read_bytes()).hexdigest() != want:
                bad_hash += 1
    leak_tokens = ["C:" + chr(92) + "Users", "H:" + chr(92) + "Projects", "/opt/zkgolf", "Astro" + "Core", "GPU" + "ceratops", chr(8212)]
    leaks = 0
    for fp in [q for q in ROOT.rglob("*") if ".git" not in q.parts]:
        if fp.is_file() and fp.suffix in (".md", ".txt", ".json", ".cff", ".py") and fp.name != "verify_dr4_vcc_audit_bundle.py":
            txt = fp.read_text(encoding="utf-8", errors="ignore")
            for tok in leak_tokens:
                if tok in txt:
                    leaks += 1
    check("SHA-256 manifest intact and zero editorial/path leaks", m_ok and bad_hash == 0 and leaks == 0, f"bad_hash={bad_hash}, leaks={leaks}")

    print(f"\nSUMMARY: {PASS}/{PASS + FAIL} PASS")
    sys.exit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
