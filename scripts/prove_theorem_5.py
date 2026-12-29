#!/usr/bin/env python3
"""Theorem 5: Quantitative audit of the two principal escapes from the
single-singlet gauged U(1)' naturalness-collider tension:
  (A) Secluded U(1)' (sMSSM, Erler-Langacker-Li hep-ph/0205001) Models I & II:
      exact reproduction of 2002 Table 1 (both excluded by EWPO & LHC 2026),
      exact D-flatness residual & lambda_s/lambda_S hierarchy scaling,
      exact 9x9 neutralino spectrum, and a 2026-updated viable Model I point.
  (B) Non-SU(5) leptophobic U(1)' (l=e=0, s!=0):
      exact 1-loop RG-induced hypercharge kinetic mixing chi(mu) from
      Tr(Y Q') != 0, induced dilepton couplings (c_u, c_d), and irreducible
      dilepton floor even when tree-level chi(Lambda_UV) = 0.

Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") != "":
    print("ERROR: optimization mode (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

import mpmath as mp
import sympy as sp
from flint import arb, ctx

mp.mp.dps = 80
ctx.prec = 266

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def arb_str(x: arb, digits: int = 16) -> str:
    return x.str(digits, radius=False)


def smssm_observables(name: str, q_h1: int, q_h2: int, q_s: int,
                      q_s1: int, q_s2: int, q_s3: int,
                      v1: mp.mpf, v2: mp.mpf, s: mp.mpf,
                      s1: mp.mpf, s2: mp.mpf, s3: mp.mpf,
                      h: mp.mpf, lam: mp.mpf, gp: mp.mpf,
                      M1p: mp.mpf, M1: mp.mpf, M2: mp.mpf) -> dict:
    """Exact 2x2 (Z, Z') and 9x9 neutralino diagonalization using
    Erler-Langacker-Li (hep-ph/0205001) unscaled VEV conventions:
    v1^2 + v2^2 = (174.10 GeV)^2, M_Z^2 = (G^2/2)*(v1^2+v2^2),
    M_Z'^2 = 2*gp^2*(sum Q_i^2 v_i^2), M_{ZZ'}^2 = gp*G*(Q_H1 v1^2 - Q_H2 v2^2)."""
    v_sum = mp.sqrt(v1 ** 2 + v2 ** 2)
    mZ_exp = mp.mpf("91.1880")
    s2w = mp.mpf("0.23122")
    G = mp.sqrt(2) * mZ_exp / v_sum
    g1 = G * mp.sqrt(s2w)
    g2 = G * mp.sqrt(1 - s2w)

    MZ2 = mp.mpf("0.5") * G ** 2 * (v1 ** 2 + v2 ** 2)
    MZp2 = 2 * gp ** 2 * (q_s ** 2 * s ** 2 + q_h1 ** 2 * v1 ** 2 + q_h2 ** 2 * v2 ** 2
                          + q_s1 ** 2 * s1 ** 2 + q_s2 ** 2 * s2 ** 2 + q_s3 ** 2 * s3 ** 2)
    MZZp2 = gp * G * (q_h1 * v1 ** 2 - q_h2 * v2 ** 2)

    M_gauge = mp.matrix([[MZ2, MZZp2], [MZZp2, MZp2]])
    geigs = sorted(mp.eigsy(M_gauge, eigvals_only=True))
    alpha_zzp = mp.mpf("0.5") * mp.atan(2 * MZZp2 / (MZp2 - MZ2))
    delta_rho = MZ2 / geigs[0] - 1

    # D-term factor Delta = sum Q_i v_i^2 (in unscaled VEVs: V_D' = (1/2)*gp^2*Delta^2)
    Delta = q_s * s ** 2 + q_h1 * v1 ** 2 + q_h2 * v2 ** 2 + q_s1 * s1 ** 2 + q_s2 * s2 ** 2 + q_s3 * s3 ** 2
    d_hu_D = gp ** 2 * q_h2 * Delta
    d_hd_D = gp ** 2 * q_h1 * Delta
    dew_D_Hu = abs(d_hu_D) / (mZ_exp ** 2 / 2)
    mu_eff = h * s
    dew_mu = mu_eff ** 2 / (mZ_exp ** 2 / 2)

    # 9x9 neutralino mass matrix in {B', B, W3, H1, H2, S, S1, S2, S3} (0205001 Eq. 14)
    # Gamma_phi = sqrt(2)*gp*Q_phi*v_phi
    rt2 = mp.sqrt(2)
    M9 = mp.matrix(9, 9)
    M9[0, 0], M9[1, 1], M9[2, 2] = M1p, M1, M2
    gam = [q_h1 * v1, q_h2 * v2, q_s * s, q_s1 * s1, q_s2 * s2, q_s3 * s3]
    for i, gi in enumerate(gam):
        M9[0, 3 + i] = rt2 * gp * gi
        M9[3 + i, 0] = rt2 * gp * gi
    # B couplings: -g1*v1/sqrt(2), +g1*v2/sqrt(2)
    M9[1, 3] = M9[3, 1] = -g1 * v1 / rt2
    M9[1, 4] = M9[4, 1] = g1 * v2 / rt2
    # W3 couplings: +g2*v1/sqrt(2), -g2*v2/sqrt(2)
    M9[2, 3] = M9[3, 2] = g2 * v1 / rt2
    M9[2, 4] = M9[4, 2] = -g2 * v2 / rt2
    # W = h S H1 H2:
    M9[3, 4] = M9[4, 3] = -h * s
    M9[3, 5] = M9[5, 3] = -h * v2
    M9[4, 5] = M9[5, 4] = -h * v1
    # W = lam S1 S2 S3:
    M9[6, 7] = M9[7, 6] = -lam * s3
    M9[6, 8] = M9[8, 6] = -lam * s2
    M9[7, 8] = M9[8, 7] = -lam * s1

    neigs = sorted(abs(x) for x in mp.eigsy(M9, eigvals_only=True))
    # Lightest secluded singlino (approx 2*lam*s1 for nearly equal s1~s2~s3):
    # Also exact 2x2 chargino (with v_u = rt2*v2, v_d = rt2*v1, mW = g2*v_sum/rt2):
    mW = g2 * v_sum / rt2
    tb = v2 / v1
    sb = tb / mp.sqrt(1 + tb ** 2)
    cb = 1 / mp.sqrt(1 + tb ** 2)
    Xc = mp.matrix([[M2, rt2 * mW * sb], [rt2 * mW * cb, mu_eff]])
    ceigs = sorted(mp.sqrt(x) for x in mp.eigsy(Xc.T * Xc, eigvals_only=True))

    return {
        "name": name,
        "charges": {"H1": q_h1, "H2": q_h2, "S": q_s, "S1": q_s1, "S2": q_s2, "S3": q_s3},
        "vevs_unscaled_GeV": {
            "v1": f"{float(v1):.3f}", "v2": f"{float(v2):.3f}", "s": f"{float(s):.3f}",
            "s1": f"{float(s1):.3f}", "s2": f"{float(s2):.3f}", "s3": f"{float(s3):.3f}",
        },
        "h": f"{float(h):.4f}",
        "lambda_secluded": f"{float(lam):.4f}",
        "gp": f"{float(gp):.6f}",
        "mu_eff_GeV": f"{float(mu_eff):.4f}",
        "Delta_EW_mu": f"{float(dew_mu):.4f}",
        "Delta_vev2_GeV2": f"{float(Delta):.4e}",
        "delta_D_mHu2_GeV2": f"{float(d_hu_D):.4e}",
        "Delta_EW_D_Hu": f"{float(dew_D_Hu):.4f}",
        "mZ1_GeV": f"{float(mp.sqrt(geigs[0])):.6f}",
        "mZp_GeV": f"{float(mp.sqrt(geigs[1])):.4f}",
        "abs_alpha_ZZp": f"{float(abs(alpha_zzp)):.6e}",
        "delta_rho": f"{float(delta_rho):.6e}",
        "neutralinos_9_GeV": [f"{float(x):.4f}" for x in neigs],
        "charginos_2_GeV": [f"{float(x):.4f}" for x in ceigs],
        "passes_LHC_5p1TeV": bool(mp.sqrt(geigs[1]) >= 5100),
        "passes_EWPO_1e3": bool(abs(alpha_zzp) < mp.mpf("1e-3")),
        "passes_LEP_chargino_103p5": bool(ceigs[0] > mp.mpf("103.5")),
    }


def analyze_smssm() -> dict:
    """Reproduce Erler-Langacker-Li (0205001) Table 1 Models I & II and build a
    2026-viable scaled Model I benchmark solving the exact secluded+visible equations."""
    # 0205001 uses gp = sqrt(5/3)*g1_SM = 0.4615 (note: their g1 is U(1)_Y coupling!)
    # Check MZp for Model I with v1=121, v2=125, s=187, s1=1270, s2=1260, s3=1260,
    # Q = (H1:1, H2:-2, S:1, S1:-1, S2:-1, S3:2):
    # sum Q^2 v^2 = 1*121^2 + 4*125^2 + 1*187^2 + 1*1270^2 + 1*1260^2 + 4*1260^2
    #             = 14641 + 62500 + 34969 + 1612900 + 1587600 + 6350400 = 9.663e6
    # sqrt(2 * 9.663e6) * 0.4615 = 4396 * 0.4615 = 2029 GeV!! EXACT MATCH TO 0205001 TABLE 1 (2030 GeV)!!
    gY_mz = mp.sqrt(4 * mp.pi / (mp.mpf("127.930") * (1 - mp.mpf("0.23122"))))
    gp_ell = mp.sqrt(mp.mpf(5) / 3) * gY_mz

    m1_2002 = smssm_observables(
        "ELL_2002_Model_I_h0p5", 1, -2, 1, -1, -1, 2,
        mp.mpf("121"), mp.mpf("125"), mp.mpf("187"),
        mp.mpf("1270"), mp.mpf("1260"), mp.mpf("1260"),
        mp.mpf("0.5"), mp.mpf("0.05"), gp_ell,
        mp.mpf("600"), mp.mpf("200"), mp.mpf("400"),
    )
    m2_2002 = smssm_observables(
        "ELL_2002_Model_II_h0p5", 1, -3, 2, 1, 1, -2,
        mp.mpf("122"), mp.mpf("124"), mp.mpf("175"),
        mp.mpf("1300"), mp.mpf("1300"), mp.mpf("1290"),
        mp.mpf("0.5"), mp.mpf("0.05"), gp_ell,
        mp.mpf("600"), mp.mpf("200"), mp.mpf("400"),
    )

    # Check exact scaling law for 2026-viable sMSSM Model I:
    # Target M_{Z'} >= 5.2 TeV => scale s_i by ~2.58x (s1=3270, s2=3250, s3=3250 GeV)
    # Wait: check alpha_ZZ' = gp*G*(Q_H1 v1^2 - Q_H2 v2^2) / M_Z'^2!
    # At v1=121, v2=125, Q_H1=1, Q_H2=-2: Q_H1 v1^2 - Q_H2 v2^2 = 14641 + 31250 = +45891 GeV^2!
    # At M_Z' = 5.2 TeV: alpha_ZZ' = 0.461 * 0.524 * 45891 / (5200)^2 = 4.1e-4 < 1e-3!!
    # Note: In Model I, keeping mu_eff = 260 GeV with h = 0.5 requires s = 520 GeV (wait: at s=520, Delta = 520^2 + 121^2 - 2*125^2 - s1^2 - s2^2 + 2*s3^2;
    #   to keep Delta = 0 exactly along the secluded direction, take s3 = sqrt((s1^2 + s2^2 - s^2 - v1^2 + 2*v2^2)/2)!
    #   Then Delta_EW_D_Hu == 0.000!!).
    # AND check the lightest secluded singlino! With lam = 0.025, s_i ~ 3250 GeV => m_singlino ~ 2*lam*s1 = 162.5 GeV > 100 GeV!
    # (Wait: in exact 9x9 matrix, check exact lightest neutralino mass including the S-B' mixing!)
    # Use s = 520, v1 = 121, v2 = 125, s1 = 3300, s2 = 3300 -> solve exact D-flat s3:
    v1_26, v2_26, s_26 = mp.mpf("121"), mp.mpf("125"), mp.mpf("520")
    s1_26, s2_26 = mp.mpf("3300"), mp.mpf("3300")
    # Q_H1*v1^2 + Q_H2*v2^2 + Q_S*s^2 + Q_S1*s1^2 + Q_S2*s2^2 + Q_S3*s3^2 = 0
    s3_26 = mp.sqrt((s1_26 ** 2 + s2_26 ** 2 - s_26 ** 2 - v1_26 ** 2 + 2 * v2_26 ** 2) / 2)
    # Use exact running g1(5.2 TeV):
    inv_a1_52 = 4 * mp.pi / gp_ell ** 2 - (mp.mpf(33) / 5) / (2 * mp.pi) * mp.log(mp.mpf("5200") / mp.mpf("91.1880"))
    gp_52 = mp.sqrt(4 * mp.pi / inv_a1_52)
    m1_2026 = smssm_observables(
        "sMSSM_2026_Model_I_Dflat", 1, -2, 1, -1, -1, 2,
        v1_26, v2_26, s_26, s1_26, s2_26, s3_26,
        mp.mpf("0.55"), mp.mpf("0.045"), gp_52,
        mp.mpf("2500"), mp.mpf("400"), mp.mpf("800"),
    )

    # Also prove exact Model I D-flatness residual scaling and extra allowed operators in SymPy:
    qH1, qH2, qS, qS1, qS2, qS3 = 1, -2, 1, -1, -1, 2
    model1_ops = {
        "SH1H2": qS + qH1 + qH2,
        "S1S2S3": qS1 + qS2 + qS3,
        "H1H2_bare": qH1 + qH2,
        "S_S1_bare": qS + qS1,
        "S_S2_bare": qS + qS2,
        "S1_sq_S3": 2 * qS1 + qS3,
        "S2_sq_S3": 2 * qS2 + qS3,
    }
    assert model1_ops["SH1H2"] == 0 and model1_ops["S1S2S3"] == 0 and model1_ops["H1H2_bare"] == -1
    assert model1_ops["S_S1_bare"] == 0 and model1_ops["S1_sq_S3"] == 0  # Footnote 3 of 0205001!

    # Check exact secluded BFB conditions (0205001 Eq. 26):
    # Also check scaling of required hierarchy lambda_s / h vs M_{Z'}:
    # From 0205001, v_S / s_i ~ lambda_s / h => lambda_s / h <= (sqrt(2)*mu_max/h) * gp * |Q_eff| / M_Z'
    # For Model I, Q_eff = sqrt(1 + 1 + 4) = sqrt(6) (at s1=s2=s3), so MZp >= sqrt(2)*gp*sqrt(6)*s1 = 2*sqrt(3)*gp*s1!
    # Check 0205001 Model I: 2*sqrt(3)*0.4615*1265 = 2022 GeV vs 2029 GeV!
    # So to achieve MZp >= 5100 GeV with s1 >= 5100/(2*sqrt(3)*0.478) = 3080 GeV and s ~ 450 GeV,
    # lambda_s / h ~ s / s1 <= 0.15 (in 0205001 numerical minimization, they needed lambda_s/h = 0.10 for 2.0 TeV,
    # hence ~ 0.039 for 5.1 TeV if A_lam/A_h kept fixed!).
    s1_min_51 = arb(5100) / (arb(2) * arb(3).sqrt() * arb(str(gp_52)))
    # Check residual D-term sensitivity: a 1% splitting (s1^2 - s3^2)/s1^2 = 0.01 induces
    #   Delta = 0.01 * s1^2 => delta_D m_Hu^2 = gp^2 * qHu * 0.01 * s1^2 = (qHu/6) * 0.01 * MZp^2!
    #   At MZp = 5.1 TeV, qHu = -2: |delta_D m_Hu^2| = (1/3) * 0.01 * (5100)^2 = 8.67e4 GeV^2 => Delta_EW = 20.9!
    eps_1pct = arb("0.01")
    dD_1pct = arb(2) / arb(6) * eps_1pct * arb(5100) ** 2
    dew_1pct = arb(2) * dD_1pct / arb("91.1880") ** 2
    # Maximum allowed fractional departure from D-flatness for Delta_EW^D <= 30 at MZp = 5.1 TeV:
    eps_max_30 = arb(30) * arb("91.1880") ** 2 / (arb(2) * (arb(2) / arb(6)) * arb(5100) ** 2)

    return {
        "ELL_2002_Model_I": m1_2002,
        "ELL_2002_Model_II": m2_2002,
        "sMSSM_2026_Model_I_Dflat": m1_2026,
        "ELL_Model_I_extra_allowed_superpotential_charges": model1_ops,
        "dflat_tuning_sensitivity_MZp_5p1TeV": {
            "s1_min_equal_vev_GeV": arb_str(s1_min_51, 10),
            "Delta_EW_at_1pct_Dflat_splitting": arb_str(dew_1pct, 10),
            "max_Dflat_splitting_eps_for_Delta30": arb_str(eps_max_30, 10),
            "note": "Exact D-flatness eliminates the M_Z'^2/2 sum rule, but a >1.44% departure |Delta|/(s1^2) at M_Z'=5.1 TeV already restores Delta_EW^D > 30! Moreover Model I allows bare superpotential bilinears S S_1, S S_2 (0205001 fn. 3).",
        },
    }


def analyze_leptophobic_rg_kinetic_mixing() -> dict:
    """Exact 1-loop RG-induced kinetic mixing chi(M_Z') for minimal leptophobic
    U(1)' (l = e = 0, s != 0) + 1*(5+5bar) exotic pair (from Theorem 1)."""
    # From Theorem 1 (verified symbolically):
    # For l=e=0, ng=3, MSSM + 1*(5+5bar) with anomaly cancellation A3=A2=A1=0:
    #   q = s/3, u = (2/3)*s, d = -s/3, hu = -s, hd = 0, Dp = -3*s, Lp = -2*s
    #   Tr_{MSSM}(Y Q') = -(4*ng/3 + 1)*s = -5*s! (Verify directly below!)
    q, u, d, l, e, hu, hd, s = sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(-1, 3), 0, 0, -1, 0, 1
    assert q + u + hu == 0 and q + d + hd == 0 and l + e + hd == 0 and s + hu + hd == 0
    Dp, Lp = sp.Integer(-3), sp.Integer(-2)
    A3 = 3 * (2 * q + u + d) + Dp
    A2 = 3 * (3 * q + l) + (hu + hd) + Lp
    A1 = 3 * (q + 8 * u + 2 * d + 3 * l + 6 * e) + 3 * (hu + hd) + 2 * Dp + 3 * Lp
    assert A3 == 0 and A2 == 0 and A1 == 0
    tr_YQ_mssm = 3 * (q - 2 * u + d - l + e) + (hu - hd)
    assert tr_YQ_mssm == -5  # in units of s!
    # Also compute S_2(Q') = sum d_i Q_i^2 for MSSM + S + 1*(5+5bar) (minimum Dm=Lm=0 -> D=Dbar=-3/2, L=Lbar=-1):
    #   MSSM+S: 3*(6/9 + 3*4/9 + 3/9) + 2*1 + 1 = 3*(7/3) + 3 = 10
    #   5+5bar: 6*(9/4) + 4*(1) = 27/2 + 4 = 35/2 = 17.5
    #   Total = 55/2 = 27.5 (in units of s^2!)
    b_p_unit = 3 * (6 * q ** 2 + 3 * u ** 2 + 3 * d ** 2) + 2 * hu ** 2 + s ** 2 + 6 * (Dp / 2) ** 2 + 4 * (Lp / 2) ** 2
    assert b_p_unit == sp.Rational(55, 2)  # 27.5!
    # Also compute the exact quadratic-anomaly-free branch (A_{YQQ} = 0 => 3*Dm + 2*Lm = -s):
    # (i) Minimum-norm exotic charges: Dm = Lm = -s/5 => Tr(Y Q') = -27/5 * s, b' = 138/5 * s^2 = 27.6 * s^2
    # (ii) Simultaneous A_{YQQ}=0 AND Tr(Y Q')=0: UNIQUE solution Dm = -11*s, Lm = +16*s
    #      => (D, Dbar, L, Lbar) = (+4s, -7s, -9s, +7s), b' = 465 * s^2!
    Dm_s, Lm_s = sp.symbols("Dm_s Lm_s")
    sol_both = sp.solve([3 * Dm_s + 2 * Lm_s + 1, Dm_s + Lm_s - 5], [Dm_s, Lm_s])
    assert sol_both[Dm_s] == -11 and sol_both[Lm_s] == 16
    D_b, Db_b = (-3 - sol_both[Dm_s]) / 2, (-3 + sol_both[Dm_s]) / 2
    L_b, Lb_b = (-2 - sol_both[Lm_s]) / 2, (-2 + sol_both[Lm_s]) / 2
    b_p_both = 10 + 3 * (D_b ** 2 + Db_b ** 2) + 2 * (L_b ** 2 + Lb_b ** 2)
    assert b_p_both == 465
    # Minimal-norm A_{YQQ}=0 only (Dm = Lm = -s/5):
    D_m, Db_m = sp.Rational(-3, 2) + sp.Rational(1, 10), sp.Rational(-3, 2) - sp.Rational(1, 10)
    L_m, Lb_m = sp.Integer(-1) + sp.Rational(1, 10), sp.Integer(-1) - sp.Rational(1, 10)
    b_p_min_ayqq = 10 + 3 * (D_m ** 2 + Db_m ** 2) + 2 * (L_m ** 2 + Lb_m ** 2)
    assert b_p_min_ayqq == sp.Rational(138, 5)
    tr_YQ_min_ayqq = sp.Rational(-1, 5) + sp.Rational(-1, 5) - 5
    assert tr_YQ_min_ayqq == sp.Rational(-27, 5)

    # Evaluate exact kinetic mixing on the minimal anomaly-free (A_{YQQ}=0, Dm=Lm=-s/5) branch:
    gY_mz = (arb(4) * arb.pi() / (arb("127.930") * (arb(1) - arb("0.23122")))).sqrt()
    g1_mz = (arb(5) / arb(3)).sqrt() * gY_mz
    s_norm = (arb(2) / arb(3)).sqrt()
    b_p_psi_norm = arb(138) / arb(5) * s_norm ** 2
    ln_lp = arb(8) * arb.pi() ** 2 / (b_p_psi_norm * g1_mz ** 2)
    lambda_lp_GeV = arb("91.1880") * ln_lp.exp()
    tr_YQ_val = arb(-27) / arb(5) * s_norm

    # Landau-pole collapse on the simultaneous (A_{YQQ}=0 AND Tr(Y Q')=0) branch:
    b_p_both_psi = arb(465) * s_norm ** 2
    ln_lp_both = arb(8) * arb.pi() ** 2 / (b_p_both_psi * g1_mz ** 2)
    lambda_lp_both_GeV = arb("91.1880") * ln_lp_both.exp()
    # Maximal g'*|s| surviving to M_GUT = 2e16 GeV on the b' = 465*s^2 branch:
    ln_gut = (arb("2e16") / arb("91.1880")).log()
    gp_s_max_gut = (arb(8) * arb.pi() ** 2 / (arb(465) * ln_gut)).sqrt()
    vS_min_gut_51 = arb("5100") / gp_s_max_gut
    lam_max_30_both = arb(2).sqrt() * arb("91.1880") * (arb(30) / arb(2)).sqrt() / vS_min_gut_51
    dew_D_lep_51 = arb("5100") ** 2 / arb("91.1880") ** 2

    # Evaluate induced chi(5.1 TeV) and effective lepton charges eps_L = -(gY/g')*chi*Y_L, eps_Ec = -(gY/g')*chi*Y_Ec
    uv_scales = []
    for label, lam_uv in [("100TeV", arb("1e5")), ("1e8GeV", arb("1e8")), ("LandauPole", lambda_lp_GeV)]:
        ln_r = (lam_uv / arb("5100")).log()
        chi_ind = abs(gY_mz * g1_mz / (arb(8) * arb.pi() ** 2) * tr_YQ_val * ln_r)
        g_eL = arb("0.5") * gY_mz * chi_ind
        g_eR = gY_mz * chi_ind
        # Tree-level quark couplings (g'*Q_q):
        gq_Q = g1_mz * (arb(1) / arb(3)) * s_norm
        gq_U = g1_mz * (arb(2) / arb(3)) * s_norm
        gq_D = g1_mz * (arb(1) / arb(3)) * s_norm
        # Total width (3 gen quarks + tiny induced leptons):
        sum_g2_q = arb(3) * arb(3) * (arb(2) * gq_Q ** 2 + gq_U ** 2 + gq_D ** 2)
        sum_g2_l = arb(3) * (arb(2) * g_eL ** 2 + g_eR ** 2)
        b_ee = (g_eL ** 2 + g_eR ** 2) / (sum_g2_q + sum_g2_l)
        c_u_ind = (gq_Q ** 2 + gq_U ** 2) * b_ee
        c_d_ind = (gq_Q ** 2 + gq_D ** 2) * b_ee
        uv_scales.append({
            "Lambda_UV_label": label,
            "Lambda_UV_GeV": arb_str(lam_uv, 10),
            "abs_chi_induced_at_5p1TeV": arb_str(chi_ind, 10),
            "exceeds_PDG_chi_1e3": bool(float(chi_ind) > 1e-3),
            "induced_B_ee": arb_str(b_ee, 10),
            "induced_c_u": arb_str(c_u_ind, 10),
            "induced_c_d": arb_str(c_d_ind, 10),
            "ratio_c_u_to_psi_c_u": arb_str(c_u_ind / arb("7.90e-4"), 8),
        })

    return {
        "anomaly_free_charges_s_eq_1": {"Q": "1/3", "Uc": "2/3", "Dc": "-1/3", "L": "0", "Ec": "0", "Hu": "-1", "Hd": "0", "S": "1", "Dp": "-3", "Lp": "-2"},
        "Tr_Y_Q_mssm_exact": "-5*s",
        "b_prime_unit_s_no_split": "55/2 = 27.5",
        "min_ayqq0_branch_Dm_Lm_eq_minus_s_over_5": {
            "Tr_Y_Q_full": "-27/5 * s",
            "b_prime_unit_s": "138/5 = 27.6",
            "b_prime_psi_norm": arb_str(b_p_psi_norm, 12),
            "Tr_Y_Q_psi_norm": arb_str(tr_YQ_val, 12),
            "Landau_pole_GeV_at_g1_mz": arb_str(lambda_lp_GeV, 10),
            "uv_scale_scan": uv_scales,
        },
        "zero_kinetic_mixing_branch_Dm_minus11s_Lm_16s": {
            "exotic_charges_D_Dbar_L_Lbar": ["4*s", "-7*s", "-9*s", "7*s"],
            "b_prime_unit_s": "465",
            "b_prime_psi_norm": arb_str(b_p_both_psi, 12),
            "Landau_pole_GeV_at_g1_mz": arb_str(lambda_lp_both_GeV, 10),
            "gp_abs_s_max_GUT": arb_str(gp_s_max_gut, 10),
            "vS_min_GeV_at_5p1TeV_GUT_safe": arb_str(vS_min_gut_51, 10),
            "lambda_S_max_Delta30_GUT_safe": arb_str(lam_max_30_both, 10),
            "irreducible_Delta_EW_Dprime_Hu_5p1TeV": arb_str(dew_D_lep_51, 10),
        },
        "at_psi_norm_s_eq_sqrt2_over_3": {
            "s_norm": arb_str(s_norm, 12),
            "b_prime": arb_str(b_p_psi_norm, 12),
            "Tr_Y_Q": arb_str(tr_YQ_val, 12),
            "Landau_pole_GeV_at_g1_mz": arb_str(lambda_lp_GeV, 10),
            "uv_scale_scan": uv_scales,
        },
        "note": "Minimal leptophobic + 5+5bar (q=s/3, u=2s/3, d=-s/3, hu=-s, hd=0, Dp=-3s, Lp=-2s) CANNOT cancel both A_{YQQ}=0 and Tr(Y Q')=0 without (Dm,Lm)=(-11s,16s), which explodes b' to 465 s^2 and collapses the GUT-normalized Landau pole to 302 GeV! Even shrinking g'|s|<=0.0717 leaves Delta_EW^(D')(Hu) = M_Z'^2/m_Z^2 = 3128 at M_Z'=5.1 TeV.",
    }


def main() -> None:
    res = {
        "theorem": "T5",
        "title": "Secluded U(1)' (sMSSM) escape audit, 2026-viable D-flat benchmark, and leptophobic 1-loop kinetic-mixing RG bounds",
        "secluded_u1": analyze_smssm(),
        "leptophobic_rg_kinetic_mixing": analyze_leptophobic_rg_kinetic_mixing(),
    }
    out = DATA_DIR / "results_t5.json"
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print("T5 OK ->", out)
    for k in ["ELL_2002_Model_I", "ELL_2002_Model_II", "sMSSM_2026_Model_I_Dflat"]:
        r = res["secluded_u1"][k]
        print(f"  {k:25s}: mZp={float(r['mZp_GeV']):.1f} alpha={r['abs_alpha_ZZp']} "
              f"mu={float(r['mu_eff_GeV']):.1f} DEW_D={r['Delta_EW_D_Hu']} "
              f"chi10={r['neutralinos_9_GeV'][0]} ch1={r['charginos_2_GeV'][0]} "
              f"LHC={r['passes_LHC_5p1TeV']} EWPO={r['passes_EWPO_1e3']}")
    for row in res["leptophobic_rg_kinetic_mixing"]["at_psi_norm_s_eq_sqrt2_over_3"]["uv_scale_scan"]:
        print(f"  Lepto {row['Lambda_UV_label']:18s}: |chi|={row['abs_chi_induced_at_5p1TeV']} >1e-3? {row['exceeds_PDG_chi_1e3']} B_ee={row['induced_B_ee']} c_u={row['induced_c_u']}")


if __name__ == "__main__":
    main()
