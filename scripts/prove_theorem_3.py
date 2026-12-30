#!/usr/bin/env python3
"""Theorem 3: Naturalness-Collider-Perturbativity Tension Theorem for minimal
single-singlet gauged U(1)' solutions to the MSSM mu problem under Dec 2026
LHC Run 3+2 SM-only-decay dilepton bounds (CMS 2612.24851, ATLAS 2607.28334):
  - Exact |mu_eff| and Delta_EW^mu lower bounds and naturalness ceiling on lambda_S
    (assuming SM-only Z' decays; open N^c, sparticle, or exotic channels lower B(ll) and relax bounds)
  - Exact universal D-term sum rule: delta_D m_Hu^2 + delta_D m_Hd^2 = -M_{Z',S}^2 / 2
  - Exact D-term fine-tuning floor at fixed M_{Z',S} (charge-ratio optimal bound!)
  - Exact sfermion D-term sum rules and tachyon-prevention soft-mass floors
  - Exact coupled 1-loop RG Landau-pole ceiling on lambda_S(M_Z) vs tan(beta)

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


def prove_dterm_sum_rules_symbolic() -> dict:
    """Prove exact Higgs and sfermion U(1)' D-term sum rules in SymPy."""
    qHu, qHd, qS, qQ, qUc, qDc, qL, qEc = sp.symbols("qHu qHd qS qQ qUc qDc qL qEc", real=True)
    gp, vS, vu, vd, sb, cb, v = sp.symbols("gp vS vu vd sb cb v", positive=True)

    # V_D' = (1/2) * gp^2 * (sum_i q_i |phi_i|^2)^2
    # Neutral components: H_u^0 = vu/sqrt(2), H_d^0 = vd/sqrt(2), S = vS/sqrt(2)
    # Scalar mass-squared shift from V_D' for field phi_i at (vu, vd, vS):
    #   delta_D m_i^2 = gp^2 * q_i * (qHu*vu^2/2 + qHd*vd^2/2 + qS*vS^2/2)
    # In the vS >> v limit, let MZp_S^2 = gp^2 * qS^2 * vS^2 = M_Z'^2 - gp^2*v^2*(qHu^2 sb^2 + qHd^2 cb^2):
    D_S = sp.Rational(1, 2) * gp ** 2 * qS * vS ** 2
    dHu = qHu * D_S
    dHd = qHd * D_S
    dQ = qQ * D_S
    dUc = qUc * D_S
    dDc = qDc * D_S
    dL = qL * D_S
    dEc = qEc * D_S
    MZp_S_sq = gp ** 2 * qS ** 2 * vS ** 2

    # Substitute gauge invariance: qHu + qHd + qS = 0, qQ+qUc+qHu=0, qQ+qDc+qHd=0, qL+qEc+qHd=0
    gi = {qHd: -qS - qHu, qUc: -qQ - qHu, qDc: -qQ + qS + qHu, qEc: -qL + qS + qHu}
    sum_H = sp.simplify((dHu + dHd).subs(gi) / MZp_S_sq)
    sum_stop = sp.simplify((dQ + dUc + dHu).subs(gi))
    sum_sbot = sp.simplify((dQ + dDc + dHd).subs(gi))
    sum_stau = sp.simplify((dL + dEc + dHd).subs(gi))

    assert sum_H == sp.Rational(-1, 2), f"Expected -1/2, got {sum_H}"
    assert sum_stop == 0 and sum_sbot == 0 and sum_stau == 0

    # Minimization of max(|x|, |1+x|/t^2) where x = qHu/qS, t = tan(beta):
    # Optimal x satisfies |x| = |1+x|/t^2 with x in (-1, 0): -x = (1+x)/t^2 => x = -1/(1+t^2)!
    # Value: |x| = 1/(1+t^2), so min Delta_EW^(D') = (2/mZ^2) * (MZp_S^2 / 2) / (1+t^2) = MZp_S^2 / (mZ^2 * (1 + t^2))!
    x, t = sp.symbols("x t", real=True, positive=True)
    x_opt = sp.solve(x - (1 - x) / t ** 2, x)[0]
    assert sp.simplify(x_opt - 1 / (1 + t ** 2)) == 0
    return {
        "higgs_sum_rule": "delta_D m_Hu^2 + delta_D m_Hd^2 = -(1/2) * M_{Z',S}^2",
        "higgs_sum_ratio_exact": str(sum_H),
        "stop_sum_rule_residual": str(sum_stop),
        "sbottom_sum_rule_residual": str(sum_sbot),
        "stau_sum_rule_residual": str(sum_stau),
        "optimal_minus_qHu_over_qS": str(x_opt),
        "optimal_Delta_EW_Dprime_formula": "M_{Z',S}^2 / (m_Z^2 * (1 + tan^2(beta)))",
    }


def rk4_1loop_rge(tan_beta: float, g_prime_mz: float, lam_s_mz: float,
                  b_prime: float, b_sm: tuple[float, float, float],
                  c_lam_gp: float, m_z: float = 91.1880, m_gut: float = 2e16,
                  n_steps: int = 2000) -> dict:
    """1-loop coupled SUSY RGEs for (g1, g2, g3, gp, yt, lam_S) from M_Z to M_GUT.
    Convention: dg/dt = g * beta_1 / (16*pi^2), t = ln(Q / M_Z).
      b_sm = (b1, b2, b3): MSSM = (33/5, 1, -3); E6SSM = (33/5+3, 1+3, -3+3) = (48/5, 4, 0)
        Wait: check exact E6SSM + H': 3*(5+5bar) shifts all by +3, plus extra (H_u', H_d') shifts (b1,b2) by (3/5, 1)!
      16*pi^2 * d(yt)/dt = yt * (6*yt^2 + lam_S^2 - 16/3*g3^2 - 3*g2^2 - 13/15*g1^2 - 2*c_yt_gp*gp^2)
      16*pi^2 * d(lam_S)/dt = lam_S * (4*lam_S^2 + 3*yt^2 - 3*g2^2 - 3/5*g1^2 - 2*c_lam_gp*gp^2)
      Note: For E6 with complete 27's, sum Q^2 of (Q, Uc, Hu) = sum Q^2 of (S, Hu, Hd) = 6/24 = 1/4 for Q_psi,
            and for Q_chi: (1+1+4)/40 = 6/40 = 3/20 (yt) and (0+4+4)/40 = 8/40 = 1/5 (lam_S)!
      Also note: E6SSM has 3 generations of P, Pc coupled to S via kappa_i S P_i P_i^c; we set kappa_i=0
      for the conservative UPPER bound on lambda_S(M_Z) (nonzero kappa_i makes the ceiling strictly tighter!).
    """
    a_em_inv = 127.930
    s2w = 0.23122
    alpha_s = 0.1180
    e2 = 4.0 * math.pi / a_em_inv
    g1_0 = math.sqrt((5.0 / 3.0) * e2 / (1.0 - s2w))
    g2_0 = math.sqrt(e2 / s2w)
    g3_0 = math.sqrt(4.0 * math.pi * alpha_s)
    v = 246.21965
    # Running MS-bar top mass at M_Z ~ 163.5 GeV (conservative; pole 172.57 gives higher y_t & tighter ceiling)
    m_t_run = 163.5
    sb = tan_beta / math.sqrt(1.0 + tan_beta ** 2)
    yt_0 = math.sqrt(2.0) * m_t_run / (v * sb)

    t_max = math.log(m_gut / m_z)
    dt = t_max / n_steps
    inv16 = 1.0 / (16.0 * math.pi ** 2)
    b1, b2, b3 = b_sm
    c_yt_gp = c_lam_gp  # passed explicitly for each model (tuple or float)
    if isinstance(c_lam_gp, tuple):
        c_yt_gp, c_l_gp = c_lam_gp
    else:
        c_yt_gp, c_l_gp = c_lam_gp, c_lam_gp

    def rhs(y):
        g1, g2, g3, gp, yt, ls = y
        g1s, g2s, g3s, gps, yts, lss = g1 * g1, g2 * g2, g3 * g3, gp * gp, yt * yt, ls * ls
        dg1 = g1 * (b1 * g1s) * inv16
        dg2 = g2 * (b2 * g2s) * inv16
        dg3 = g3 * (b3 * g3s) * inv16
        dgp = gp * (b_prime * gps) * inv16
        dyt = yt * (6.0 * yts + lss - (16.0 / 3.0) * g3s - 3.0 * g2s - (13.0 / 15.0) * g1s - 2.0 * c_yt_gp * gps) * inv16
        dls = ls * (4.0 * lss + 3.0 * yts - 3.0 * g2s - (3.0 / 5.0) * g1s - 2.0 * c_l_gp * gps) * inv16
        return (dg1, dg2, dg3, dgp, dyt, dls)

    y = [g1_0, g2_0, g3_0, g_prime_mz, yt_0, lam_s_mz]
    blowup = False
    for _ in range(n_steps):
        k1 = rhs(y)
        y2 = [y[i] + 0.5 * dt * k1[i] for i in range(6)]
        if max(abs(x) for x in y2) > 10.0:
            blowup = True
            break
        k2 = rhs(y2)
        y3 = [y[i] + 0.5 * dt * k2[i] for i in range(6)]
        if max(abs(x) for x in y3) > 10.0:
            blowup = True
            break
        k3 = rhs(y3)
        y4 = [y[i] + dt * k3[i] for i in range(6)]
        if max(abs(x) for x in y4) > 10.0:
            blowup = True
            break
        k4 = rhs(y4)
        y = [y[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(6)]
        if max(abs(x) for x in y) > math.sqrt(4.0 * math.pi):
            blowup = True
            break
    return {"blowup": blowup, "y_final": y}


def find_max_lambda_s(tan_beta: float, g_prime_mz: float, b_prime: float,
                      b_sm: tuple[float, float, float], c_gp: tuple[float, float]) -> float:
    """Bisection for maximal perturbative lambda_S(M_Z) with all couplings <= sqrt(4*pi) up to M_GUT."""
    if rk4_1loop_rge(tan_beta, g_prime_mz, 1e-4, b_prime, b_sm, c_gp)["blowup"]:
        return 0.0
    lo, hi = 1e-4, 1.5
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        if rk4_1loop_rge(tan_beta, g_prime_mz, mid, b_prime, b_sm, c_gp)["blowup"]:
            hi = mid
        else:
            lo = mid
    return lo


def main() -> None:
    dterm_proof = prove_dterm_sum_rules_symbolic()

    # Constants
    mZ = arb("91.1880")
    v = arb("246.21965")
    g1_mz = (arb(5) / arb(3) * arb(4) * arb.pi() / (arb("127.930") * (arb(1) - arb("0.23122")))).sqrt()
    # 1-loop MSSM running g1 at 5.1 TeV
    t_51 = (arb("5100") / mZ).log()
    inv_a1_51 = arb(4) * arb.pi() / g1_mz ** 2 - arb(33) / arb(5) / (arb(2) * arb.pi()) * t_51
    g1_51 = (arb(4) * arb.pi() / inv_a1_51).sqrt()

    # E6 models that forbid bare mu (theta_E != 0):
    # Note published Dec 2026 95% CL limits:
    #   CMS 2612.24851 Table 2: Z'_psi >= 5.1 TeV (obs), 5.3 TeV (exp); Z'_SSM >= 5.9 TeV
    #   ATLAS 2607.28334 Table 3: Z'_chi >= 5.1 TeV, Z'_psi >= 4.8 TeV
    #   CMS 2612.24851 Fig. 6 prose: "exceed 5 TeV for all benchmark trajectories" -> use 5.0 TeV conservative for eta, S, N,
    #                                and 5.1 TeV exact Table 2 for psi!
    models = {
        "psi": {"th": mp.pi / 2, "mZp_min_GeV": "5100", "limit_src": "CMS 2612.24851 Table 2 (obs 95% CL)"},
        "N":   {"th": mp.atan(mp.sqrt(15)), "mZp_min_GeV": "5000", "limit_src": "CMS 2612.24851 Fig. 6 (>5 TeV all E6)"},
        "eta": {"th": -mp.atan(mp.sqrt(mp.mpf(5) / 3)), "mZp_min_GeV": "5000", "limit_src": "CMS 2612.24851 Fig. 6 (>5 TeV all E6)"},
        "S":   {"th": mp.atan(mp.sqrt(15) / 9), "mZp_min_GeV": "5000", "limit_src": "CMS 2612.24851 Fig. 6 (>5 TeV all E6)"},
    }

    tension_table = {}
    for name, info in models.items():
        th_mp = info["th"]
        c_th = arb(str(mp.cos(th_mp)))
        s_th = arb(str(mp.sin(th_mp)))
        s6 = arb(2) * arb(6).sqrt()
        s10 = arb(2) * arb(10).sqrt()

        def q_e6(ph: int, ch: int) -> arb:
            return arb(ch) * c_th / s10 + arb(ph) * s_th / s6

        qQ = q_e6(1, -1)
        qUc = q_e6(1, -1)
        qDc = q_e6(1, 3)
        qL = q_e6(1, 3)
        qEc = q_e6(1, -1)
        qHu = q_e6(-2, 2)
        qHd = q_e6(-2, -2)
        qS = q_e6(4, 0)

        mZp_min = arb(info["mZp_min_GeV"])
        # Use tan(beta)=10 for v^2 EW subtraction (tiny ~0.04% effect)
        tb10 = arb(10)
        sb2 = tb10 ** 2 / (arb(1) + tb10 ** 2)
        cb2 = arb(1) / (arb(1) + tb10 ** 2)
        mZp_S_sq = mZp_min ** 2 - g1_51 ** 2 * v ** 2 * (qHu ** 2 * sb2 + qHd ** 2 * cb2)
        mZp_S = mZp_S_sq.sqrt()
        vS_min = mZp_S / (g1_51 * abs(qS))

        # |mu_eff| = lambda_S * vS / sqrt(2)
        mu_at_lam01 = arb("0.1") * vS_min / arb(2).sqrt()
        mu_at_lam05 = arb("0.5") * vS_min / arb(2).sqrt()
        dew_mu_01 = arb(2) * mu_at_lam01 ** 2 / mZ ** 2
        dew_mu_05 = arb(2) * mu_at_lam05 ** 2 / mZ ** 2

        # Naturalness ceiling on lambda_S for Delta_EW^mu <= 30 (and <= 100):
        mu_max_30 = mZ * (arb(30) / arb(2)).sqrt()
        mu_max_100 = mZ * (arb(100) / arb(2)).sqrt()
        lam_max_30 = arb(2).sqrt() * mu_max_30 / vS_min
        lam_max_100 = arb(2).sqrt() * mu_max_100 / vS_min

        # Exact D-term shift on Hu, Hd, and all sfermions:
        dHu_over_M2 = qHu / (arb(2) * qS)
        dHd_over_M2 = qHd / (arb(2) * qS)
        assert abs(dHu_over_M2 + dHd_over_M2 + arb("0.5")) < arb("1e-70")
        dHu_TeV2 = dHu_over_M2 * mZp_S_sq / arb("1e6")
        dHd_TeV2 = dHd_over_M2 * mZp_S_sq / arb("1e6")
        dew_D_Hu = arb(2) * abs(dHu_over_M2 * mZp_S_sq) / mZ ** 2
        dew_D_Hd_tb10 = arb(2) * abs(dHd_over_M2 * mZp_S_sq) / (mZ ** 2 * tb10 ** 2)
        dew_D_tb10 = max(dew_D_Hu, dew_D_Hd_tb10)

        # Sfermion D-term shifts & tachyon-prevention soft-mass floors at M_{Z'}^{min}:
        sf_shifts = {}
        sf_tachyon_floors = {}
        for f_name, qf in [("Q", qQ), ("Uc", qUc), ("Dc", qDc), ("L", qL), ("Ec", qEc)]:
            ratio = qf / (arb(2) * qS)
            sf_shifts[f_name] = arb_str(ratio, 12)
            if float(ratio) < 0:
                sf_tachyon_floors[f_name] = arb_str((-ratio * mZp_S_sq).sqrt(), 12)
            else:
                sf_tachyon_floors[f_name] = "0"

        # F-term Higgs mass shift squared at lam_max_30 (upper bound at tan(beta)=1, sin(2beta)=1):
        # delta m_h^2 (F-term) <= (1/2) * lambda_S^2 * v^2  (with v = 246.22 GeV!)
        dmh2_F_max30 = arb("0.5") * lam_max_30 ** 2 * v ** 2
        dmh_F_max30 = (arb("91.1880") ** 2 + dmh2_F_max30).sqrt() - arb("91.1880")

        # Also check with g'(M_Z) vs g'(5.1 TeV) and exact RG b' = 10/3..9:
        tension_table[name] = {
            "limit_source": info["limit_src"],
            "mZp_min_GeV": info["mZp_min_GeV"],
            "mZp_S_GeV": arb_str(mZp_S, 12),
            "qS": arb_str(qS, 14),
            "qHu_over_qS": arb_str(qHu / qS, 14),
            "qHd_over_qS": arb_str(qHd / qS, 14),
            "vS_min_GeV": arb_str(vS_min, 12),
            "mu_min_lam0p1_GeV": arb_str(mu_at_lam01, 12),
            "Delta_EW_mu_lam0p1": arb_str(dew_mu_01, 12),
            "mu_min_lam0p5_GeV": arb_str(mu_at_lam05, 12),
            "Delta_EW_mu_lam0p5": arb_str(dew_mu_05, 12),
            "lambda_S_max_Delta30": arb_str(lam_max_30, 12),
            "lambda_S_max_Delta100": arb_str(lam_max_100, 12),
            "max_F_term_mh_boost_GeV_at_Delta30": arb_str(dmh_F_max30, 10),
            "delta_D_mHu2_over_M2": arb_str(dHu_over_M2, 14),
            "delta_D_mHd2_over_M2": arb_str(dHd_over_M2, 14),
            "delta_D_mHu2_TeV2": arb_str(dHu_TeV2, 10),
            "delta_D_mHd2_TeV2": arb_str(dHd_TeV2, 10),
            "Delta_EW_Dprime_Hu": arb_str(dew_D_Hu, 12),
            "Delta_EW_Dprime_Hd_tb10": arb_str(dew_D_Hd_tb10, 12),
            "Delta_EW_Dprime_tb10": arb_str(dew_D_tb10, 12),
            "sfermion_delta_D_over_M2": sf_shifts,
            "sfermion_m0_tachyon_floor_GeV": sf_tachyon_floors,
        }

    # Universal charge-optimized D-term floor at M_Z' = 5.1 TeV across tan(beta):
    opt_floor = {}
    mZp_ref = arb("5100")
    for tb_s in ["2", "5", "10", "20", "30", "50"]:
        tb = arb(tb_s)
        d_opt = mZp_ref ** 2 / (mZ ** 2 * (arb(1) + tb ** 2))
        opt_floor[tb_s] = {
            "optimal_qHu_over_qS": arb_str(arb(-1) / (arb(1) + tb ** 2), 10),
            "min_Delta_EW_Dprime": arb_str(d_opt, 10),
            "implied_mHd_soft_min_GeV": arb_str((arb("0.5") * tb ** 2 / (arb(1) + tb ** 2)).sqrt() * mZp_ref, 10),
        }

    # Coupled 1-loop RG upper bound on lambda_S(M_Z) (Landau pole below 2e16 GeV)
    # Compare: (a) NMSSM/MSSM+S (g'=0), (b) UMSSM U(1)_psi (minimal b'=10/3),
    #          (c) E6SSM U(1)_N (3x27 + H', b'=9+13/20=9.65), (d) E6 U(1)_psi (3x27, b'=9)
    rg_cases = {
        "MSSM_plus_S_g0": (0.0, 0.0, (33.0 / 5.0, 1.0, -3.0), (0.0, 0.0)),
        "UMSSM_psi_minimal": (float(g1_mz), 10.0 / 3.0, (33.0 / 5.0, 1.0, -3.0), (0.25, 0.5)),
        "E6_3x27_psi": (float(g1_mz), 9.0, (48.0 / 5.0, 4.0, 0.0), (0.25, 0.5)),
        "E6SSM_3x27_Hprime_N": (float(g1_mz), 9.65, (33.0 / 5.0 + 3.6, 1.0 + 4.0, -3.0 + 3.0), (3.0 / 20.0, 19.0 / 20.0)),
    }
    # Check c_yt_gp = Q_Q^2 + Q_Uc^2 + Q_Hu^2 and c_lam_gp = Q_S^2 + Q_Hu^2 + Q_Hd^2:
    #   U(1)_psi (norm 24): yt -> (1+1+4)/24 = 6/24 = 1/4 = 0.25; lam_S -> (16+4+4)/24 = 24/24 = 1.0!
    #     WAIT! Check factor of 2 in RGE: in SUSY 1-loop anomalous dimension gamma_i = (1/16pi^2) (sum |y|^2 - 2 g^2 C2(i))!
    #     So for W = lam S Hu Hd, gamma_S + gamma_Hu + gamma_Hd contributes -2*(Q_S^2 + Q_Hu^2 + Q_Hd^2)*gp^2!
    #     Thus c_lam_gp = Q_S^2 + Q_Hu^2 + Q_Hd^2 = 1.0 for U(1)_psi (NOT 0.5!!), and
    #          for U(1)_N (norm 40): Q = 1, Uc = 1, Hu = -2, Hd = -3, S = 5:
    #          c_yt_gp = (1 + 1 + 4)/40 = 6/40 = 3/20 = 0.15!
    #          c_lam_gp = (25 + 4 + 9)/40 = 38/40 = 19/20 = 0.95!
    rg_cases["UMSSM_psi_minimal"] = (float(g1_mz), 10.0 / 3.0, (33.0 / 5.0, 1.0, -3.0), (0.25, 1.0))
    rg_cases["E6_3x27_psi"] = (float(g1_mz), 9.0, (48.0 / 5.0, 4.0, 0.0), (0.25, 1.0))
    rg_cases["E6SSM_3x27_Hprime_N"] = (float(g1_mz), 9.65, (33.0 / 5.0 + 3.6, 1.0 + 4.0, -3.0 + 3.0), (0.15, 0.95))

    rg_results = {}
    for cname, (gp0, bp, bsm, cgp) in rg_cases.items():
        tb_map = {}
        for tb in [1.5, 2.0, 3.0, 5.0, 10.0, 30.0]:
            lmax = find_max_lambda_s(tb, gp0, bp, bsm, cgp)
            tb_map[f"{tb:g}"] = f"{lmax:.6f}"
        rg_results[cname] = tb_map

    res = {
        "theorem": "T3",
        "title": "Naturalness-collider-perturbativity tension theorem under Dec 2026 LHC Run 3+2 SM-only-decay Z' bounds",
        "inputs": {
            "mZ_GeV": arb_str(mZ, 10),
            "v_GeV": arb_str(v, 10),
            "g1_mz": arb_str(g1_mz, 12),
            "g1_5p1TeV_mssm_1loop": arb_str(g1_51, 12),
            "decay_assumption": "SM-only Z' decays (zero BR to nu_R, higgsinos/gauginos, sfermions, or exotics); open non-SM channels lower B(ll) and relax M_Z', v_S, D-term, and tachyon bounds while raising lambda_S^max.",
        },
        "dterm_sum_rules": dterm_proof,
        "e6_tension_table": tension_table,
        "optimal_Dterm_floor_at_5p1TeV": opt_floor,
        "lambda_S_1loop_RG_ceiling": rg_results,
    }
    out = DATA_DIR / "results_t3.json"
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print("T3 OK ->", out)
    for nm, row in tension_table.items():
        print(f"  {nm:3s}: vS>={float(row['vS_min_GeV']):.1f} GeV, lam<= {float(row['lambda_S_max_Delta30']):.4f} (D<=30), Delta_D(Hu)={float(row['Delta_EW_Dprime_Hu']):.1f}, tachyon={ {k:v for k,v in row['sfermion_m0_tachyon_floor_GeV'].items() if v!='0'} }")
    print("  RG lam_S max (tb=2): MSSM+S=", rg_results["MSSM_plus_S_g0"]["2"],
          "UMSSM_psi=", rg_results["UMSSM_psi_minimal"]["2"],
          "E6SSM_N=", rg_results["E6SSM_3x27_Hprime_N"]["2"])


if __name__ == "__main__":
    main()
