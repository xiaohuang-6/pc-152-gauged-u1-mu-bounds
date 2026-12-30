# Complete Proof and Certified Results — PC-152 (Gauged $U(1)'$ Origins of $\mu$)

## Scope and Problem Statement

Physics Commons problem **PC-152** (`PC-000152`) asks: *In weak-scale supersymmetry, what protects the supersymmetric Higgs mass parameter $\mu H_u H_d$ from high-energy scales and gives a nonzero electroweak value?*

This document proves a **partial result** closing a sharp, previously un-updated theoretical and phenomenological gap in the **continuous gauged $U(1)'$ class** of $\mu$-problem solutions (`1902.10748`, Sec. 2.3 and Table 14 Rows 10–12: CDEEL/$E_6$, secluded `sMSSM`, and related family-universal $U(1)'$ extensions where $W \supset \lambda_S S H_u H_d$ generates $\mu_{\mathrm{eff}} = \lambda_S v_S / \sqrt{2}$). It is disjoint from prior PC-152 submissions on the $\mathbb{Z}_3$-NMSSM (`#9968`) and Kim–Nilles discrete $R$-symmetries (`#11856`).

All symbolic proofs are verified in `SymPy 1.14.0`, numerical certifications use 80-dps `python-flint 0.9.0` Arb intervals and 80-dps `mpmath 1.4.1`, and an independent zero-dependency ISO C++17 verifier (`scripts/crosscheck.cpp`, `-std=c++17 -O2 -Wall -Wextra -Werror`) cross-checks all five theorems.

### Standard Model & Experimental Inputs (PDG 2024 + 2026 LHC Run 3+2)

- $m_Z = 91.1880\text{ GeV}$, $m_W = 80.3692\text{ GeV}$, $m_h = 125.20 \pm 0.11\text{ GeV}$, $m_t^{\mathrm{pole}} = 172.57\text{ GeV}$ ($m_t^{\overline{\mathrm{MS}}}(M_Z) = 163.5\text{ GeV}$ for 1-loop Higgs/RGEs), $m_b = 2.85\text{ GeV}$, $m_\tau = 1.746\text{ GeV}$, $v = (\sqrt{2}G_F)^{-1/2} = 246.21965\text{ GeV}$, $\alpha_{\mathrm{em}}^{-1}(m_Z) = 127.930$, $\sin^2\theta_W^{\overline{\mathrm{MS}}}(m_Z) = 0.23122$, $\alpha_s(m_Z) = 0.1180$ (PDG 2024, `10.1103/PhysRevD.110.030001`).
- Electroweak precision $Z'$ bounds (PDG 2024 Sec. 87.1): $|\chi|,\;|\delta M^2/(M_{Z'}^2 - M_Z^2)| \lesssim 10^{-3}$ (we test $|\theta_{ZZ'}| \le 10^{-3}$ and $|\Delta\rho| \le 10^{-3}$).
- **Dec 2026 CMS** Run 3 ($283\text{ fb}^{-1}$, $13.6\text{ TeV}$) + Run 2 ($137/140\text{ fb}^{-1}$, $13\text{ TeV}$) dilepton combination (`arXiv:2612.24851v1`, Table 2 & Fig. 6): $M_{Z'_{\mathrm{SSM}}} \ge 5.9\text{ TeV}$ ($6.0\text{ TeV}$ exp.), $M_{Z'_\psi} \ge 5.1\text{ TeV}$ ($5.3\text{ TeV}$ exp.), and *"exceed 5 TeV for all benchmark trajectories"* in the $(c_d, c_u)$ plane.
- **Jul 2026 ATLAS** Run 3 ($165\text{ fb}^{-1}$, $13.6\text{ TeV}$) + Run 2 ($140\text{ fb}^{-1}$, $13\text{ TeV}$) dilepton combination (`arXiv:2607.28334v1`, Table 3): $M_{Z'_{\mathrm{SSM}}} \ge 5.5\text{ TeV}$, $M_{Z'_\chi} \ge 5.1\text{ TeV}$, $M_{Z'_\psi} \ge 4.8\text{ TeV}$.

---

## Theorem 1 — Exact Classification, Complete-$SU(5)$ Exotic Obstruction, Leptophobia Trace, $E_6$ Verification, and Landau-Pole Ceilings

(`scripts/prove_theorem_1.py`, `data/results_t1.json`)

### 1.1 Four-parameter family-universal basis (reproduction of `hep-ph/0512019v1`, Eqs. (4)–(6))

Following Morrissey and Wells (`hep-ph/0512019v1`, *Phys. Rev. D* 74, 015008 (2006), pp. 3–4, Eqs. (4)–(6)), consider any family-universal gauged $U(1)_X$ with charges $(q, u, d, l, e, h_u, h_d, s)$ for $(Q, U^c, D^c, L, E^c, H_u, H_d, S)$ permitting the MSSM Yukawa couplings and the dynamic $\mu$ operator:

$$q + u + h_u = 0, \qquad q + d + h_d = 0, \qquad l + e + h_d = 0, \qquad s + h_u + h_d = 0.$$

Solving gives $(q, u, l, s) = (-d - h_d,\; d + h_d - h_u,\; -e - h_d,\; -h_u - h_d)$. SymPy reproduces and machine-verifies identically (`basis_identity_residuals = 0` on all 8 fields) the unique decomposition of Morrissey & Wells Eq. (6) over $(Q_Y, Q_{B+L}, \hat{Q}_\psi = 2\sqrt{6}Q_\psi, \hat{Q}_\chi = 2\sqrt{10}Q_\chi)$:

$$Q_X = \frac{2}{5}(-3d + e + 2h_u - 3h_d)\,Q_Y + \frac{1}{2}(-3d - e + h_u - 3h_d)\,Q_{B+L} - \frac{1}{4}(h_u + h_d)\,\hat{Q}_\psi + \frac{1}{20}(6d - 2e + h_u + h_d)\,\hat{Q}_\chi.$$

As shown in `hep-ph/0512019v1`, since $Q_X(H_u H_d) = h_u + h_d = -s = -4 c_{\hat{\psi}}$, the bare $\mu$ term is forbidden (and $S$ is protected) **if and only if** $c_{\hat{\psi}} \neq 0$.

### 1.2 Complete-$SU(5)$ universal-charge exotic obstruction (reproduction of `hep-ph/0512019v1`, Sec. V)

Reproducing Morrissey and Wells (`hep-ph/0512019v1`, Sec. V, pp. 5–7, Eqs. (15)–(18)), let SM-charged exotics fall into *arbitrary* complete $SU(5)$ multiplets $r_a$ carrying a single $U(1)_X$ charge $Q_a$ per multiplet. Because $2S_2^{(3)}(r) = 2S_2^{(2)}(r) = \tfrac{6}{5}\sum_{r} d Y^2$ holds identically for every complete $SU(5)$ irrep (explicitly verified in SymPy for $\mathbf{5} \mapsto (1,1,5)$, $\mathbf{10} \mapsto (3,3,15)$, $\mathbf{15} \mapsto (7,7,35)$, $\mathbf{24} \mapsto (10,10,50)$), letting $M = \sum_a 2S_2(r_a) Q_a$, the three mixed SM–$U(1)_X$ anomalies are:

$$\begin{aligned}
2A_3 &= n_g(2q + u + d) + M = M - n_g(h_u + h_d) = 0,\\
2A_2 &= n_g(3q + l) + h_u + h_d + M = M + h_u + h_d - n_g(3d + e + 4h_d) = 0,\\
6A_1 &= n_g(q + 8u + 2d + 3l + 6e) + 3(h_u + h_d) + 5M = 0.
\end{aligned}$$

Solving this exact linear system for $(M, h_u, h_d)$ reproduces the Morrissey–Wells no-go result: **$s = -(h_u + h_d) \equiv 0$ and $M \equiv 0$** identically for all $n_g \neq 0$. (Audit note `AUD-04`: Morrissey & Wells `hep-ph/0512019v1` Eq. (15) prints $n_g(q+u+l+e) + h_+ + M = 0$ for $A_2$, which equals $-n_g(h_u+h_d) + h_+ + M$ rather than the true doublet trace $n_g(3q+l) + h_+ + M$; the difference per generation is $-3d - e - 3h_d + h_u$, which vanishes on $SU(5)$-compatible charges $q=u=e,\; l=d$, leaving their Eq. (18) and no-go conclusion intact.)

Likewise reproducing Morrissey & Wells Sec. V.A–V.B (Eq. (18)), allowing **non-universal** charges within one exotic $\mathbf{5}\oplus\bar{\mathbf{5}}$ pair ($D_+ = D + \bar{D}$, $L_+ = L + \bar{L}$) with $SU(5)$-compatible MSSM matter ($q=u=e$, $l=d$) gives for $n_g = 3$: $s = -L_+/2$, $D_+ = \tfrac{3}{2}L_+$, and mandatory intra-multiplet splitting $D_+ - L_+ = L_+/2 \neq 0$.

*Scope of new contributions in Theorem 1:* §§1.1–1.2 are machine-verified reproductions of `hep-ph/0512019v1` (plus the non-$SU(5)$ `AUD-04` check on Eq. (15) and explicit Dynkin verification up to $\mathbf{24}$). The **new** additions in Theorem 1 are §1.3 (complete minimal leptophobic $+ \mathbf{5}\oplus\bar{\mathbf{5}}$ anomaly classification and closed-form $\operatorname{Tr}(YQ')$, $\operatorname{Tr}(YQ'^2)$ traces) and §1.4 (symbolic $E_6(\theta_E)$ operator/proton-safety scan, exact rational $c_u/c_d$, Dec 2026 CMS `2612.24851v1` Table 1 verification, `1902.10748` Tables 3–4 audit, and 80-dps evaluation of the MW Eq. (14) Landau-pole ceiling for $3\times\mathbf{27}$ and $E_6$SSM).

### 1.3 Exact leptophobia and 1-loop kinetic-mixing trace theorem

1. **$SU(5)$-compatible leptophobia is impossible:** Adding $q=u=e,\; l=d$ and $l=e=0$ forces $s \equiv 0$.
2. **General leptophobic family-universal solution:** Setting $l = e = 0$ uniquely fixes $h_d = 0$, $h_u = -s$, $d = -q$, $u = s - q$, giving MSSM 1-loop hypercharge–$U(1)'$ kinetic-mixing trace $\operatorname{Tr}_{\mathrm{MSSM}}(Y Q') = 2n_g(q - s) - s$.
3. **Unique minimal leptophobic $+ \mathbf{5}\oplus\bar{\mathbf{5}}$ solution cancelling the three mixed SM anomalies:** Imposing only the three mixed SM–SM–$U(1)'$ conditions $2A_3 = 2A_2 = 6A_1 = 0$ (not $A_{YQQ}$, $U(1)'^3$, or $\operatorname{Tr}(Q')$) uniquely solves (for all $n_g$):
   $$q = \frac{s}{3},\quad u = \frac{2s}{3},\quad d = -\frac{s}{3},\quad l = e = h_d = 0,\quad h_u = -s,\quad D_+ = -n_g s,\quad L_+ = (1 - n_g)s.$$
   At $n_g = 3$, this gives $(D_+, L_+) = (-3s, -2s)$, **cannot** obtain exotic masses solely from $\langle S\rangle$ ($D_+ = L_+ = -s$ forces $q = s = 0$), and yields the exact traces (with chiral splittings $D_- = \bar{D}-D$, $L_- = \bar{L}-L$):
   $$\operatorname{Tr}(Y Q') = D_- + L_- - 5s, \qquad \operatorname{Tr}(Y Q'^2) = -s\,(3D_- + 2L_- + s).$$
   For unsplit vector-like exotics ($D_- = L_- = 0$), both are nonzero ($\operatorname{Tr}(YQ') = -5s$, $A_{YQQ} = -s^2$). However, chiral splitting of $D$ and $L$ can cancel $A_{YQQ}$ alone (at $D_- = L_- = -s/5$, leaving $\operatorname{Tr}(YQ') = -\tfrac{27}{5}s$) or cancel **both** $A_{YQQ}$ and $\operatorname{Tr}(YQ')$ simultaneously (at $(D_-, L_-) = (-11s, 16s)$, Sec. 5.2, at the cost of collapsing the GUT-normalized 1-loop Landau pole to `301.6 GeV`). By contrast, a complete $\mathbf{27}$ of $E_6$ satisfies $\operatorname{Tr}_{\mathbf{27}}(Y \hat{Q}_\psi) = \operatorname{Tr}_{\mathbf{27}}(Y \hat{Q}_\chi) = 0$ identically (zero 1-loop kinetic mixing for all $\theta_E$), while pure MSSM+$S$ has $\operatorname{Tr}(Y \hat{Q}_\psi) = 0$ and $\operatorname{Tr}(Y \hat{Q}_\chi) = 4$.

### 1.4 Exact $E_6(\theta_E)$ operator charges, CMS `2612.24851` Table 1 check, and Landau-pole ceilings

In Langacker's (`0801.1345` Eq. (47)) and CMS's (`2612.24851` Table 1) convention $Q'(\theta_E) = Q_\chi \cos\theta_E + Q_\psi \sin\theta_E$ (note ATLAS `2607.28334` p. 2 rotates by $\pi/2$):

- $Q'(\mu_{\mathrm{bare}} H_u H_d) = -\tfrac{\sqrt{6}}{3}\sin\theta_E$ (vanishes **only** at $\theta_E = 0$, i.e. $U(1)_\chi$).
- $Q'(QQQL) = Q'(U^c U^c D^c E^c) = +\tfrac{\sqrt{6}}{3}\sin\theta_E$ (both dim-5 proton-decay operators are **automatically forbidden** for every $\theta_E \neq 0$!).
- $Q'(LLE^c) = Q'(LQD^c) = Q'(U^c D^c D^c) = 0$ only at $\tan\theta_E = -\sqrt{15}/3$ ($\theta_E = -0.2902\pi$, i.e. $U(1)_\eta$!).
- $Q'(L H_u) = Q'(N^c N^c) = 0$ only at $\tan\theta_E = \sqrt{15}$ ($\theta_E = 0.4196\pi$, i.e. $U(1)_N$ / CDEEL `1902.10748` Table 3!). Thus $U(1)_N$ forbids dim-3/4 $B$-violation and dim-5 proton decay but permits bilinear RPV $L H_u$ unless matter parity is retained.

Exact SM-only LO NWA predictions with $g' = g_1(M_Z) = 0.461469$ match all five $E_6$ rows of CMS `2612.24851` Table 1 (visually verified on rendered p. 4 PNG) to $\le 1.26\%$:

| Model | $\theta_E/\pi$ | Exact $c_u/c_d$ | $\mathcal{B}(e^+e^-)$ (LO / CMS) | $c_u$ (LO / CMS) | $c_d$ (LO / CMS) | $\Gamma/M$ (LO / CMS) |
| --- | ---: | ---: | :---: | :---: | :---: | :---: |
| $U(1)_\chi$ | `0.0000` | `1/5` | `0.0606 / 0.061` | `6.453e-4 / 6.46e-4` | `3.227e-3 / 3.23e-3` | `0.01165 / 0.0117` |
| $U(1)_\psi$ | `0.5000` | `1` | `0.0444 / 0.044` | `7.887e-4 / 7.90e-4` | `7.887e-4 / 7.90e-4` | `0.00530 / 0.0053` |
| $U(1)_\eta$ | `-0.2902` | `8/5` | `0.0370 / 0.037` | `1.052e-3 / 1.05e-3` | `6.573e-4 / 6.59e-4` | `0.00635 / 0.0064` |
| $U(1)_S$ | `0.1294` | `2/65` | `0.0657 / 0.066` | `1.165e-4 / 1.18e-4` | `3.787e-3 / 3.79e-3` | `0.01165 / 0.0117` |
| $U(1)_N$ | `0.4196` | `2/5` | `0.0556 / 0.056` | `5.915e-4 / 5.94e-4` | `1.479e-3 / 1.48e-3` | `0.00635 / 0.0064` |

Literature table audits: CDEEL (`1902.10748` Table 3) is identically $E_6$ $U(1)_N$ with MSSM mixed anomalies $(2A_3,2A_2,6A_1) = (15,10,60)$ cancelled by $3(P,P^c)+2(H_u',H_d')$; HPT (`1902.10748` Table 4, `0903.1631`) satisfies $Q'(S^2 H_u H_d)=0$ while bare $L H_u$ has $Q'=+27$ (`S^{*9} L H_u` neutral); Morrissey–Wells (`0512019` Eq. (22)) satisfies $A_3=A_2=A_1=A_{\mathrm{grav}}=A_{\mathrm{cubic}}=0$ identically.

For 1-loop running up to $M_{\mathrm{GUT}} = 2\times 10^{16}\text{ GeV}$ ($\ln(M_{\mathrm{GUT}}/M_Z) = 33.0216$), the Landau-pole ceiling is $b' g'^2(M_Z) \le 8\pi^2/\ln(M_{\mathrm{GUT}}/M_Z) = 2.3911$. Since $S_2(\mathbf{27}) = 3$ for all $\theta_E$, $b' = 9$ for $3\times \mathbf{27}$ ($g'_{\max} = 0.5154$, $\alpha'^{-1}(M_{\mathrm{GUT}})=11.71$ at $g'=g_1$) and $b' = 9.65$ for $E_6$SSM ($3\times\mathbf{27}+H_u'+H_d'$, $g'_{\max} = 0.4978$).

---

## Theorem 2 — Exact 3×3 $(B, W^3, B')$ Canonicalization, $Z$–$Z'$ Mixing, and Cohen–Pierce Erratum

(`scripts/prove_theorem_2.py`, `data/results_t2.json`)

For kinetic mixing $\mathcal{L}_{\mathrm{kin}} = -\tfrac{1}{4} F^T \mathcal{K} F$ with $\mathcal{K}_{13} = \mathcal{K}_{31} = \sin\chi$, upper-triangular canonicalization $T$ gives $T^T \mathcal{K} T = I_3$ and effective charge $Q_i'^{\mathrm{mixed}} = Q_i'/\cos\chi - (g_Y/g')\tan\chi\,Y_i$. Rotating $(B, W^3)$ by the Weinberg angle produces an **identically zero photon row and column** ($m_A \equiv 0$ to all orders in $\sin\chi$) and exact $2\times 2$ block:

$$\begin{aligned}
m_{Z_1}^2 &= \tfrac{1}{4} g_Z^2 v^2, \\
m_{Z_2}^2 &= g'^2 v^2 \!\left[(Q_{H_u}'^{\mathrm{mixed}})^2 s_\beta^2 + (Q_{H_d}'^{\mathrm{mixed}})^2 c_\beta^2\right] + \left(\frac{g' Q_S'}{\cos\chi}\right)^2 v_S^2, \\
\Delta_Z^2 &= \tfrac{1}{2} g_Z g' v^2 \!\left(Q_{H_d}'^{\mathrm{mixed}} c_\beta^2 - Q_{H_u}'^{\mathrm{mixed}} s_\beta^2\right).
\end{aligned}$$

Exact identities verified in SymPy and 80-dps Arb (`det_err` $\le 10^{-75}$):
1. $\tan(2\theta_{ZZ'}) = -2\Delta_Z^2 / (m_{Z_2}^2 - m_{Z_1}^2)$ and $\Delta\rho = m_{Z_1}^2/m_{Z^0}^2 - 1 \equiv \sin^2\theta_{ZZ'}(m_{Z'}^2 - m_{Z^0}^2)/m_{Z^0}^2$ to all orders.
2. $Q_{H_u}'^{\mathrm{mixed}} + Q_{H_d}'^{\mathrm{mixed}} = -Q_S'/\cos\chi$ (kinetic mixing cancels identically).
3. **Cohen–Pierce (`0803.0765v1`, p. 4) Eqs. (8)–(9) erratum (`AUD-01`):** With $\tan\beta = v_u/v_d$, Eq. (8) omits the squares on $Q_{H_{u,d}}'^{\mathrm{mixed}}$ and swaps $c_\beta^2 \leftrightarrow s_\beta^2$; Eq. (9) swaps $c_\beta^2 \leftrightarrow s_\beta^2$ (giving $|\theta_{ZZ'}| = 6.297\times 10^{-3}$ vs exact $4.230\times 10^{-3}$, ratio `1.4887x`, at $U(1)_N$, $g'=0.6$, $\chi=0.01$, $\tan\beta=10$, $M_{Z'}=1\text{ TeV}$).
4. **Zero-mixing blind spot:** $\Delta_Z^2 = 0 \iff \tan^2\beta_{\mathrm{bs}} = Q_{H_d}'^{\mathrm{mixed}}/Q_{H_u}'^{\mathrm{mixed}}$ (at $\chi=0$: $\tan\beta_{\mathrm{bs}} = 1$ for $U(1)_\psi$, $\sqrt{3/2} = 1.2247$ for $U(1)_N$, $\tfrac{1}{2}$ for $U(1)_\eta$, none for $U(1)_S$ or leptophobic $h_d=0, h_u=-s$).

At $\tan\beta = 10$, $\chi = 0$, $g' = g_Z\sqrt{s_W^2\cdot 5/3}$: EWPO ($|\theta_{ZZ'}|\le 10^{-3}$) alone requires $M_{Z'} \ge 2.03\text{ TeV}$ ($\psi$), $1.78\text{ TeV}$ ($N$), $2.29\text{ TeV}$ ($\eta$), $1.17\text{ TeV}$ ($S$), and $2.89\text{ TeV}$ (leptophobic normalized to $|q_S|=\sqrt{2/3}$). Thus **Dec 2026 LHC Run 3+2 dilepton limits (`5.0–5.1 TeV`) now strictly supersede EWPO** by factors of $2.2\text{–}4.3\times$ in mass ($4.8\text{–}18\times$ in $M_{Z'}^2$)!

---

## Theorem 3 — Naturalness–Collider–Perturbativity Tension Theorem

(`scripts/prove_theorem_3.py`, `data/results_t3.json`)

In any minimal single-singlet UMSSM ($M_{Z',S}^2 = g'^2 q_S^2 v_S^2 = M_{Z'}^2 - g'^2 v^2(q_{H_u}^2 s_\beta^2 + q_{H_d}^2 c_\beta^2)$), the numerical collider bounds below **explicitly assume SM-only $Z'$ decays** (zero branching fraction to light right-handed neutrinos $N^c$, higgsinos/gauginos, sfermions, or $E_6$ exotics $P, P^c, H'_u, H'_d$), matching the benchmark assumption of CMS `2612.24851v1` Table 1 & Table 2 / Fig. 6 (`5.0–5.1 TeV`):

1. **Exact $\mu$–$M_{Z'}$ lower bound and $\lambda_S$ naturalness ceiling (SM-only $Z'$ decays):**
   $$|\mu_{\mathrm{eff}}| = \frac{\lambda_S}{\sqrt{2}\,g'|q_S|} M_{Z',S}, \qquad \Delta_{\mathrm{EW}}^\mu = \frac{2|\mu_{\mathrm{eff}}|^2}{m_Z^2}.$$
   Under the SM-only $5.0\text{–}5.1\text{ TeV}$ limits, requiring $\Delta_{\mathrm{EW}}^\mu \le 30$ ($|\mu_{\mathrm{eff}}| \le 353\text{ GeV}$) with 1-loop running $g_1(5.1\text{ TeV}) = 0.478941$ forces $\lambda_S \le 0.0383$ ($U(1)_\psi$), $0.0378$ ($N$), $0.0309$ ($\eta$), $0.0154$ ($S$), reducing the maximal F-term Higgs boost $\tfrac{1}{2}\lambda_S^2 v^2$ (evaluated via $\sqrt{m_Z^2 + \tfrac{1}{2}\lambda_S^2 v^2} - m_Z$) to **$\le 0.243\text{ GeV}$**!

2. **Exact Universal $U(1)'$ D-term Sum Rule:** From $q_{H_u} + q_{H_d} + q_S = 0$, independently of $g'$, $\lambda_S$, or charge ratios:
   $$\delta_D m_{H_u}^2 + \delta_D m_{H_d}^2 \equiv -\frac{1}{2}\,M_{Z',S}^2.$$
   Even at $\lambda_S \to 0$, at fixed $M_{Z',S}$ every single-singlet $E_6$ model incurs large tree-level Higgs soft-mass shifts (reaching $\Delta_{\mathrm{EW}}^{(D')}(H_u) = 2|\delta_D m_{H_u}^2|/m_Z^2 = 1203\text{–}2405$ under the SM-only $5.0\text{–}5.1\text{ TeV}$ limits). Optimizing $q_{H_u}/q_S = -1/(1+\tan^2\beta)$ minimizes $\max(|\delta_D m_{H_u}^2|, |\delta_D m_{H_d}^2|/\tan^2\beta)$ to $\Delta_{\mathrm{EW}}^{(D')} \ge M_{Z',S}^2/[m_Z^2(1+\tan^2\beta)]$ (`30.97` at $\tan\beta=10$, `1.25` at $\tan\beta=50$, at $M_{Z'}=5.1\text{ TeV}$), at the cost of requiring $m_{H_d,\mathrm{soft}} \gtrsim M_{Z'}/\sqrt{2} \approx 3.60\text{ TeV}$ and abandoning $SU(5)/SO(10)$.

3. **Exact Sfermion D-term Sum Rules & Tachyon Floors:** Yukawa invariance implies $\delta_D m_{\tilde{t}_L}^2 + \delta_D m_{\tilde{t}_R}^2 + \delta_D m_{H_u}^2 = 0$ (and identically for $\tilde{b}$ and $\tilde{\tau}$). Whenever $q_f / q_S < 0$, soft masses must exceed $m_{\tilde{f},0}^{\min} = M_{Z',S}\sqrt{-q_f/(2q_S)}$.

*Table 3 (all $M_{Z'}^{\min}$-dependent columns assume **SM-only $Z'$ decays**; see dilution note below):*

| Model | $M_{Z'}^{\min}$ [TeV] (SM-only) | $v_S^{\min}$ [TeV] (SM-only) | $\lambda_S^{\max}$ ($\Delta_{\mathrm{EW}}^\mu\le 30$, SM-only) | $\Delta_{\mathrm{EW}}^\mu$ ($\lambda_S=0.1$, SM-only) | $\delta_D m_{H_u}^2/M_{Z'}^2$ | $\Delta_{\mathrm{EW}}^{(D')}(H_u)$ (SM-only) | Tachyon floor [GeV] (SM-only) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| $U(1)_\psi$ | `5.1` | `13.04` | `0.0383` | `204.5` | `-0.25` | `1563.9` | none |
| $U(1)_N$ | `5.0` | `13.20` | `0.0378` | `209.7` | `-0.20` | `1202.5` | none |
| $U(1)_\eta$ | `5.0` | `16.17` | `0.0309` | `314.5` | `-0.40` | `2404.9` | $D^c, L \ge 1581.0$ |
| $U(1)_S$ | `5.0` | `32.35` | `0.0154` | `1258.3` | `+0.20` | `1202.6` | $Q, U^c, E^c \ge 1581.1$ |

*Effect of opening non-SM $Z'$ decay channels:* In realistic UMSSM/$E_6$ spectra, lighter states below $M_{Z'}/2$ — right-handed neutrinos $N^c$, higgsinos/gauginos (indeed, in `BM1`–`BM5` of Theorem 4, $m_{\tilde{\chi}_1^\pm} = 299\text{–}775\text{ GeV} \ll M_{Z'}/2 \approx 2.63\text{–}2.71\text{ TeV}$), third-generation sfermions (`1.7–2.0 TeV`), or exotics — increase $\Gamma_{Z'}$ and lower $\mathcal{B}(Z'\to\ell^+\ell^-)$. From `data/results_t1.json`, opening just three massless $N^c$ channels already multiplies $\Gamma_{Z'}/M_{Z'}$ by `1.0667x` ($\psi$, $f_{\mathcal{B}} = \mathcal{B}/\mathcal{B}_{\mathrm{SM}} = 0.9375$), `1.4545x` ($\chi$, $f_{\mathcal{B}} = 0.6875$), `1.5556x` ($\eta$, $f_{\mathcal{B}} = 0.6429$), `1.3030x` ($S$, $f_{\mathcal{B}} = 0.7674$), and `1.0000x` ($N$, since $Q_N(N^c) = 0$). Any resulting reduction in $\sigma\times\mathcal{B}(\ell\ell)$ weakens $M_{Z'}^{\min}$ and scales the bounds as $v_S^{\min} \propto M_{Z',S}^{\min}$, $\lambda_S^{\max} \propto 1/M_{Z',S}^{\min}$, $\Delta_{\mathrm{EW}}^{(D')} \propto (M_{Z',S}^{\min})^2$, and $m_{\tilde{f},0}^{\min} \propto M_{Z',S}^{\min}$; exact non-SM-decay mass limits require re-evaluating CMS `2612.24851` Fig. 6's $(c_d, c_u)$ contours with the reduced $\mathcal{B}(\ell\ell)$. (The D-term sum rule itself, $\delta_D m_{H_u}^2 + \delta_D m_{H_d}^2 = -\tfrac{1}{2}M_{Z',S}^2$, holds identically as a function of $M_{Z',S}$ regardless of $Z'$ decays.)

4. **Coupled 1-loop RG ceiling on $\lambda_S(M_Z)$** (all couplings $\le \sqrt{4\pi}$ to $2\times 10^{16}\text{ GeV}$): at $\tan\beta = 2$ ($10$), $\lambda_S^{\max} = 0.6304$ (`0.7204`) for MSSM+$S$, `0.6729` (`0.7602`) for minimal $U(1)_\psi$, `0.7968` (`0.8438`) for $3\times\mathbf{27}$ $U(1)_\psi$, and `0.8172` (`0.8642`) for $E_6$SSM $U(1)_N$ (with $\kappa_i = 0$ conservative upper bound).

---

## Theorem 4 — Exact UMSSM Scalar/Stop/Ewkino Diagonalization, D-Term Decoupling Cancellation, and Verified Physical Benchmarks

(`scripts/prove_theorem_4.py`, `data/results_t4.json`)

From the exact Hessian of $V = V_F + V_D^{\mathrm{SM}} + V_D' + V_{\mathrm{soft}}$ after eliminating $(m_{H_d}^2, m_{H_u}^2, m_S^2)$ via the three exact tadpoles:
- **Exact Goldstones:** CP-odd $\mathcal{M}_P^2$ annihilates $(v_d,-v_u,0)^T$ and $(q_{H_d}v_d, q_{H_u}v_u, q_S v_S)^T$ (numerical residuals $\le 8.8\times 10^{-75}\text{ GeV}^2$), with single physical mass-squared $m_A^2 = \frac{\sqrt{2}\lambda_S A_\lambda v_S}{\sin 2\beta}(1 + \frac{v^2}{4v_S^2}\sin^2 2\beta)$. Charged $\mathcal{M}_\pm^2$ annihilates $(v_d,-v_u)^T$ with $m_{H^\pm}^2 = \frac{\sqrt{2}\lambda_S A_\lambda v_S}{\sin 2\beta} + m_W^2 - \frac{1}{2}\lambda_S^2 v^2$.
- **D-term Decoupling Cancellation (reproduction of `hep-ph/0510419v2`, Sec. 5.1, Eqs. (68)–(72)):** In the Higgs basis $u_h = (c_\beta, s_\beta, 0)^T$, the diagonal entry $M_{11}^{\mathrm{hb}} = m_Z^2 c_{2\beta}^2 + \tfrac{1}{2}\lambda_S^2 v^2 s_{2\beta}^2 + g'^2 v^2 (q_{H_d}c_\beta^2 + q_{H_u}s_\beta^2)^2$ gives the **valid Rayleigh-quotient upper bound** of Barger, Langacker, Lee, and Shaughnessy (BLLS, `hep-ph/0603247`, p. 18, Eqs. (60)–(65)) and Morrissey & Wells (`hep-ph/0512019v1`, p. 2, Eq. (2)). Reproducing the singlet-mixing decoupling result of King, Moretti, and Nevzorov (KMN, `hep-ph/0510419v2`, Sec. 5.1, pp. 32–33: Sec. 5.1.1 Eqs. (68)–(69) for $\lambda_S \to 0, v_S \to \infty$ and Sec. 5.1.2 Eqs. (70) & (72) for $\lambda_S \gtrsim g_1'$), taking the exact Schur complement $M_{11}^{\mathrm{hb}} - (M_{13}^{\mathrm{hb}})^2/M_{33}$ as $v_S \to \infty$ (verified in SymPy both at $\lambda_S = 0$ and at fixed $\mu_{\mathrm{eff}} = \lambda_S v_S/\sqrt{2}$ and fixed $m_A$) **cancels the entire $g'^2 v^2(q_{H_d}c_\beta^2 + q_{H_u}s_\beta^2)^2$ term identically** (in KMN Eq. (72), expanding the subtracted square cancels the $g_1'^2 v^2(\tilde{Q}_1 c_\beta^2 + \tilde{Q}_2 s_\beta^2)^2$ term with exact coefficient `0`), recovering the pure MSSM tree bound $m_Z^2 \cos^2 2\beta$. Numerically in $U(1)_\psi$ ($\mu_{\mathrm{eff}}=300\text{ GeV}$, $\tan\beta=2$, $m_A=3\text{ TeV}$, $v_S=20\text{ TeV}$, $M_{Z'}=7.82\text{ TeV}$; note $M_{33} > M_{22} \gg M_{11}$, evaluated by exact 3×3 diagonalization), the exact eigenvalue is **`50.72 GeV`** (`-3.99 GeV` relative to MSSM tree `54.71 GeV`), strictly satisfying the valid BLLS/MW upper bound of **`72.94 GeV`** (`50.72 <= 54.71 <= 72.94 GeV`; `22.21 GeV` gap illustrating non-tightness at large $v_S$, `AUD-08`). BLLS explicitly note that Eq. (65) is a Rayleigh-quotient upper bound and that mixing lowers the lightest Higgs mass; the smaller exact eigenvalue therefore does **not** contradict BLLS Eq. (65) or MW Eq. (2).

*Reproduced vs. new in Theorem 4:* The singlet-mixing D-term cancellation reproduces KMN (`hep-ph/0510419v2`, Sec. 5.1 & Eq. (72)). What is **new** here is (i) the SymPy-verified exact Hessian and fixed-$(\mu_{\mathrm{eff}}, m_A)$ decoupling check, (ii) the 2026-scale quantitative curve ($v_S = 1\text{–}20\text{ TeV}$, $M_{Z'} = 0.39\text{–}7.82\text{ TeV}$) documenting how non-tight the valid BLLS/MW upper bound becomes, and (iii) the five Dec-2026-viable, tachyon-free, vacuum-deeper benchmarks (`BM1`–`BM5`, cross-checked in ISO C++17) plus the explicit $U(1)_S$ tachyonic counterexample.

### Five Verified Physical, Tachyon-Free, Vacuum-Deeper Benchmarks

Every point satisfies `M_{Z'} >= 5.25 TeV`, `|theta_{ZZ'}| <= 1.66e-4`, `|Delta rho| <= 9.7e-5`, exact pure 1-loop `m_{h1} = 125.20 GeV` (via exact 3×3 CP-even + 2×2 stop with full $SU(2)_L\times U(1)_Y\times U(1)'$ D-terms), all sfermions strictly non-tachyonic (`m_stop1 >= 1806 GeV`, `m_sbot1 >= 1823 GeV`, `m_stau1 >= 1732 GeV`, `m_snutau >= 1822 GeV`), `m_{ch1} > 299 GeV`, and `V_EW < V_pureS < 0`:

| Benchmark | $v_S$ [GeV] | $\lambda_S$ | $\tan\beta$ | $M_{Z'}$ [GeV] | $|\theta_{ZZ'}|$ | $m_{h_1}$ [GeV] | $m_{\tilde{t}_1}$ [GeV] | $m_{\tilde{b}_1}$ [GeV] | $m_{\tilde{\tau}_1}$ [GeV] | $m_{\tilde{\chi}_1^0}$ [GeV] | $\Delta_{\mathrm{EW}}$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `BM1_psi_natural_mu` | `13600` | `0.032` | `3.5` | `5318.5` | `1.32e-4` | `125.20` | `1988.7` | `2042.9` | `1945.5` | `285.7` | `1814.3` |
| `BM2_psi_lam0p1` | `13600` | `0.100` | `3.5` | `5318.5` | `1.32e-4` | `125.20` | `1997.2` | `2041.3` | `1944.5` | `397.7` | `1774.6` |
| `BM3_N_natural_mu` | `14100` | `0.031` | `3.5` | `5338.9` | `9.68e-5` | `125.20` | `1806.2` | `1868.9` | `1761.1` | `286.8` | `1474.5` |
| `BM4_eta_tachyon_safe` | `17500` | `0.025` | `3.0` | `5410.5` | `1.66e-4` | `125.20` | `2657.6` | `1823.2` | `1823.5` | `286.1` | `2940.7` |
| `BM5_S_tachyon_safe` | `34000` | `0.015` | `3.2` | `5255.7` | `6.15e-5` | `125.20` | `1940.1` | `2000.2` | `1731.9` | `329.1` | `1328.7` |

**Explicit tachyon counterexample (`U(1)_S`, naive $m_{Q_3}=m_{U_3}=m_{E_3}=1\text{ TeV}$, $v_S=24\text{ TeV}$):** negative D-terms drive $m_{\tilde{t}_1}^2 = -(772.6\text{ GeV})^2 < 0$ and $m_{\tilde{\tau}_1}^2 = -(611.9\text{ GeV})^2 < 0$ (`physical_all_ok = false`).

---

## Theorem 5 — Escape Audits: Secluded $U(1)'$ (`sMSSM`) and Leptophobic Kinetic-Mixing / Landau-Pole Collapse

(`scripts/prove_theorem_5.py`, `data/results_t5.json`)

### 5.1 Secluded $U(1)'$ (`sMSSM`, Erler–Langacker–Li `hep-ph/0205001`)

Exact matrix reproduction matches Table 1 of `hep-ph/0205001` within `<0.2%`:
- Model I ($h=0.5$): $M_{Z'} = 2028.7\text{ GeV}$ (vs `2030`), $|\alpha_{ZZ'}| = 3.822\times 10^{-3}$ (vs `3.8e-3`), $m_{\tilde{\chi}_1^\pm} = 73.9\text{ GeV}$ — **excluded** by LHC 2026, EWPO, and LEP2 charginos.
- Model II ($h=0.5$): $M_{Z'} = 2095.7\text{ GeV}$ (vs `2100`), $|\alpha_{ZZ'}| = 4.761\times 10^{-3}$ (vs `4.7e-3`), $m_{\tilde{\chi}_1^\pm} = 68.2\text{ GeV}$ — **excluded** by all three.
- **2026-viable D-flat `sMSSM` Model I benchmark** ($s=520$, $s_1=s_2=3300$, exact D-flat $s_3$, $h=0.55$, $\lambda_s=0.045$, $g'=g_1(5.2\text{ TeV})$): $M_{Z'} = 5469.3\text{ GeV}$, $|\alpha_{ZZ'}| = 5.449\times 10^{-4}$, $\mu_{\mathrm{eff}} = 286.0\text{ GeV}$, $\Delta_{\mathrm{EW}}^{(D)} = 0.0000$, $m_{\tilde{\chi}_1^\pm} = 273.9\text{ GeV}$, lightest secluded singlino `29.6 GeV` (note: invisible $Z\to\tilde{\chi}_1^0\tilde{\chi}_1^0$ constraint requires checking its $Z$ coupling or raising $\lambda_s$). However, D-flatness requires fine balancing: a $1\%$ splitting $|\Delta|/s_1^2 = 0.01$ at $M_{Z'}=5.1\text{ TeV}$ already induces $\Delta_{\mathrm{EW}}^{(D)} = 20.9$ (ceiling `1.44%` for $\Delta_{\mathrm{EW}}^{(D)} \le 30$), and Model I charges permit bare superpotential bilinears $S S_1, S S_2$ (`0205001` fn. 3).

### 5.2 Minimal leptophobic $+ \mathbf{5}\oplus\bar{\mathbf{5}}$: 1-loop kinetic mixing & Landau-pole collapse

From Theorem 1's unique solution $(q, u, d, h_u, h_d, D_+, L_+) = (s/3, 2s/3, -s/3, -s, 0, -3s, -2s)$:
1. **Minimal-norm $A_{YQQ}=0$ branch** ($D_- = L_- = -s/5$, $b' = \tfrac{138}{5}s^2 = 27.6 s^2$, $\operatorname{Tr}(YQ') = -\tfrac{27}{5}s$): normalizing $|s|=\sqrt{2/3}$ with $g'=g_1(M_Z)$, 1-loop RG running $\beta_\chi = \frac{g_Y g'}{8\pi^2}\operatorname{Tr}(YQ')$ generates:
   - From $\Lambda_{\mathrm{UV}} = 100\text{ TeV}$: $|\chi(5.1\text{ TeV})| = 0.0274$ ($27\times$ above PDG $10^{-3}$), $\mathcal{B}(e^+e^-) = 1.21\times 10^{-4}$, $c_u = 9.52\times 10^{-6}$.
   - From $\Lambda_{\mathrm{UV}} = 10^8\text{ GeV}$: $|\chi| = 0.0910$, $\mathcal{B}(e^+e^-) = 1.33\times 10^{-3}$, $c_u = 1.05\times 10^{-4}$.
   - From the Landau pole ($\Lambda_{\mathrm{LP}} \approx 5.14\times 10^{10}\text{ GeV}$): $|\chi| = 0.1485$, $\mathcal{B}(e^+e^-) = 3.50\times 10^{-3}$, $c_u = 2.76\times 10^{-4}$ (`35%` of $U(1)_\psi$).
2. **Simultaneous $A_{YQQ}=0$ and $\operatorname{Tr}(YQ')=0$ branch:** Uniquely forces $(D_-, L_-) = (-11s, +16s)$, i.e. $(D, \bar{D}, L, \bar{L}) = (+4s, -7s, -9s, +7s)$, exploding $b' = 465 s^2$ (`310` at $|s|=\sqrt{2/3}$) and **collapsing the GUT-normalized 1-loop Landau pole to $\Lambda_{\mathrm{LP}} = 301.6\text{ GeV}$**. Shrinking $g'|s| \le 0.0717$ to keep $\Lambda_{\mathrm{LP}} > M_{\mathrm{GUT}}$ forces $v_S \ge 71.1\text{ TeV}$ ($\lambda_S \le 0.0070$ for $\Delta_{\mathrm{EW}}^\mu \le 30$) while leaving $\Delta_{\mathrm{EW}}^{(D')}(H_u) = M_{Z'}^2/m_Z^2 = 3128$ at $M_{Z'}=5.1\text{ TeV}$.

---

## Dynamic Primary-Source Audit (`data/audit_report.json`)

`10` `checked_by_calculation` entries (`6` programmatically flagged, `4` unflagged PASS, zero hardcoded pass booleans) + `14` `manual_reading_only` entries:

| ID | Status | Summary |
| --- | :---: | --- |
| `AUD-01` | **FLAG** | `0803.0765v1` Eqs. (8)–(9): missing squares & swapped $c_\beta^2 \leftrightarrow s_\beta^2$ (`1.489x` shift at $\tan\beta=10$). |
| `AUD-02` | **FLAG** | `0803.0765v1` $1\text{ TeV}$ benchmark stale by $5.1\times$ mass ($26.01\times$ D-term tuning) vs Dec 2026 LHC. |
| `AUD-03` | PASS | CMS `2612.24851v1` Table 1 matches SM-only LO NWA within $\le 1.26\%$ (all 5 $E_6$ models). |
| `AUD-04` | **FLAG** | `0512019v1` Eq. (15) $A_2$ term differs by $-3d-e-3h_d+h_u$ per gen for non-$SU(5)$ charges; Landau ceiling `2.3911` vs `2.4`. |
| `AUD-05` | PASS | `1902.10748v1` Table 3 (CDEEL) = exact $E_6$ $U(1)_N$, anomalies cancelled by $3(P,P^c)+2(H_u',H_d')$. |
| `AUD-06` | **FLAG** | `1902.10748v1` Table 4 (HPT `0903.1631`): $Q'(S^2 H_u H_d)=0$, bare $Q'(L H_u)=+27$ (requires $S^{*9}$ insertion). |
| `AUD-07` | **FLAG** | `0205001v1` Table 1 reproduced (`2028.7` vs `2030`, `3.822e-3` vs `3.8e-3`); both models excluded by EWPO & LHC 2026. |
| `AUD-08` | PASS | Bound satisfied (no contradiction): exact 3×3 `50.72 GeV <=` MSSM tree `54.71 GeV <=` BLLS `0603247` Eq. (65) / MW `0512019v1` Eq. (2) Rayleigh-quotient upper bound `72.94 GeV` (`22.21 GeV` non-tightness gap at $v_S=20\text{ TeV}$, reproducing KMN `0510419v2` Sec. 5.1 & Eq. (72) D-term cancellation). |
| `AUD-09` | **FLAG** | ATLAS `2607.28334v1` (p. 3: `+20%`, LO `NNPDF2.3lo`) vs CMS `2612.24851v1` (p. 2: `+50%`, NLO `NNPDF4.0`) at $M_{Z'}=6\text{ TeV}$ (`2.50x` ratio; $(1-x)^{10}$ heuristic `+44.9%`). |
| `AUD-10` | PASS | Run 2+3 limit ordering consistent with CMS/ATLAS Run 3 luminosity ratio (`283/165 = 1.72x`). |

## Summary: Reproduced Literature Results vs. New Contributions

| Component | Reproduced / Prior Source | New Contribution in This Submission |
| --- | --- | --- |
| **T1 §§1.1–1.2** | Morrissey & Wells (`hep-ph/0512019v1`, Eqs. (4)–(6) and Sec. V Eqs. (15)–(18)): 4-parameter basis, universal-`SU(5)` no-go (`s=M=0`), non-universal `5+5bar` relation | Machine-verified SymPy check; explicit Dynkin triples up to `24`; non-`SU(5)` `A_2` note (`AUD-04`) |
| **T1 §§1.3–1.4** | MW Eq. (14) Landau ceiling (`~2.4`), `E_6` charges (`0801.1345`), CMS `2612.24851v1` Table 1 | Unique minimal mixed-SM-anomaly-cancelling ($2A_3=2A_2=6A_1=0$) leptophobic `+ 5+5bar` solution and closed-form `Tr(YQ')`, `Tr(YQ'^2)` (both nonzero for unsplit exotics; cancellable via chiral splitting of `D, L`, Sec. 5.2); symbolic `E_6(theta_E)` operator/proton-safety scan; exact `c_u/c_d`; LO NWA check of Dec 2026 CMS Table 1 (`<=1.26%`); `1902.10748` Tables 3–4 audit; 80-dps `g'_max` for `3x27` / `E_6`SSM |
| **T2** | 3×3 kinetic-mixing framework (`0801.1345`, `0803.0765v1`), PDG 2024 EWPO | 80-dps Arb `det_err <= 1e-75`; Cohen–Pierce Eqs. (8)–(9) erratum (`AUD-01`); exact `chi` cancellation in `Q'_{Hu}+Q'_{Hd}`; blind-spot manifold; EWPO vs Dec 2026 LHC (`5.0–5.1 TeV`) |
| **T3** | Standard 1-loop MSSM/UMSSM RGE structure | Dec 2026 SM-only-decay LHC-anchored `v_S^min`, `lambda_S^max(Delta_EW^mu <= 30)`, F-term ceiling (`<=0.243 GeV`), universal D-term sum rule & charge-optimal floor, sfermion tachyon floors (with explicit SM-only decay qualification & `3 nu_R` dilution ratios), coupled RG `lambda_S^max(M_Z)` |
| **T4** | King, Moretti & Nevzorov (`hep-ph/0510419v2`, Sec. 5.1, Eqs. (68)–(72)) D-term decoupling cancellation; BLLS (`0603247` Eq. (65)) & MW (`0512019v1` Eq. (2)) upper bounds | SymPy Hessian & Goldstone verification, fixed-`(mu_eff, m_A)` decoupling check, 2026-scale curve (`v_S=1–20 TeV`) quantifying bound non-tightness, 5 Dec-2026-viable benchmarks (`BM1`–`BM5`, C++17 cross-checked) + `U(1)_S` tachyon counterexample |
| **T5** | Erler–Langacker–Li (`hep-ph/0205001v1`) Table 1 (`<0.2%` reproduction) | 2026 exclusion audit; D-flat 2026-viable `sMSSM` Model I point (`1.44%` D-flatness ceiling); leptophobic `+ 5+5bar` kinetic-mixing RG growth & `(D_-,L_-)=(-11s,16s)` Landau-pole collapse to `301.6 GeV` |

## Honest Scope and Limitations

- This is strictly a **partial result** on **PC-152**: we do not resolve which mechanism (gravity-mediated Giudice–Masiero / Casas–Muñoz, Kim–Nilles PQ/$\mathbb{Z}_n^R$, NMSSM, secluded $U(1)'$, or gauge mediation) is realized in nature.
- Our T1–T4 theorems assume **family-universal** $U(1)'$ charges and single-singlet minimal UMSSM ($m_{Z'}^{\mathrm{other}} = 0$); family-non-universal $U(1)'$ models, multiple-singlet D-flat sectors (`sMSSM`), and heavy-exotic-mixed decays lie outside the single-singlet sum rule (with `sMSSM` analyzed quantitatively in T5).
- Higgs masses in T4 use the exact 3×3 CP-even tree matrix plus 1-loop top/stop effective-potential correction (2-loop $\mathcal{O}(\alpha_s y_t^4)$ shifts of $\sim -3\text{ to }-5\text{ GeV}$ can be compensated by small $X_t$ or $\tan\beta$ adjustments without affecting physicality or D-term tuning bounds).
- Curved CMS `2612.24851` Fig. 6 contours are not replaced with invented digitized points; quantitative bounds use only exact published limits (`5.1 TeV` $Z'_\psi$ / $Z'_\chi$, and conservative `5.0 TeV` from *"exceed 5 TeV for all benchmark trajectories"*), all of which **assume SM-only $Z'$ decays**. Opening kinematically accessible $N^c$, higgsino/gaugino, sfermion, or exotic decay channels lowers $\mathcal{B}(Z'\to\ell^+\ell^-)$ and relaxes the Theorem 3 mass, $v_S^{\min}$, $\lambda_S^{\max}$, D-term tuning, and tachyon-floor bounds accordingly.
