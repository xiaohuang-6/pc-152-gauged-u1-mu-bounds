# PC-152: Gauged $U(1)'$ Origins of the Higgs Superpotential Mass ($\mu$)

**Partial result** for Physics Commons problem **PC-152** (`PC-000152`): *Origin of the Higgs superpotential mass in weak-scale supersymmetry*.

This repository provides a **self-contained, machine-verified, non-overlapping** theoretical and phenomenological analysis of the **continuous gauged $U(1)'$ class** of solutions to the MSSM $\mu$ problem ($W \supset \lambda_S S H_u H_d$, $\mu_{\mathrm{eff}} = \lambda_S v_S / \sqrt{2}$; `1902.10748` Sec. 2.3 & Table 14 Rows 10–12), anchored in the **July–December 2026 LHC Run 3 + Run 2 dilepton $Z'$ limits** (ATLAS `arXiv:2607.28334v1`, CMS `arXiv:2612.24851v1`). It is strictly orthogonal to prior submissions on $\mathbb{Z}_3$-NMSSM (`#9968`) and Kim–Nilles discrete $R$-symmetries (`#11856`).

## Headline Results

| Theorem | Script / Data | Headline Certified Result |
| --- | --- | --- |
| **T1** | `scripts/prove_theorem_1.py`, `data/results_t1.json` | Machine-verified reproduction of Morrissey–Wells (`hep-ph/0512019v1`, Eqs. (4)–(6) & Sec. V Eqs. (15)–(18)): 4-parameter $(Y, B+L, \psi, \chi)$ basis and complete-$SU(5)$ universal-charge exotic obstruction ($s=M=0$, plus `AUD-04` non-$SU(5)$ $A_2$ note). **New:** unique minimal mixed-SM-anomaly-cancelling ($2A_3=2A_2=6A_1=0$) leptophobic $+ 5\oplus\bar{5}$ solution $(q, u, d, D_+, L_+) = (s/3, 2s/3, -s/3, -3s, -2s)$ with $\operatorname{Tr}(YQ') = -5s$ and $A_{YQQ} = -s^2$ nonzero for unsplit exotics ($D_-=L_-=0$; cancellable by chiral splitting of $D, L$, Sec. 5.2); exact $E_6$ operator scan & CMS `2612.24851` Table 1 reproduction within $\le 1.26\%$; 80-dps 1-loop Landau ceiling $8\pi^2/\ln(M_{\mathrm{GUT}}/M_Z) = 2.3911$ applied to $3\times\mathbf{27}$ / $E_6$SSM. |
| **T2** | `scripts/prove_theorem_2.py`, `data/results_t2.json` | Exact 3×3 $(B, W^3, B')$ kinetic-mixing canonicalization ($m_A \equiv 0$ to all orders in $\sin\chi$, 80-dps Arb `det_err` $< 10^{-75}$); proves published typos in Cohen–Pierce (`0803.0765v1`) Eqs. (8)–(9) (`1.489x` shift at $\tan\beta=10$); exact blind-spot manifold $\tan^2\beta_{\mathrm{bs}} = Q_{H_d}'^{\mathrm{mixed}}/Q_{H_u}'^{\mathrm{mixed}}$; EWPO ($|\theta_{ZZ'}|\le 10^{-3}$) vs Dec 2026 LHC (`5.1 TeV`). |
| **T3** | `scripts/prove_theorem_3.py`, `data/results_t3.json` | Under CMS/ATLAS 2026 **SM-only $Z'$-decay** limits ($M_{Z'} \ge 5.1\text{ TeV}$ for $Z'_\psi$, $\ge 5.0\text{ TeV}$ for $E_6$ trajectories; relaxed if $N^c$, sparticle, or exotic channels open): $v_S \ge 13.04\text{ TeV}$ ($U(1)_\psi$), $13.20\text{ TeV}$ ($N$), $16.17\text{ TeV}$ ($\eta$), $32.35\text{ TeV}$ ($S$); $\Delta_{\mathrm{EW}}^\mu \le 30$ forces $\lambda_S \le 0.0383$ ($\psi$), $0.0378$ ($N$), $0.0309$ ($\eta$), $0.0154$ ($S$). Universal D-term sum rule $\delta_D m_{H_u}^2 + \delta_D m_{H_d}^2 = -\tfrac{1}{2}M_{Z',S}^2$ yields $\Delta_{\mathrm{EW}}^{(D')}(H_u) = 1203\text{–}2405$ across $E_6$ (charge-optimal minimum $M_{Z'}^2/[m_Z^2(1+\tan^2\beta)]$). Sfermion tachyon floors: $1581\text{ GeV}$ for $(D^c, L)$ in $U(1)_\eta$ and $(Q, U^c, E^c)$ in $U(1)_S$. Coupled 1-loop RG ceiling $\lambda_S^{\max}(M_Z)$ at $\tan\beta=2$: `0.6304` (MSSM+$S$), `0.6729` (minimal $U(1)_\psi$), `0.8172` ($E_6$SSM). |
| **T4** | `scripts/prove_theorem_4.py`, `data/results_t4.json` | Exact 3×3 CP-even, 3×3 CP-odd (two exact Goldstones $\le 9\times 10^{-75}\text{ GeV}^2$), 2×2 charged Higgs (exact Goldstone), 2×2 stop/sbottom/stau (full $SU(2)_L\times U(1)_Y\times U(1)'$ D-terms), and 6×6 neutralino / 2×2 chargino spectra. **Reproduces** King–Moretti–Nevzorov (`hep-ph/0510419v2`, Sec. 5.1, Eqs. (68)–(72)) singlet-decoupling cancellation of the $U(1)'$ D-term Higgs contribution (`50.72 GeV` exact `<=` `54.71 GeV` MSSM tree `<=` `72.94 GeV` valid BLLS Eq. (65) / MW Eq. (2) Rayleigh-quotient upper bound at $v_S=20\text{ TeV}$). **New:** 2026-scale decoupling curve, 5 fully physical, tachyon-free, vacuum-deeper benchmarks (`BM1`–`BM5`, all `m_{h1} = 125.20 GeV`, `m_{stop1} >= 1806 GeV`, `M_{Z'} >= 5256 GeV`, `|theta_{ZZ'}| <= 1.66e-4`), and explicit $U(1)_S$ tachyonic counterexample (`stop1 = -772.6 GeV`, `stau1 = -611.9 GeV`). |
| **T5** | `scripts/prove_theorem_5.py`, `data/results_t5.json` | Reproduces Erler–Langacker–Li (`hep-ph/0205001`) Table 1 (`2028.7` vs `2030 GeV`, `3.822e-3` vs `3.8e-3`) — both excluded by EWPO and LHC 2026 — and constructs a D-flat 2026-viable `sMSSM` Model I point (`M_{Z'} = 5469.3 GeV`, `|alpha_{ZZ'}| = 5.45e-4`, `mu = 286.0 GeV`, `Delta_EW^D = 0.0000`, `ch1 = 273.9 GeV`), noting `1.44%` D-flatness sensitivity (`Delta_EW^D = 20.9` at `1%` splitting). For minimal leptophobic $+5\oplus\bar{5}$, enforcing $A_{YQQ}=0$ gives minimum-norm $(D_-,L_-)=(-s/5,-s/5)$ with $\operatorname{Tr}(YQ')=-\tfrac{27}{5}s$ and $|\chi(5.1\text{ TeV})| = 0.0274$ from $\Lambda_{\mathrm{UV}}=100\text{ TeV}$ (`0.149` from Landau pole); enforcing **both** $A_{YQQ}=0$ and $\operatorname{Tr}(YQ')=0$ uniquely forces $(D_-,L_-)=(-11s,16s)$, exploding $b'=465s^2$ and collapsing the GUT-normalized Landau pole to **`301.6 GeV`**. |
| **Audit** | `scripts/audit_literature.py`, `data/audit_report.json` | Dynamic audit: `10` `checked_by_calculation` entries (`6` flagged programmatically, `4` unflagged PASS including rewritten `AUD-08`, zero hardcoded `verified`/`confirmed` booleans) and `14` `manual_reading_only` entries (incl. `hep-ph/9406296`, `1902.10748`, `hep-ph/0510419v2`, `2607.28334`, `2612.24851`, PDG 2024, Crossref-verified DOIs). |

## Verification

Run the complete self-contained suite (deterministic regeneration of T1–T5 + audit, zero-warning ISO C++17 cross-check, 30 adversarial tamper tests, SHA-256 manifest verification, `-O`/`PYTHONOPTIMIZE` refusal with `exit 2`, and hygiene scans):

```bash
./verify.sh
```

Latest ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-check relative residuals:
`T1=4.004e-12`, `T2=1.235e-11`, `T3=6.476e-07`, `T4=1.477e-07`, `T5=1.741e-07`.

## Layout

- `proof.md`: Complete derivations, exact theorem statements, numerical tables, and limitations.
- `scripts/prove_theorem_{1..5}.py`: SymPy 1.14.0 + `python-flint` 0.9.0 (80-dps Arb) + `mpmath` 1.4.1 (80-dps) proofs.
- `scripts/audit_literature.py`: Dynamic primary-source audit (zero hardcoded pass booleans).
- `scripts/crosscheck.cpp`: Independent zero-dependency ISO C++17 verifier with Jacobi eigensolver and RK4 RGEs.
- `scripts/check_all.py`, `verify.sh`: End-to-end determinism, tamper (30 tests), manifest, and hygiene gate.
- `data/*.json`: Machine-readable theorem and audit outputs.
- `trace/events.jsonl`, `log.md`: Redacted `pc-trace/1` provenance log and chronological bug-catch notes.
- `manifest.json`: SHA-256 hashes of all tracked repository files.

## License

- Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Code (`scripts/`, `verify.sh`): [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
