# Development and Bug-Catch Log — PC-152

Chronological record of verified bugs caught and resolved during construction:

1. **Duplicate & literature triage:** Confirmed two existing open PC-152 issues (`#9968` on $\mathbb{Z}_3$-NMSSM, `#11856` on Kim–Nilles $\mathbb{Z}_n^R$/$\mathbb{Z}_{36}$) and zero submissions on gauged $U(1)'$ origins of $\mu$. Retrieved and extracted text from `hep-ph/9406296`, `1902.10748`, `hep-ph/9703317`, `hep-ph/0205001`, `hep-ph/0510419`, `hep-ph/0512019`, `hep-ph/0603247`, `0801.1345`, `0803.0765`, `0903.1631`, `1910.08447`, `1911.03947`, `2505.09785`, `2607.07921`, `2607.28334`, `2611.12625`, `2612.24851`, plus PDG 2024 reviews.
2. **Visual PDF table inspection:** Ghostscript `txtwrite` dropped superscripts in CMS `2612.24851` Table 1 (e.g., `7.90e-3` vs `7.90e-4` for $U(1)_\psi$); rendered Table 1, Table 2, Fig. 6, ATLAS Table 3 and p. 3, Cohen–Pierce p. 4, Morrissey–Wells pp. 3–5, and PDG 2024 summary/Sec. 87 pages to PNG and verified every cited digit visually.
3. **T1 (`prove_theorem_1.py`) fixes:**
   - Slurm job `64139585` caught `c_Y` coefficient `1/5` instead of `2/5` (matching printed Morrissey–Wells Eq. (6)).
   - Fixed sign in non-universal $\mathbf{5}\oplus\bar{\mathbf{5}}$ check: $s = -L_+/(n_g-1)$, not $+L_+/(n_g-1)$.
   - Caught SymPy sequential `.subs()` leakage of $(l, e)$ into leptophobic `gen_lep`; solved for `[u, d, hu, hd, l, e]` directly, uncovering the exact unique solution $(q, u, d, D_+, L_+) = (s/3, 2s/3, -s/3, -3s, -2s)$, $\operatorname{Tr}_{\mathrm{MSSM}}(YQ') = -5s$, and $A_{YQQ}(D_-=L_-=0) = -s^2$.
   - Slurm job `64140053` caught SymPy `Symbol` keys inside `general_leptophobic_charges` failing `json.dumps(..., sort_keys=True)`; converted to `str(k)`.
   - Removed draft comment in `su5_exotic_A1_formula`.
4. **T2 (`prove_theorem_2.py`) fixes:**
   - Caught overall sign of $\Delta_Z^2 = \tfrac{1}{2} g_Z g' v^2 (Q_{H_d}'^{\mathrm{mixed}} c_\beta^2 - Q_{H_u}'^{\mathrm{mixed}} s_\beta^2)$ for $Z = c_W W^3 - s_W B$, $T_3(H_u^0) = -\tfrac{1}{2}$.
   - Slurm job `64140196` caught post-write stdout `KeyError: 'abs_theta_ZZp'` (changed to `'abs_theta_exact'`).
5. **T3 (`prove_theorem_3.py`) fixes:**
   - Caught `info["limit_source"]` vs `info["limit_src"]` key mismatch.
   - Corrected 1-loop anomalous-dimension factor $c_\lambda^{g'} = Q_S^2 + Q_{H_u}^2 + Q_{H_d}^2$ (`1.0` for $U(1)_\psi$, `0.95` for $U(1)_N$).
6. **T4 (`prove_theorem_4.py`) fixes:**
   - Caught `V_D_SM` factor `gZ^2/8` (not `*4` in SymPy or `/2` in `V_eval`), undefined `v` vs `v_sym`, missing `.subs(cb**2, 1-sb**2)` on `mA2_form`, and factor `1/2` on the unscaled complex-scalar charged-Higgs Hessian `Mpm`.
   - Slurm job `64140474` flagged `physical_all_ok = False` on `BM1`–`BM5`: at $\tan\beta=10$ and $M_S \approx 2\text{ TeV}$, pure 1-loop $m_h \ge 129\text{ GeV}$ even at $X_t=0$, and `BM5` ($v_S=24\text{ TeV}$) had $M_{Z'}=3.71\text{ TeV}$. Adjusted `tan_beta` to `3.0–3.5` and `BM5` to $v_S=34\text{ TeV}$, yielding `physical_all_ok = True`, `vacuum_is_deeper_than_pureS = True`, and exact `m_{h1} = 125.20 GeV` across all 5 benchmarks.
7. **T5 (`prove_theorem_5.py`) fixes:**
   - Replaced mental-arithmetic leptophobic charges with SymPy-verified $(s/3, 2s/3, -s/3, -3s, -2s)$, added the minimal $A_{YQQ}=0$ branch ($D_-=L_-=-s/5$, $b'=\tfrac{138}{5}s^2$, $\operatorname{Tr}(YQ')=-\tfrac{27}{5}s$), and proved the exact Landau-pole collapse on the simultaneous $A_{YQQ}=\operatorname{Tr}(YQ')=0$ branch ($(D_-,L_-)=(-11s,16s)$, $b'=465s^2$, $\Lambda_{\mathrm{LP}}=301.6\text{ GeV}$).
   - Raised `sMSSM_2026_Model_I_Dflat` $\lambda_s$ from `0.025` to `0.045`.
8. **Audit & C++17 (`audit_literature.py`, `crosscheck.cpp`) fixes:**
   - Fixed `abs_theta_exact` key and `AUD-04` per-gen phrasing (`-3*d - e - 3*hd + hu`) and `AUD-08` negative-excess handling.
   - Slurm job `64140782` caught JSON substring match (`"S"` inside `"N"`'s `"charges"`) in `crosscheck.cpp`; anchored searches to `": {"`.
   - Caught `0.36%` `g1_mz` vs `sqrt(5/3)*gZ*sqrt(s2w)` input mismatch in `crosscheck.cpp` T2; aligned inputs, yielding `T1=4.004e-12`, `T2=1.235e-11`, `T3=6.476e-07`, `T4=1.477e-07`, `T5=1.741e-07`.
   - Slurm gate job `64140982` (packed on `64141028`) passed `CPP17_CROSSCHECK_PASS`, `TAMPER_TESTS=30/30`, and `MANIFEST_FILES_VERIFIED=21`, then caught compiled `scripts/crosscheck_bin` still on disk during `check_hygiene()`; added `cpp_bin.unlink(missing_ok=True)` immediately after execution.
9. **Round-1 review revision (`#13659` comment `8205497313`):**
   - Re-verified primary PDFs: Morrissey & Wells (`hep-ph/0512019v1`, p. 3 Eqs. (4)–(6) and p. 5–7 Sec. V Eqs. (15)–(18)), King, Moretti & Nevzorov (`hep-ph/0510419v2`, PDF pp. 33–34 / paper pp. 32–33, Sec. 5.1 Eqs. (68)–(70) & (72); symbolically confirmed exact `g_1'^2` coefficient `0` in Eq. (72)), and Barger, Langacker, Lee & Shaughnessy (`hep-ph/0603247`, p. 18, Eqs. (60)–(65)).
   - Point 1: Explicitly credited Morrissey & Wells for `proof.md` §§1.1–1.2 and King, Moretti & Nevzorov for the D-term cancellation in Theorem 4, presenting them as machine-verified reproductions and adding a Reproduced vs. New Contributions summary table in `proof.md` (and updated `README.md`, `prove_theorem_1.py`, `prove_theorem_4.py`).
   - Point 2: Rewrote `AUD-08` (`flagged: false`, non-contradiction bound-vs-decoupling check; audit now `10` checked, `6` flagged, `4` unflagged PASS) and removed all `"naive overstatement"` / contradiction phrasing across `proof.md`, `README.md`, `prove_theorem_4.py` (renamed keys `rayleigh_BLLS_mh_upper_GeV`, `mh_BLLS_upper_bound_tree_GeV`, `bound_gap_above_MSSM_tree_GeV`), and `audit_literature.py`: BLLS Eq. (65) and MW Eq. (2) are stated as valid Rayleigh-quotient upper bounds (`50.72 <= 54.71 <= 72.94 GeV`).
10. **Round-2 review revision (`#13659` comment `8212136482`):**
    - Point 1: Explicitly qualified all Theorem 3 bounds (`M_{Z'}^{\min}`, `v_S^{\min}`, `lambda_S^{\max}`, F-term ceiling `<= 0.243 GeV`, D-term tuning, sfermion tachyon floors, and Table 3 in `proof.md`, plus `README.md`, `prove_theorem_3.py` -> `results_t3.json` `inputs.decay_assumption`, and `AUD-02`) as assuming **SM-only $Z'$ decays**, matching CMS `2612.24851v1` Table 1 & Table 2 / Fig. 6. Added the exact `3 nu_R` width/BR dilution factors from `results_t1.json` (`1.0667x`/`0.9375` $\psi$, `1.4545x`/`0.6875` $\chi$, `1.5556x`/`0.6429` $\eta$, `1.3030x`/`0.7674` $S$, `1.0000x`/`1.0000` $N$) and noted that `BM1`–`BM5` have open charginos/sfermions below $M_{Z'}/2$, explaining how reduced $\mathcal{B}(\ell\ell)$ relaxes $M_{Z'}^{\min}$, $v_S^{\min}$, $\lambda_S^{\max}$, D-term tuning, and tachyon floors.
    - Point 2: Removed `'anomaly-free'` and `'irreducible'` from `proof.md` §1.3 item 3, Reproduced-vs-New table, `README.md` T1 row, `prove_theorem_5.py` comments/key (`Delta_EW_Dprime_Hu_5p1TeV`), and the issue body: restated as cancelling **only the three mixed SM–SM–$U(1)'$ anomalies** ($2A_3=2A_2=6A_1=0$), with $\operatorname{Tr}(YQ')=-5s$ and $A_{YQQ}=-s^2$ nonzero for unsplit exotics ($D_-=L_-=0$) and cancellable via chiral splitting of $(D,L)$ (Sec. 5.2, Landau-pole collapse to `301.6 GeV`).
