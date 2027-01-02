# Tide Predictions — Quantum Tide Theory · Distinctive Predictions (unified project)

> **Position**: the unified experiment project for the Quantum Tide Theory's **distinctive predictions**. Each "Gate" is a sub-direction, derived independently and closed independently. This is not a project for one single prediction.
> **Nature**: symbolic (sympy) + numerical (numpy/scipy) double verification; every step is traceable ("source" = an existing result in an upstream preprint, "new derivation" = derived in this project).
> **Upstream anchors**: preprints 1.0–1.11 (see each Gate directory).
>
> **Entry point**: the full map of the theory — all 93 Zenodo records and the six code repositories — is the [Quantum Tide Theory 3.0 Preprint Navigation Guide](https://doi.org/10.5281/zenodo.25871357) (DOI 10.5281/zenodo.25871357).

## Gate list

| Gate | Distinctive prediction | Status |
| --- | --- | --- |
| Gate 1 | Observer-dependent gravity corrections (observer internalization ⟹ different λ_c sees different long-range/cutoff) | ✅ closed = **negative result** (2026-09-25) |
| Gate 2 | Intrinsic Kramers material-symmetry prediction (π-flux T²=−1 ⟹ Kramers degeneracy survives T-breaking) | ✅ closed = **positive result, the distinctive prediction holds** (2026-09-25) |
| C1 | Pure 1/t (no logarithmic-periodic oscillation) | ✅ closed = an identity, downgraded to a criterion (2026-09-25) |
| Gate 3 | Color ⟹ chirality (a color triplet necessarily comes with chiral structure) | ✅ closed = structural-constraint direction (2026-09-25) |
| Gate 4 | Quantum-clock corrections (time resolution depends on the modular-flow spectrum) | ✅ closed = negative result (confuses spectral gap with spectral width, 2026-09-25) |
| Gate 5 | Quantization-truncation imprint (quantum noise spectrum discrete and non-uniform) | ✅ closed = interpretation, not a prediction (2026-09-25) |
| Born | Born deviation criterion (deviation from \|ψ\|² ⟺ an external observer) | ✅ refined (2026-09-25): spherical-harmonic expansion gives the quantitative deviation D |
| Gate 2 extension | Robustness of intrinsic Kramers against T-breaking (Haldane scan up to t₂=5.0) | ✅ derived (2026-09-25): strong T-breaking robustness established |
| C₂(z) material correspondence | The observable signature of the even-m selection rule (spinor BEC / magnetic Hopfions) | ✅ derived (2026-09-25): the full theorem chain (spherical-harmonic selection rule) + even-m power gap of 4 orders |
| Gate 3 refinement | Verification of the color⟹chirality logic chain | ✅ derived (2026-09-25): forward chain verified; the converse depends on uniqueness |
| Self-reference → quantum information | Spectral projections PVM = stabilizer-code building blocks | ✅ derived (2026-09-25): Hermitian D ⟹ spectral projections ⟹ PVM ⟹ stabilizer-code building blocks |
| Modular-flow quantum metrology | A different angle (spectral discreteness) | ❌ derived (2026-09-25): still a standard result, no distinctive prediction |
| Standard predictions (gravity side) | Black-hole shadow / GW dispersion / GRB delay / dimensional flow (**standard, not distinctive**) | ✅ derived (2026-09-25): orders of magnitude established; all unmeasurable / no framework origin |

> **One line**: all 6 Gates + C1 + 5 priority directions are closed/derived; the **only positive result = Gate 2 (intrinsic Kramers)**.

---

## Gate 1: Observer-dependent gravity corrections (closed = negative result)

### Derivation chain (each step labeled "source" or "new derivation")

| Step | Content | Nature |
| --- | --- | --- |
| 1 | No external observer ⟹ scale invariance ⟹ observer state ρ=C/λ (log-uniform spectrum, no characteristic scale) | source (preprint 1.3 §3, uniqueness theorem) |
| 2 | A real observer's spectrum has **finite support** λ∈[λ_min, λ_c] (the observer has a resolution upper bound) | new hypothesis |
| 3 | The truncation introduces a characteristic scale Δ=ln(λ_c/λ_min), breaking scale invariance | new derivation |
| 4 | The support of h(ω)~log\|ω\| is cut to \|ω\|≤Δ ⟹ the 1/t tail of G(t) is modified | new derivation |
| 5 | Hard cutoff → oscillating (logΔ)sin(Δt)/t; smooth cutoff → exponential tail | new derivation |
| 6 | Light cone r=t ⟹ V(r)=1/r modified, characteristic scale r~Δ=ln(λ_c/λ_min) | new derivation |

### The physical question in one sentence

Preprint 1.3 proves the **omniscient** observer (ρ=C/λ, no truncation) → pure 1/r. But a real observer is **finite** (has a resolution bound λ_c). That truncation breaks scale invariance and produces an **observer-dependent gravity correction** with a characteristic scale set by the observer's "resolution range" Δ=ln(λ_c/λ_min). Gate 1 computes the form + magnitude of this correction.

### Experiments

| Experiment | Type | Question | Result |
| --- | --- | --- | --- |
| `exp_scale_invariance` | symbolic | the unique solution of scale invariance ρ(cλ)=c⁻¹ρ(λ) = C/λ; how truncation breaks it | see `_last_run.json` |
| `exp_observer_g` | symbolic+numerical | finite-observer h(ω)=log\|ω\| truncated → G(t) tail correction | see `_last_run.json` |
| `exp_cutoff_robust` | numerical | hard vs smooth cutoff; is the correction robust | see `_last_run.json` |
| `exp_gravity_correction` | numerical | light cone r=t → V(r) correction form + magnitude + measurability | see `_last_run.json` |

### Run

```bash
py -m experiments.exp_scale_invariance
py -m experiments.exp_observer_g
py -m experiments.exp_cutoff_robust
py -m experiments.exp_gravity_correction
```

### Gate 1 final conclusion (negative result)

**Observer internalization produces no observable "observer-dependent long-range gravity correction".**

- Scale invariance has the unique solution ρ=C/λ (source, symbolically confirmed);
- Truncation introduces the characteristic scale Δ=ln(λ_c/λ_min) (new derivation, symbolically confirmed);
- But the hard-cutoff oscillation (logΔ)sin(Δt)/t is a **truncation artifact** — under a physical smooth window the tail strictly recovers 1/t (numerically confirmed);
- **G_Δ(t) converges strictly to −π/t (pure 1/t) as Δ→∞** (scipy quad).

Root cause: the observer resolution λ_c only affects short range (large frequencies), not long range (the logarithmic singularity at ω→0). Long-range 1/r is the observable part of gravity, so Gate 1 yields no measurable observer-dependent correction.

---

## Gate 2: Intrinsic Kramers material-symmetry prediction (closed = positive result, the distinctive prediction holds)

### Derivation chain

| Step | Content | Nature |
| --- | --- | --- |
| 1 | spinless physical T=K ⟹ T²=+1 (no Kramers); emergent T'=JK ⟹ T'²=−1 (Kramers exists) | source (preprint 1.1 Theorems 1/5) |
| 2 | π-flux even-size self-duality ⟹ construct a real antisymmetric orthogonal J (J²=−1, JD=DJ) | source (exp7) + re-verified |
| 3 | Under an imaginary perturbation iM (T-breaking), Kramers survives ⟺ JM=−MJ | new derivation (the core criterion) |
| 4 | The physical Haldane next-nearest-neighbor imaginary hopping (T-breaking) → Kramers still survives | new derivation (the material prediction) |

### Experiments

| Experiment | Type | Question | Result |
| --- | --- | --- | --- |
| `exp_kramers_T2` | symbolic | distinguish T'=JK (T'²=−1) from physical T=K (T²=+1) | see `_last_run.json` |
| `exp_kramers_J` | numerical | π-flux D + emergent J, self-dual JD=DJ | see `_last_run.json` |
| `exp_kramers_breakT` | numerical | imaginary perturbation iM, Kramers survives ⟺ JM=−MJ | see `_last_run.json` |
| `exp_kramers_haldane` | numerical | the physical Haldane term (next-nearest-neighbor imaginary hopping) breaks T yet Kramers survives | see `_last_run.json` |

### Gate 2 final conclusion (positive result)

**A spinless system with physical time reversal T²=+1 has no Kramers degeneracy, but the π-flux emergent T'=JK (T'²=−1) imposes Kramers degeneracy — impossible in the standard theory, distinctive to this framework.**

- T'=JK protects Kramers ⟺ J·H*·J⁻¹=H ⟺ JM=−MJ (imaginary perturbation iM, M real antisymmetric);
- M anticommutes with J → Kramers survives; M commutes with J → Kramers broken (both extremes verified numerically);
- The physical Haldane next-nearest-neighbor imaginary hopping (a genuine T-breaking perturbation) → Kramers still survives (**all of t₂=0.1~5.0; Gate 2 extension `exp_gate2_extension` pushed to 5.0**).

Testable material prediction: a real material realizing π flux (frustrated magnets / cold-atom π-flux lattices / topological materials) should exhibit the Kramers double degeneracy of a spinless system, robust against T-breaking perturbations.

### Run

```bash
py -m experiments.exp_kramers_T2
py -m experiments.exp_kramers_J
py -m experiments.exp_kramers_breakT
py -m experiments.exp_kramers_haldane
```

---

## Born deviation criterion (refined)

### Derivation chain (source: preprint 1.0 §4/§6)

| Step | Content | Nature |
| --- | --- | --- |
| 1 | Self-reference (no external observer) ⟹ SO(3)-covariant probabilities ⟹ p=f(m̂·n̂) (the weak proposition, Theorem 1) | source |
| 2 | Converse: p depends on an absolute direction ⟺ an external reference frame exists (the deviation criterion, Theorem 2) | source |
| 3 | Deviation D = (Σ_{ℓ≥1, m≠0} \|c_{ℓm}\|²)^{1/2} (spherical-harmonic expansion, counting only azimuthal components) | refinement |

### Refinement results (exp_born_precision)

- **Pure Born**: D ≈ 0.03 (numerical noise, →0 as sampling N grows) — no external observer;
- **Preferred direction ε introduced**: D ≈ 2.04·ε (linear; at ε=0.1, D≈0.2, far above noise) — the quantitative signature of an external observer.

**Key clarification**: D counts only the **m≠0** spherical harmonics (Y_{ℓm} contains e^{imφ}; only m≠0 corresponds to "azimuthal dependence" = transverse preference = an external reference frame). The m=0 harmonics Y_{ℓ0} are axisymmetric (depend only on the polar angle cosθ) and do not violate SO(3) covariance.

**Honest boundary**: the selling point is the "deviation ⟺ external observer" criterion, not a derivation of Born itself ((1+x)/2 is an input; arXiv:2604.27125 already took the Born derivation).

### Run

```bash
py -m experiments.exp_born_precision
```

---

## Priority directions (all derived by 2026-09-25)

### Gate 2 extension: robustness of intrinsic Kramers against T-breaking

| Experiment | Type | Result |
| --- | --- | --- |
| `exp_gate2_extension` | numerical | Haldane T-breaking scanned to t₂=5.0, Kramers still survives (strong robustness); commuting perturbations break it (the criterion JM=−MJ established) |

**Conclusion**: intrinsic Kramers is strongly robust against "T-breaking imaginary perturbations" (survives to t₂=5.0) and sensitive to "pseudospin-commuting perturbations" (broken) — the observable distinction between "intrinsic vs standard Kramers". Honest note: the spinless "no physical Zeeman response" is definitional; the extension's value is pinning down the criterion's strength range, not a new independent prediction.

### C₂(z) material correspondence: the observable signature of the even-m selection rule

| Experiment | Type | Result |
| --- | --- | --- |
| `exp_c2z_material` | symbolic+numerical | spherical-harmonic selection rule Y(φ+π)=(−1)^m Y with error 2.3e-15; antisymmetric-field even-m power 1.2e-3 vs odd-m 12.7 (4 orders apart) |

**Conclusion**: the complete derivation chain of the C₂(z) even-m selection rule is established — theorem step 2 (spherical-harmonic selection rule, error 2.3e-15) + step 3 (antisymmetric ⟹ even m = 0, including the ℓ=0 monopole). The material-measurable signature = vanishing even-m power in the far-field spherical-harmonic decomposition (spinor BEC / magnetic Hopfions). The even-m audit of real Hopfions Q=2,3,4 (<10⁻⁶) lives in the `hopf_skyrme_cpu` project (paper draft §4.3).

### Gate 3 refinement: the color ⟹ chirality logic chain

| Experiment | Type | Result |
| --- | --- | --- |
| `exp_gate3_precision` | symbolic | every ring of the forward chain verified; the converse depends on su(3) source uniqueness (an open problem) |

**Conclusion**: the forward proposition (two Z₂'s ⟹ su(3)) is verified ring by ring symbolically; the converse (su(3) ⟹ two Z₂'s) has strength equal to the su(3) source uniqueness, which is open.

### Self-reference → quantum information

| Experiment | Type | Result |
| --- | --- | --- |
| `exp_gate_selfref_qinfo` | numerical | spectral projections form a PVM (completeness 5e-16, orthogonality 2e-16) = stabilizer-code building blocks |

**Conclusion**: the full chain "Hermitian D ⟹ spectral projections {P_k} ⟹ projection-valued measure (PVM) ⟹ stabilizer (quantum error-correcting) code-space projections" holds. The only open layer is "which errors are corrected" (the Knill–Laflamme c_ab values, requiring a specified error model).

### Modular-flow quantum metrology (a different angle)

| Experiment | Type | Result |
| --- | --- | --- |
| `exp_gate_modular_metrology` | numerical | spectral discreteness = a standard finite-dimensional fact, not framework-distinctive |

**Conclusion**: Gate 4 killed the "spectral gap" angle; this experiment kills the "spectral discreteness" angle — neither is a framework-distinctive observable difference. This P2 direction has no distinctive prediction.

### Run

```bash
py -m experiments.exp_gate2_extension
py -m experiments.exp_c2z_material
py -m experiments.exp_gate3_precision
py -m experiments.exp_gate_selfref_qinfo
py -m experiments.exp_gate_modular_metrology
```

---

## Standard predictions (gravity side; standard, not distinctive; derived 2026-09-25)

> **Position**: v9 Step 3 "gravity-side standard predictions" (incidental, **not distinctive**). Any heat-kernel-expansion / quantum-foundation framework gives similar forms — they **cannot distinguish the framework**. Value = framework parameter origins + order-of-magnitude anchoring + an entry point for LQG/CDT dialogue.

| Experiment | Type | Result |
| --- | --- | --- |
| `exp_standard_predictions` | numerical | black-hole shadow $(l_P/M)^2$ = 1.2e-78 (stellar) / 2.8e-96 (M87*); GW dispersion $\frac32(k/M_P)^2$ = 1.7e-81 (100 Hz); GRB delay: linear 33.7 s / quadratic 4.1e-15 s; dimensional flow d_s readout 2.01/3.01/4.02 (λ_c seed not computed) |

**Conclusion (honest)**: all four standard predictions are orders of magnitude below measurable thresholds, or not directly computed by the framework:

- **Black-hole shadow** ~1e-78 (EHT precision 1e-1 — 77 orders short);
- **GW dispersion** ~1e-81 (LIGO precision 1e-15 — 66 orders short);
- **GRB delay**: the linear 33.7 s is measurable but **the framework has no Lorentz-breaking origin** (the low-energy effective theory is Lorentz-covariant; the "minimal length" = a discretization cutoff gives no Lorentz breaking); the quadratic 4.1e-15 s is unmeasurable;
- **Dimensional flow**: only the λ_c seed; the running function $d_s(\sigma)$ is not directly computed.

**Position**: not falsifiable hard goods (those live on the geometric/algebraic/topological side); it is "the pass line + a community entry point".

### Run

```bash
py -m experiments.exp_standard_predictions
```

---

## Analogue gravity (the acoustic-metric probe of Gate 1's observer-gravity corrections, filed 2026-09-30)

| Experiment | Type | Result |
| --- | --- | --- |
| `acoustic_probe` | symbolic | the 1+1D acoustic metric (Painlevé–Gullstrand) scalar curvature R = −2c''/c (second derivative of the sound speed over the sound speed) — the curvature anchor of analogue gravity (BEC acoustic horizons), pure print |

---

## The von Neumann division of labor

- **Symbolic (sympy)**: identity-level claims (unique solutions of functional equations, analytic forms of Fourier kernels, T² signs) — exact, no rounding error;
- **Numerical (numpy/scipy)**: concrete computations (truncated spectra, tail fits, self-dual J, degeneracy multiplicities) — concrete numbers.

## Related

- Related working derivations: the v9 action guide; the Gate 1 closure (observer gravity corrections — negative result); the Gate 2 closure (intrinsic Kramers, π-flux T²=−1 — the framework-distinctive prediction holds).
- Upstream (Gate 1): preprint 1.3 *The observer-state route to long-range gravity* — DOI [10.5281/zenodo.22814210](https://doi.org/10.5281/zenodo.22814210); code `gauge_emergence/experiments/exp_gravity_uniqueness.py`
- Upstream (Gate 2): preprint 1.1 *Emergence of Internal SU(2)* — DOI [10.5281/zenodo.22718774](https://doi.org/10.5281/zenodo.22718774); code `self_ref_spacetime/experiments/exp7_k2_*.py`
- Published papers of this project: *Intrinsic Kramers degeneracy* — DOI [10.5281/zenodo.23119144](https://doi.org/10.5281/zenodo.23119144); *The C₂(z) even-m selection rule* — DOI [10.5281/zenodo.23118948](https://doi.org/10.5281/zenodo.23118948)
- Archived copy of this repository: [10.5281/zenodo.25833576](https://doi.org/10.5281/zenodo.25833576)
