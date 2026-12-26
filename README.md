# PC-11317: Sustained Hiding of a Thermal Perturbation Under Few-Body Hamiltonians

Complete resolution of OpenPhysics Commons problem **PC-11317** (*Do thermal black holes attain the fastest scrambling time?*) establishing sharp sustained-hiding time orders for localized perturbations of thermal equilibrium under explicit local energy normalizations.

## Main Results

1. **Incident norm cap $\sup_{u,i} \sum_{X \ni i} \|h_X(u)\| \le J$ (Theorem 1):** Sharp order $\Theta(\log N / J)$.
   - **Lower bound (§2):** Unbiased randomized Dyson-series evolved-swap estimators with matrix second-moment control and spectral clipping against the exact Helstrom sign prove $t = \Omega(\log N / J)$ even to hide once, for arbitrary geometry, time dependence, initial correlations, and finite site dimensions.
   - **Matching static two-body qubit upper bound (§§3–4):** Explicit static two-body qubit tree Hamiltonian with control registers achieves sustained hiding on every $fN$-site subset ($f < 1/2$) throughout any prescribed polynomial window (up to $2^{D^2/2}/g$) starting at $O_{f,\delta,\epsilon}(\log N / J)$ for every fixed $\beta > 0$, with no universal positive coefficient $\beta/(2\pi)$ when the finite cap $J$ is unspecified.
2. **Local thermal commutator cap $L_s = \sup_{|S|\le s,\|A_S\|\le 1} (\operatorname{Tr} \rho_\beta [H,A_S]^\dagger[H,A_S])^{1/2} = O_s(1)$ (Theorem 2, §5):** Sharp order $\Theta(1)$, realized by a static two-body qubit thermal star that also has extensive energy $\sum_X \|h_X\| = O(N)$ and bounded sum of squared couplings at every site.
3. **Total interaction budget alone $\sum_X \|h_X\| = O(N)$ (§6):** Uniform lower bound $\Omega(N^{-1/2})$ via randomized product formulas, matched for $\delta^2 < \epsilon < \delta$ by a static two-body qubit star.

## Repository Contents

- `paper.pdf` and `paper/main.pdf` (`paper/main.tex`): Complete self-contained proof (§§1–7).
- `PROOF-11317.md`: Markdown source.
- `scripts/check_11317.py`: Exact and numerical verification of 9 Pauli trees, terminal reflections, relative orthogonal rotations, swap transport, 240 path eigenpairs, and 128 characteristic functions (Python 3.9+ stdlib only).
- `AI_TRAJECTORY.md` and `trace/session_trace.jsonl`: Sanitized AI-assisted research and verification record.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and SHA-256 checksums.

## Verification

```bash
python3 -B scripts/check_11317.py
shasum -a 256 -c SHA256SUMS
```
