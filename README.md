# Constructive Spin Alignment for Structured Entangled States

**Working paper v0.2.0 · 2 December 2026 · unrestricted conjecture unresolved**

[Read the paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [中文说明](README.zh-CN.md) · [Reproducibility](docs/reproducibility.md) · [Corrections and limitations](audit/corrections.md)

This project studies compatible-marginal spin alignment: whether a positive weighted sum of reductions of one quantum state is spectrally majorized by the corresponding aligned product-state output. It develops analytic results for specified entangled input families and a quantitative four-qubit sufficient condition.

The repository began as a four-qubit LP exploration, hence its original URL. The current paper goes beyond four qubits for its structured-state theorems. The LP reformulation is standard finite minimax/cover duality; it is not the principal research claim.

## Results and exact scope

| Result | Inputs | Weights and reference | Status |
|---|---|---|---|
| Constructive graph alignment | Graph-diagonal states for any number of sites and any integer local dimension; local-unitary images and convex mixtures | Every subset weight; flat reference I/d | Analytic proof using classical compression; explicit simultaneous witness |
| Stabilizer corollary | All pure qubit stabilizer states and the corresponding convex hull | Every subset weight; flat reference | Follows from known local-Clifford graph normal form |
| Vacuum–single-excitation / W class | All states in the convex hull of local-unitary images of span(vacuum, single excitations) | Arbitrary one-site-erasure weights; arbitrary site-dependent qubit references | Analytic active-set block proof |
| Symmetric subspace | States supported on Sym^n(C^d), including a noiseless reference | Arbitrary one-site-erasure weights at flat reference; arbitrary site-dependent references for qubits | Analytic Gram-sector proof in every d |
| All uniform subset layers | Symmetric-subspace qubit inputs | Every nonnegative weight depending only on subset size; flat reference | Corollary of Ahmed et al.'s loss–cloning decomposition and Lieb–Solovej majorization, with explicit coefficients |
| Four-qubit moment region | Pure states with total one-body Bloch length squared A1 ≤ 17/10, and their convex hull | Arbitrary one-erasure weights and site-dependent qubit references, by lifting | Analytic proof with exact rational polynomial checks; extends the previously reported A1 ≤ 4/5 condition |
| Four-qubit Schmidt region | Pure states with largest Schmidt probability ≤ 1/2 across at least one 2\|2 partition, and their convex hull | Arbitrary one-erasure weights and site-dependent qubit references, by lifting | Analytic Werner–Holevo-map proof |
| Parity-preserving four-qubit states | All density matrices commuting with a product of four local Pauli axes; stated reference extension and convex hull | Arbitrary one-erasure weights and arbitrary site-dependent qubit references | Complete analytic parity-subspace theorem from polar and moment bounds; includes number-conserving states |
| Number-conserving four-qubit states | Density matrices commuting with total excitation number, including the stated reference extension | Arbitrary one-erasure weights and arbitrary site-dependent qubit references | Analytic two-excitation matching bound, sector decomposition, and weight lifting |
| Downward-flow obstruction | A specific four-qubit GHZ input/projector | A proposed signed Möbius repair algorithm | Exact counterexample to that algorithm; a valid witness still exists |

Support on the symmetric subspace is stronger than permutation invariance of a mixed state. The graph result does not claim a normal form for every stabilizer state in composite local dimension. The A1 condition is a pure-state condition; it does not apply automatically to every mixed state having a small measured A1.

## The four-qubit quantitative theorem

For a pure four-qubit density matrix rho, write

    W(rho) = sum_i rho_{-i} tensor I_i,
    A1(rho) = sum_{i=1}^4 sum_{alpha=x,y,z} (tr rho sigma_i^alpha)^2.

The paper proves

    A1(rho) <= 17/10  =>  W(rho) ≺ diag(4,1,1,1,1,0,...,0).

The proof combines exact purity identities, a spin-flip kernel, a two-dimensional spectral compression, and three rational polynomial certificates. See Section 7 of the PDF; theorem labels in the LaTeX source are authoritative if pagination changes.

A small-active-set lifting lemma extends this conclusion to arbitrary one-erasure weights and arbitrary site-dependent qubit reference states. The paper also proves alignment on the entire even and odd parity subspaces. By sector decomposition this covers every state commuting with total parity, including all number-conserving four-qubit inputs. The stronger Pauli-error bound is proved on the two-excitation sector and in the specified parity branches; it is not claimed for every low-Bloch parity input.

This extends a sufficient region. It does not establish the same inequality for all pure states. No assertion is made that A1 ≤ 17/10 is optimal.

## Reproduce the checks

Python 3.10 was used. From the repository root:

    python -m pip install -r requirements.txt
    python tests/run_core_tests.py
    python scripts/check_artifacts.py
    python src/moment_certificate.py

The curated suite combines exact finite arithmetic identities with floating-point implementation checks. It includes independent partial traces, all 64 labelled four-qubit graphs, composite-dimension graph examples, rational W-class block identities, symmetric reference-assisted outputs, LP normalization checks, and the moment certificate. Finite checks do not replace the analytic proofs.

The final generated environment and test record is [audit/test-run.txt](audit/test-run.txt). The clean-source verification procedure is described in [docs/reproducibility.md](docs/reproducibility.md).

To build the paper using an installed Tectonic executable:

    python scripts/build_paper.py --tectonic tectonic

Optional PDF rendering requires requirements-paper.txt; see the reproducibility guide.

## Prior work and claim boundaries

The main sources are Song–Chen (compatible-marginal conjecture), Alhejji–Knill (classical alignment), Alhejji (two-summand majorization), Van den Nest–Dehaene–De Moor (qubit graph normal form), Bourin–Lee–Lin (Hermitian-block majorization), Lieb–Solovej (coherent cloning majorization), and Ahmed et al. (loss–cloning decomposition). Public notes by Steve11ex and Yuxuan Zhang are identified as working notes, not treated as refereed articles.

The paper credits these ingredients and gives full derivations of its stated results. The qubit symmetric one-erasure theorem also follows indirectly from the uniform-layer corollary and reference amplification. A literature search cannot establish universal priority; the proposed new combinations and quantitative estimates need external expert assessment.

The unrestricted compatible-marginal conjecture, including arbitrary four-qubit inputs and arbitrary subset weights, remains unresolved here. No counterexample to that target was found.

## Computational record and corrections

Historical random and alternating searches are preserved with their limitations. They are evidence about a finite numerical search, not proofs. In particular:

- A 30,000-trial marginal-Hamiltonian raw file was overwritten; only its progress summary survives.
- A later 10,000-trial file combines three diagnostics and shares a seed prefix with that search.
- The old triple-layer state scheduler omitted some intended families through modulo aliasing; the implementation is corrected, but the old result remains labelled historical.
- Raw LP slack and normalized weight-game values have different units; the corrected code tests the normalized equality.
- An earlier principal-down-set transport claim was false and is replaced by an exact GHZ obstruction.

See [data/README.md](data/README.md) and [audit/corrections.md](audit/corrections.md).

## Research process, citation, and license

This is an AI-assisted working paper with separate internal AI proof audits. It has not received external peer review. The public handle Herz1 identifies repository responsibility; no institution, degree equivalence, or human expert endorsement is asserted.

Use [CITATION.cff](CITATION.cff) and cite the exact release or commit. Code and original text are available under the MIT license. Downloaded third-party papers are not included in the release.

Repository: https://github.com/Herz1/four-qubit-compatible-marginal-duality
