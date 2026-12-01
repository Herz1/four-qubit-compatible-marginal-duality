# Curated numerical results

- results_summary.json: compact summary of the main finite experiments.
- random_sweep_summary.json: 50,000 arbitrary nonempty-subset weight/state samples.
- proper_subset_sweep.json: 50,000 samples with masks 1 through 14.
- marginal_hamiltonian_sweep.json: 10,000 samples of the exact dual operator inequality.
- triple_layer_sweep.json: 2,000 direct states and 200 alternating seesaw starts for the known permutation-invariant triple-layer scalar inequality.
- stronger_operator_bound_counterexample.json: GHZ counterexample to the strictly stronger operator bound W <= I+3 rho; not a counterexample to the actual positive-part trace inequality.

The raw experiments are floating-point exploratory checks, not proofs.
- lp_seesaw_summary.json: 480 alternating fixed-projector max-min LP / top-eigenvector starts; heuristic only.
- marginal_hamiltonian_30k_summary.json: 30,000-case direct search of the equivalent operator inequality.
