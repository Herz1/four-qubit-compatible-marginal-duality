"""Curated test entry point; does not import discarded exploratory tests."""
import importlib
import sys
import time

MODULES=(
    "test_reset_maps","test_pair_problem","test_lp","test_dual_game",
    "test_dual_witness","test_cover_dual","test_swap_distribution",
    "test_disjoint_support","test_endpoint_theorems","test_separable_states",
    "test_graph_alignment","test_exact_obstructions",
    "test_w_class","test_symmetric_alignment","test_moment_certificate",
    "test_uniform_coefficients","test_number_conserving","test_parity",
)
def main():
    if not __debug__:
        raise RuntimeError("Run without -O; this suite uses Python assertions.")
    started=time.perf_counter(); count=0
    for name in MODULES:
        module=importlib.import_module(name)
        for key in sorted(vars(module)):
            function=getattr(module,key)
            if key.startswith("test_") and callable(function) and function.__module__==name:
                function(); count+=1
                print("PASS",key,flush=True)
    print(f"ALL CORE TESTS PASSED ({count} tests; {time.perf_counter()-started:.3f} s)",flush=True)
if __name__=="__main__":
    main()
