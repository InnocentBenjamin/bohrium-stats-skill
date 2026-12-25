#!/usr/bin/env python3
"""Effect-size entry point (thin wrapper).

    python3 effect_size.py --data data.csv [--table T] [--target Y] [--group G]

Prints the primary effect size with 95% CI (Hedges g / rank-biserial r /
eta-squared / epsilon-squared, chosen by the same decision table) plus
post-hoc effects with adjusted p-values. Forwards to
stats_analysis.py --effect (single engine, same numbers).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_analysis  # noqa: E402

if __name__ == "__main__":
    argv = sys.argv[1:]
    if "--self-test" in argv:
        sys.exit(stats_analysis.main(["--self-test"]))
    sys.exit(stats_analysis.main(["--effect"] + argv))
