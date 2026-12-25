#!/usr/bin/env python3
"""Hypothesis-test selection + execution entry point (thin wrapper).

    python3 hypothesis_test.py --data data.csv [--table T] [--target Y]
                               [--group G] [--paired] [--alpha 0.05]
                               [--correction holm|bonferroni|bh]

Prints assumption checks, chosen method + rationale + rejected
alternative, primary test and corrected post-hoc comparisons as JSON.
Forwards to stats_analysis.py --test (single engine, same numbers).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_analysis  # noqa: E402

if __name__ == "__main__":
    argv = sys.argv[1:]
    if "--self-test" in argv:
        sys.exit(stats_analysis.main(["--self-test"]))
    sys.exit(stats_analysis.main(["--test"] + argv))
