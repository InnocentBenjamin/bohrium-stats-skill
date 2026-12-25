#!/usr/bin/env python3
"""Descriptive statistics table entry point (thin wrapper).

    python3 describe.py --data data.csv [--table T] [--group G] [--target Y]
                        [--out stats_table.md]

Forwards to stats_analysis.py --describe so numbers always come from the
single engine. --self-test forwards to the engine self-test.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_analysis  # noqa: E402

if __name__ == "__main__":
    argv = sys.argv[1:]
    if "--self-test" in argv:
        sys.exit(stats_analysis.main(["--self-test"]))
    sys.exit(stats_analysis.main(["--describe"] + argv))
