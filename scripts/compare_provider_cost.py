"""Pair two release provider_868 executables on one Linux CPU.

Build the candidate with cargo test --release --locked -p cfd-math
--test provider_868 --no-run. For the pre-migration control, copy the
same test up to (excluding) workspace_rebinds_operator_and_resizes and
its #[test] attribute to the comparison source before compiling.
Pass the absolute baseline and candidate executable paths, in order.
"""
import json
import os
import re
import statistics
import subprocess
import sys


def run(path, cached=False):
    cpu = min(os.sched_getaffinity(0))
    name = "repeated_workspace_cost" if cached else "provider_cost"
    output = subprocess.check_output(
        ["taskset", "-c", str(cpu), path, name, "--exact", "--include-ignored",
         "--nocapture", "--test-threads=1"],
        stderr=subprocess.STDOUT,
        text=True,
    )
    prefix = "cached ConjugateGradient" if cached else "cg"
    rows = re.findall(prefix + r" n=(\d+) median_ns=(\d+) bytes=(\d+) calls=(\d+)", output)
    measurements = [list(map(int, row)) for row in rows]
    if [r[0] for r in measurements] != [1024, 16384]:
        raise ValueError(output)
    return measurements


def compare(baseline, proposed, cached):
    samples = []
    for pair in range(12):
        if pair % 2 == 0:
            a, b = run(baseline), run(proposed, cached)
        else:
            b, a = run(proposed, cached), run(baseline)
        samples.append([a, b])
    print(json.dumps({"cached": cached, "samples": samples}))
    passed = True
    for i in range(2):
        old, new = zip(*[(a[i], b[i]) for a, b in samples])
        ratio = statistics.median(y[1] / x[1] for x, y in zip(old, new))
        print(f"cached={cached} n={old[0][0]} paired_ratio={ratio:.5f} "
              f"bytes={new[0][2]} calls={new[0][3]}")
        passed &= ratio <= 1.10 and all(
            y[j] <= (0 if cached else x[j]) for x, y in zip(old, new) for j in (2, 3)
        )
    return passed


if __name__ == "__main__":
    control, candidate = sys.argv[1:]
    cold = compare(control, candidate, False)
    warm = compare(control, candidate, True)
    if not (cold and warm):
        sys.exit("regression")
