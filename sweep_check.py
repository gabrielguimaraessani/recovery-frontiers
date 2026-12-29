"""Each accepted mask has a separate ball certificate. The guess is heuristic."""

import csv
from math import sin, cos, pi, sqrt, atan2
from multiple_check import certificate


def check(a):
    m = 338
    alpha = 2 / (m + sqrt(m * (m + 2)))
    s = pi * a * alpha
    guess = atan2(sin(s), 2 + cos(s)) / (pi * alpha)
    candidates = sorted(
        range(max(0, int(guess) - 3), min(a, int(guess) + 5)),
        key=lambda t: abs(t - (guess - 0.34)),
    )
    row = certificate(m, 1, a, candidates)
    return row


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with open("sweep.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(
            (
                "m index q degree a extra early_count omitted worst_omitted max_completion_lo max_completion_hi baseline_lo baseline_hi gain_lo gain_hi ratio_lo ratio_hi"
            ).split()
        )
        prev = None
        for a in range(2, 170):
            row = check(a)
            assert int(row[10].replace(".", "")) <= 99995698
            if a == 106:
                assert int(row[15].replace(".", "")) == 1007789
            if a == 107:
                assert int(row[16].replace(".", "")) == 999490
            if prev is not None:
                assert row[6] - prev[6] in (0, 1)
                assert int(row[14].replace(".", "")) < int(prev[13].replace(".", ""))
            prev = row
            out.writerow(row)
            if a % 10 == 0 or a == 169:
                print(a, row[6], row[10], row[14], flush=True)
    print("All 168 extra reading counts certified with strict successive improvement.")
