"""Compare moment procedures on exactly the same integer samples."""
import csv
import sys
from fractions import Fraction as Q
from pathlib import Path
import envelope as e
from fast_envelope import extremum
import overlap as o


def compare(s, joint, r):
    h = e.total_hist(s, joint)
    cap = len(h)-1
    if not 1 <= r <= cap:
        raise ValueError("order outside lattice")
    data = e.moments(h, r)
    last = sum((-1)**j * x for j, x in enumerate(data))
    prev = last-(-1)**r*data[r]
    raw_lo, raw_hi = sorted((last, prev))
    adj_lo, adj_hi = max(0, raw_lo), min(data[0], raw_hi)
    best_lo = extremum(cap, data, True)[0]
    best_hi = extremum(cap, data, False)[0]
    if not adj_lo <= best_lo <= h[0] <= best_hi <= adj_hi:
        raise ValueError("unexpected ordering")
    gap = best_hi-best_lo
    shrink = Q(1)-gap/(adj_hi-adj_lo) if adj_hi>adj_lo else Q(0)
    return (s, r, h[0], raw_lo, raw_hi, adj_lo, adj_hi, best_lo, best_hi,
            data[r], adj_hi-adj_lo, gap, shrink)


def benchmark(out):
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("s","r","actual","adjacent_raw_lo","adjacent_raw_hi",
                     "adjacent_lo","adjacent_hi","lp_lo","lp_hi","raw_width",
                     "clipped_width","lp_width","shrink_vs_clipped"))
    for s, joint in o.read_blocks(Path(__file__).with_name("expansion_counts.csv")).items():
        if s >= 28:
            for r in (7, 9, 11, 12, 13):
                writer.writerow(compare(s, joint, r))


if __name__ == "__main__":
    benchmark(sys.stdout)
