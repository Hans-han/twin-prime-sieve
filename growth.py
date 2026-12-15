"""Rebuild the joint certificates on the extension blocks."""
import csv
import sys
from pathlib import Path
import overlap as o


def write(stream):
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(("s", "order", "left", "right", "integer_previous", "optimum", "minorant"))
    for s, h in o.read_blocks(Path(__file__).with_name("expansion_counts.csv")).items():
        if s < 34:
            continue
        r, alt, poly, zero = o.first_order(s, h, 7)
        for u in o.domain(s, h):
            out.writerow((s, r, *u, zero[u], alt[u], poly[u]))


if __name__ == "__main__":
    write(sys.stdout)
