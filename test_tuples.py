import csv
from itertools import combinations
from pathlib import Path
import unittest
import tuples


class Shifts(unittest.TestCase):
    def test_small(self):
        for k in range(2,7):
            for length in range(1,18):
                expected = [(0,)+r for r in combinations(range(2,length+1,2),k-1)
                            if tuples.admissible((0,)+r)]
                self.assertEqual(tuples.search(k,length)[0],expected)

    def test_extremal(self):
        rows, _ = tuples.search(37,168)
        self.assertEqual(len(rows),2)
        self.assertEqual(tuples.search(37,166)[0],[])
        h = rows[0]
        self.assertEqual([(x,y) for x,y in combinations(h,2) if y-x > 162],
                         [(0,168),(2,168)])
        self.assertEqual(rows[1],tuple(168-x for x in h[::-1]))
        residues = (1,1,4,3,5,1,7,9,11,5,15,1)
        self.assertEqual(len(tuples.primes(37)),len(residues))
        for p,r in zip(tuples.primes(37),residues):
            self.assertNotIn(r,{x%p for x in h})

    def test_table(self):
        with Path(__file__).with_name("tuples.csv").open() as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows,[list(map(str,row)) for row in tuples.certify()])
        self.assertEqual([int(row[1]) for row in rows[1:]],[1,2,2,4,6,7])
