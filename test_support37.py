"""Support membership checks. These tests do not verify distribution."""
from pathlib import Path
import json
import os
import unittest

import support37 as s


class SupportChecks(unittest.TestCase):
    def test_digest(self):
        with self.assertRaises(ArithmeticError):
            s.certificate(b"{}")

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"pinned witness required")
    def test_replay(self):
        data = Path(os.environ["PRIME37_WITNESS"]).read_bytes()
        self.assertEqual(s.certificate(data),dict(count=193753,obstruction=149856557))
        w = json.loads(data)
        w["theta"][800] = [0]*9
        with self.assertRaises(ArithmeticError):
            s.signs(w)
        w["theta"][-1] = [0]*9
        with self.assertRaises(ArithmeticError):
            s.obstruction(w)


if __name__ == "__main__":
    unittest.main()
