import contextlib
import io
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import cyclic_sequencing_counts as C  # noqa: E402


class KnownValues(unittest.TestCase):
    def test_rows(self):
        for n in range(1, 8):
            self.assertEqual(C.tc_row(C.path_profiles(n), n), C.TC_ROWS[n])

    def test_support_sizes(self):
        self.assertEqual([len(C.path_profiles(n)) for n in range(1, 8)], [1, 1, 2, 5, 16, 59, 234])

    def test_sequencings(self):
        self.assertEqual([C.count_realize(tuple([1] * (n - 1)), n) for n in (2, 4, 6, 8)], [2, 8, 24, 192])
        self.assertEqual(C.count_realize((1, 1, 1, 1), 5), 0)

    def test_balanced_exceptions(self):
        self.assertFalse(C.realize(C.balanced((1, 1), 6), 6))
        self.assertFalse(C.realize(C.balanced((1, 1, 0), 7), 7))
        self.assertTrue(C.realize(C.balanced((1, 0, 0), 7), 7))

    def test_explicit_formula(self):
        E = C.E_enum(6)
        for (j, a, b), v in E.items():
            self.assertEqual(C.E_explicit(6, j, a, b), v)


class QuickRun(unittest.TestCase):
    def test_quick(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertTrue(C.main(quick=True))


if __name__ == '__main__':
    unittest.main()
