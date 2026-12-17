import itertools
import random
import unittest

from positive_moment_recurrence import Failure, first_failure, moments, recurrence, verifies


class TestMoments(unittest.TestCase):
    def test_edge_cases(self):
        self.assertEqual(moments({0: 7}, 4), (7, 0, 0, 0))
        self.assertEqual(recurrence({0: 7}), (0,))
        self.assertEqual(recurrence({}), ())
        self.assertTrue(verifies({}, (1, 2, 3)))
        self.assertIsNone(first_failure({}, ()))

    def test_known(self):
        self.assertEqual(recurrence({-1: 2, 2: 1}), (2, 1))
        self.assertEqual(first_failure({-1: 2, 2: 1}, (2, 0)), Failure(1, 6, 0))

    def test_minimum_recurrences(self):
        rng = random.Random(98271)
        for _ in range(800):
            w = {x: rng.randrange(1, 20) for x in rng.sample(range(-20, 21), rng.randrange(10))}
            a = recurrence(w)
            d = len(w)
            self.assertEqual(len(a), d)
            v = [sum(c * x**t for x, c in w.items()) for t in range(30)]
            self.assertEqual(moments(w, 30), tuple(v))
            self.assertTrue(all(v[t+d] == sum(c * v[t+h] for h, c in enumerate(a))
                                for t in range(30-d)))
            self.assertTrue(verifies(w, a))
            self.assertIsNone(first_failure(w, a))

    def test_finite_failure_matches_direct(self):
        for bases in itertools.combinations(range(-3, 4), 3):
            w = {x: k+1 for k, x in enumerate(bases)}
            for d in range(4):
                for a in itertools.product(range(-2, 3), repeat=d):
                    checks = [Failure(t, sum(c*x**(t+d) for x,c in w.items()),
                                       sum(c*wgt*x**(t+h) for h,c in enumerate(a)
                                           for x,wgt in w.items()))
                              for t in range(9)]
                    want = next((f for f in checks if f.actual != f.proposed), None)
                    self.assertEqual(first_failure(w, a), want)
                    self.assertEqual(verifies(w, a), want is None)
                    if want is not None:
                        self.assertLessEqual(want.step, d)

    def test_validation(self):
        for bad in ({0: -1}, {0: 0}, {0: True}, {False: 3}, {1.5: 4}):
            with self.assertRaises(ValueError):
                recurrence(bad)
        with self.assertRaises(ValueError):
            moments({}, -1)
        with self.assertRaises(ValueError):
            verifies({0: 3}, [False])


if __name__ == '__main__':
    unittest.main()
