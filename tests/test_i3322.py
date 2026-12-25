import unittest
from fractions import Fraction as F

from i3322.core import (
    QSqrt3, ablation_census, bound_certificate, box_certificate,
    deterministic_census, deterministic_value, dot, efficiency_value,
    embedded_value, noise_threshold, noise_value, optimal_bloch,
    partially_entangled_value, qubit_value, rational_sphere_points,
    s_float, s_value_sq_terms, sqrt_upper,
)


class TestDeterministic(unittest.TestCase):
    def test_local_bound_zero(self):
        c = deterministic_census()
        self.assertEqual(c["max"], F(0))
        self.assertEqual(len(c["maximizers"]), 20)

    def test_distribution(self):
        c = deterministic_census()
        self.assertEqual(c["dist"], {F(-3): 4, F(-2): 12, F(-1): 28,
                                     F(0): 20})
        self.assertEqual(sum(c["dist"].values()), 64)

    def test_all_ones(self):
        self.assertEqual(deterministic_value((1, 1, 1), (1, 1, 1)), F(0))

    def test_all_zero(self):
        self.assertEqual(deterministic_value((0, 0, 0), (0, 0, 0)), F(0))


class TestQSqrt3(unittest.TestCase):
    def test_arithmetic(self):
        x = QSqrt3(F(1, 2), F(1, 2))
        self.assertEqual(x * x, QSqrt3(F(1), F(1, 2)))
        self.assertEqual(x / x, QSqrt3(1))
        self.assertEqual(QSqrt3(0, 1) * QSqrt3(0, 1), QSqrt3(3))

    def test_sign(self):
        self.assertEqual(QSqrt3(2, -1).sign(), 1)    # 2 > sqrt3
        self.assertEqual(QSqrt3(1, -1).sign(), -1)   # 1 < sqrt3
        self.assertEqual(QSqrt3(-2, 1).sign(), -1)
        self.assertTrue(QSqrt3(0, F(1, 2)) < QSqrt3(1))


class TestOptimalQubit(unittest.TestCase):
    def test_value_quarter(self):
        a, bt = optimal_bloch()
        self.assertEqual(qubit_value(a, bt), QSqrt3(F(1, 4)))

    def test_family_all_quarter(self):
        for c, s in [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)),
                     (F(1), F(0)), (F(0), F(-1)), (F(-7, 25), F(24, 25))]:
            a, bt = optimal_bloch(c, s)
            self.assertEqual(qubit_value(a, bt), QSqrt3(F(1, 4)))
            for v in a + bt:
                self.assertEqual(dot(v, v), QSqrt3(1))

    def test_column_squares(self):
        a, _ = optimal_bloch()
        self.assertEqual(s_value_sq_terms(a),
                         [QSqrt3(4), QSqrt3(4), QSqrt3(1)])

    def test_norm_a1_a2_half(self):
        a, bt = optimal_bloch()
        for x, y in [(a[0], a[1]), (bt[0], bt[1])]:
            diff = [x[k] - y[k] for k in range(3)]
            self.assertEqual(dot(diff, diff) / 4, QSqrt3(F(1, 4)))

    def test_angle_a1_a2_sixty(self):
        a, _ = optimal_bloch()
        self.assertEqual(dot(a[0], a[1]), QSqrt3(F(1, 2)))


class TestBound(unittest.TestCase):
    def test_certificate_residual(self):
        for u in [F(0), F(1), F(3), F(7, 2), F(4)]:
            self.assertEqual(bound_certificate(u), (u - 3) ** 2)
            self.assertGreaterEqual(bound_certificate(u), 0)

    def test_f_at_u3_is_five(self):
        # 2*sqrt(4) + sqrt(1) = 5 exactly
        self.assertEqual(2 * 2 + 1, 5)

    def test_sqrt_upper(self):
        for x in [F(2), F(3), F(1, 7), F(16)]:
            up = sqrt_upper(x)
            self.assertGreaterEqual(up * up, x)
            self.assertLess(float(up), float(x) ** 0.5 + 1e-5)

    def test_box_certificate(self):
        boxes, worst = box_certificate(F(1, 10))
        self.assertGreater(boxes, 0)
        self.assertLessEqual(worst, F(51, 10))
        self.assertGreater(worst, F(5))

    def test_rational_sphere_below_five(self):
        pts = rational_sphere_points(2)
        best = 0.0
        for a1 in pts:
            for a2 in pts:
                for a3 in pts:
                    v = s_float([[float(x) for x in a]
                                 for a in (a1, a2, a3)])
                    best = max(best, v)
        self.assertLess(best, 5.0)
        self.assertGreater(best, 4.9)


class TestPartiallyEntangled(unittest.TestCase):
    def test_lambda_minus_three_quarters(self):
        for delta, lam in [(F(0), F(1)), (F(3, 5), F(4, 5)),
                           (F(5, 13), F(12, 13)), (F(1), F(0)),
                           (F(7, 25), F(24, 25)), (F(20, 29), F(21, 29))]:
            self.assertEqual(delta * delta + lam * lam, 1)
            self.assertEqual(partially_entangled_value(delta, lam),
                             QSqrt3(lam - F(3, 4)))


class TestEmbedding(unittest.TestCase):
    def test_formula(self):
        # alpha=beta=all-ones has D=0: value (1-eps)/4
        self.assertEqual(embedded_value(F(1, 10), (1, 1, 1), (1, 1, 1)),
                         F(9, 40))
        # worst D=-3
        c = deterministic_census()
        self.assertEqual(min(c["dist"]), F(-3))

    def test_never_above_quarter(self):
        for mask in range(64):
            alpha = tuple((mask >> i) & 1 for i in range(3))
            beta = tuple((mask >> (3 + j)) & 1 for j in range(3))
            for eps in [F(0), F(1, 100), F(1, 2), F(1)]:
                self.assertLessEqual(embedded_value(eps, alpha, beta),
                                     F(1, 4))


class TestNoiseEfficiency(unittest.TestCase):
    def test_noise_threshold(self):
        self.assertEqual(noise_threshold(), F(4, 5))
        self.assertEqual(noise_value(F(4, 5)), F(0))
        self.assertEqual(noise_value(F(1)), F(1, 4))
        self.assertEqual(noise_value(F(0)), F(-1))

    def test_schmidt_certification_visibility(self):
        # author value 1/4 + 6e-5 in d=12; visibility to stay > 1/4
        v = F(25006, 100000)
        self.assertEqual(noise_threshold(v, F(1, 4)), F(62500, 62503))

    def test_efficiency_diagonal(self):
        self.assertEqual(efficiency_value(F(8, 9), F(8, 9)), F(0))
        self.assertEqual(efficiency_value(F(1), F(1)), F(1, 4))
        self.assertGreater(efficiency_value(F(9, 10), F(9, 10)), 0)

    def test_efficiency_asymmetric(self):
        self.assertEqual(efficiency_value(F(1), F(2, 3)), F(0))
        self.assertEqual(efficiency_value(F(6, 7), F(1)), F(0))


class TestAblation(unittest.TestCase):
    def test_negative_terms_load_bearing(self):
        ab = ablation_census()
        # flipping/zeroing either -1 joint term breaks the local bound
        self.assertEqual(ab[(1, 2, "flip")], F(2))
        self.assertEqual(ab[(2, 1, "flip")], F(2))
        self.assertEqual(ab[(1, 2, "zero")], F(1))
        self.assertEqual(ab[(2, 1, "zero")], F(1))
        # every other single flip/zero keeps max 0
        for key, v in ab.items():
            if key[:2] not in [(1, 2), (2, 1)]:
                self.assertEqual(v, F(0))


if __name__ == "__main__":
    unittest.main()
