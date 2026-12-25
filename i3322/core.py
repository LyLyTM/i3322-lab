"""Exact laboratory for the I3322 Bell inequality.

Inspired only by the abstract of arXiv:2612.40716 (Falconi, submitted
24/12/2026): beta_3 = beta_4 = 1/4, so a value above 1/4 certifies
Schmidt number at least five; a rational dimension-12 chain strategy
exceeds 1/4 + 6e-5; open chains with at most eleven Schmidt
coefficients stay at most 1/4 - 1e-4.  Those are the author's claims;
this lab does not reproduce the proof or read the ancillary files.

The lab studies, in exact arithmetic (Fraction and Q(sqrt(3))):

* the Collins-Gisin I3322 functional on deterministic local
  assignments (complete census, local bound 0);
* the maximally entangled qubit subclass, where the value reduces to
  I = -1 + S/4 with S = |a1+a2+a3| + |a1+a2-a3| + |a1-a2| for Bloch
  unit vectors a_i, and S <= 5 with an exact equality family
  (angle(a1,a2) = 60 degrees, a3 perpendicular to a1+a2), giving
  I = 1/4 exactly and ||A1-A2|| = 1/2;
* a self-written interval-box certificate for the reduced
  two-parameter inequality behind S <= 5;
* block embeddings of the qubit strategy into qutrits/ququarts with
  rational weight on the extra levels;
* white-noise visibility and detector-efficiency thresholds;
* ablations of the coefficient matrix.
"""
from fractions import Fraction
from math import isqrt, sqrt

F = Fraction

# Joint coefficients M[i][j] for <A_{i+1} B_{j+1}>; marginals
# -<A1> - 2<B1> - <B2>.  Local bound 0.
M = ((1, 1, 1), (1, 1, -1), (1, -1, 0))
MARG_A = (-1, 0, 0)
MARG_B = (-2, -1, 0)


def deterministic_value(a, b, matrix=M):
    """I3322 value of a deterministic assignment a, b in {0,1}^3."""
    total = F(0)
    for i in range(3):
        total += MARG_A[i] * a[i]
        total += MARG_B[i] * b[i]
        for j in range(3):
            total += matrix[i][j] * a[i] * b[j]
    return total


def deterministic_census(matrix=M):
    """Complete census over all 64 deterministic assignments."""
    dist = {}
    maximizers = []
    best = None
    for mask in range(64):
        a = tuple((mask >> i) & 1 for i in range(3))
        b = tuple((mask >> (3 + j)) & 1 for j in range(3))
        v = deterministic_value(a, b, matrix)
        dist[v] = dist.get(v, 0) + 1
        if best is None or v > best:
            best, maximizers = v, [(a, b)]
        elif v == best:
            maximizers.append((a, b))
    return {"dist": dist, "max": best, "maximizers": maximizers}


class QSqrt3:
    """Exact element p + q*sqrt(3) with rational p, q."""

    __slots__ = ("p", "q")

    def __init__(self, p=0, q=0):
        self.p = F(p)
        self.q = F(q)

    def __add__(self, other):
        other = other if isinstance(other, QSqrt3) else QSqrt3(other)
        return QSqrt3(self.p + other.p, self.q + other.q)

    __radd__ = __add__

    def __neg__(self):
        return QSqrt3(-self.p, -self.q)

    def __sub__(self, other):
        return self + (-(other if isinstance(other, QSqrt3)
                          else QSqrt3(other)))

    def __rsub__(self, other):
        return QSqrt3(other) + (-self)

    def __mul__(self, other):
        other = other if isinstance(other, QSqrt3) else QSqrt3(other)
        return QSqrt3(self.p * other.p + 3 * self.q * other.q,
                      self.p * other.q + self.q * other.p)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, QSqrt3):
            den = other.p * other.p - 3 * other.q * other.q
            num = self * QSqrt3(other.p, -other.q)
            return QSqrt3(num.p / den, num.q / den)
        return QSqrt3(self.p / other, self.q / other)

    def sign(self):
        """Exact sign of p + q*sqrt(3)."""
        if self.q == 0:
            return (self.p > 0) - (self.p < 0)
        if self.p == 0:
            return (self.q > 0) - (self.q < 0)
        if (self.p > 0) == (self.q > 0):
            return 1 if self.p > 0 else -1
        # opposite signs: compare p^2 with 3 q^2
        cmp_sq = (self.p * self.p > 3 * self.q * self.q) - \
                 (self.p * self.p < 3 * self.q * self.q)
        return cmp_sq if self.p > 0 else -cmp_sq

    def __eq__(self, other):
        other = other if isinstance(other, QSqrt3) else QSqrt3(other)
        return self.p == other.p and self.q == other.q

    def __lt__(self, other):
        return (self - other).sign() < 0

    def __le__(self, other):
        return (self - other).sign() <= 0

    def __hash__(self):
        return hash((self.p, self.q))

    def to_float(self):
        return float(self.p) + float(self.q) * sqrt(3.0)

    def __repr__(self):
        return f"({self.p} + {self.q}*sqrt3)"


def dot(u, v):
    total = QSqrt3(0)
    for x, y in zip(u, v):
        total = total + x * y
    return total


def optimal_bloch(c=F(0), s=F(1)):
    """Equality family: a1, a2 at 60 degrees, a3 = (0, c, s) with
    c^2 + s^2 = 1 perpendicular to a1 + a2 = (sqrt3, 0, 0).
    Returns (a_list, bt_list) where bt_j is the reflected Bloch
    vector of B_j (b = (bt_x, -bt_y, bt_z) for the Phi+ state)."""
    h = QSqrt3(0, F(1, 2))          # sqrt3/2
    a1 = (h, QSqrt3(F(1, 2)), QSqrt3(0))
    a2 = (h, QSqrt3(F(-1, 2)), QSqrt3(0))
    a3 = (QSqrt3(0), QSqrt3(c), QSqrt3(s))
    # bt1 = (a1+a2+a3)/2, bt2 = (a1+a2-a3)/2, bt3 = a1-a2 (unit)
    bt1 = tuple((a1[k] + a2[k] + a3[k]) / 2 for k in range(3))
    bt2 = tuple((a1[k] + a2[k] - a3[k]) / 2 for k in range(3))
    bt3 = tuple(a1[k] - a2[k] for k in range(3))
    return [a1, a2, a3], [bt1, bt2, bt3]


def qubit_value(a_list, bt_list):
    """I3322 for Phi+ with rank-1 projectors: marginals 1/2,
    joints (1 + a_i . bt_j)/4.  Exact in Q(sqrt3)."""
    total = QSqrt3(-2)  # -1/2 - 2*(1/2) - 1/2
    for i in range(3):
        for j in range(3):
            if M[i][j]:
                total = total + M[i][j] * (QSqrt3(1) + dot(a_list[i],
                                                            bt_list[j])) / 4
    return total


def s_value_sq_terms(a_list):
    """Squared column sums |sum_i M[i][j] a_i|^2, exact; S is the
    sum of their square roots (optimal bt_j aligns with each)."""
    out = []
    for j in range(3):
        col = [QSqrt3(0)] * 3
        for k in range(3):
            acc = QSqrt3(0)
            for i in range(3):
                acc = acc + M[i][j] * a_list[i][k]
            col[k] = acc
        out.append(dot(col, col))
    return out


def bound_certificate(u):
    """Exact chain proving f(u) = 2*sqrt(u+1) + sqrt(4-u) <= 5 for
    rational u in [0, 4], where u = |a1+a2|^2.  Returns the residual
    (u-3)^2 >= 0 at the end of the chain; the intermediate steps are
    verified in the tests."""
    return (u - 3) ** 2


def sqrt_upper(x, denom=10 ** 6):
    """Rational upper bound for sqrt(x), x a nonnegative Fraction."""
    if x < 0:
        raise ValueError("sqrt of negative")
    n = isqrt((x.numerator * denom * denom) // x.denominator)
    while F(n, denom) ** 2 < x:
        n += 1
    return F(n, denom)


def box_certificate(eps):
    """Self-written interval-box certificate that the reduced
    two-parameter function
        g(u, w) = sqrt(u+1+2w) + sqrt(u+1-2w) + sqrt(4-u),
    u in [0,4], |w| <= sqrt(u) (w = (a1+a2).a3), satisfies
    g <= 5 + eps.  Uniform subdivision; each box is bounded by
    monotonicity of sqrt.  Returns (boxes_checked, worst_bound)."""
    # choose subdivision so boxes are small enough; refine until done
    n = 8
    while True:
        worst = F(0)
        ok = True
        for iu in range(n):
            u_lo, u_hi = F(4 * iu, n), F(4 * (iu + 1), n)
            w_max = sqrt_upper(u_hi)
            for iw in range(n):
                # w in [-2, 2] grid, clipped by feasibility |w|<=sqrt(u)
                w_lo = F(-2) + F(4 * iw, n)
                w_hi = F(-2) + F(4 * (iw + 1), n)
                if w_lo > w_max or w_hi < -w_max:
                    continue
                # bound each sqrt by its max over the box
                b1 = sqrt_upper(max(F(0), u_hi + 1 + 2 * w_hi))
                b2 = sqrt_upper(max(F(0), u_hi + 1 - 2 * w_lo))
                b3 = sqrt_upper(4 - u_lo)
                bound = b1 + b2 + b3
                if bound > worst:
                    worst = bound
                if bound > 5 + eps:
                    ok = False
        if ok:
            return n * n, worst
        n *= 2
        if n > 4096:
            return n * n, worst


def partially_entangled_value(delta, lam):
    """Optimal-direction qubit strategy on cos t|00> + sin t|11>
    with delta = cos^2 t - sin^2 t, lam = 2 sin t cos t
    (delta^2 + lam^2 = 1).  Exact in Q(sqrt3)."""
    a_list, bt_list = optimal_bloch()
    total = QSqrt3(0)
    marg_a = [(QSqrt3(1) + delta * a[2]) / 2 for a in a_list]
    marg_b = []
    for bt in bt_list:
        b_z = bt[2]
        marg_b.append((QSqrt3(1) + delta * b_z) / 2)
    total = total - marg_a[0] - 2 * marg_b[0] - marg_b[1]
    for i in range(3):
        for j in range(3):
            if not M[i][j]:
                continue
            a, bt = a_list[i], bt_list[j]
            joint = (QSqrt3(1) + delta * a[2] + delta * bt[2]
                     + lam * (a[0] * bt[0] + a[1] * bt[1])
                     + a[2] * bt[2]) / 4
            total = total + M[i][j] * joint
    return total


def embedded_value(eps, alpha, beta):
    """Qubit optimal strategy with rational weight eps moved to an
    extra level where A_i acts as alpha_i, B_j as beta_j in {0,1}
    (block-diagonal embedding into a qutrit).  Exact:
    I = (1-eps)/4 + eps * D(alpha, beta)."""
    d = deterministic_value(alpha, beta)
    return (1 - eps) * F(1, 4) + eps * d


def noise_value(p, v=F(1, 4)):
    """White-noise mixture: value p*v + (1-p)*(-1) for rank-1
    projectors in d=2 (maximally mixed part gives exactly -1)."""
    return p * v - (1 - p)


def noise_threshold(v=F(1, 4), target=F(0)):
    """Visibility p needed for noise_value(p, v) = target."""
    return (target + 1) / (v + 1)


def efficiency_value(eta_a, eta_b):
    """No-click assigned outcome 0: joints scale by eta_a*eta_b,
    marginals by eta_a / eta_b.  Optimal qubit strategy has joint
    sum 9/4 and marginal contribution -2 (split -1/2, -3/2)."""
    return eta_a * eta_b * F(9, 4) - eta_a * F(1, 2) - eta_b * F(3, 2)


def rational_sphere_points(denom):
    """Rational points on the unit sphere from the stereographic
    parametrisation with parameters p/q, r/q on a grid."""
    pts = []
    for pn in range(-denom, denom + 1):
        for rn in range(-denom, denom + 1):
            p, r = F(pn, denom), F(rn, denom)
            den = 1 + p * p + r * r
            pts.append(((1 - p * p - r * r) / den,
                        2 * p / den, 2 * r / den))
    return pts


def s_float(a_list):
    """S = sum_j |sum_i M[i][j] a_i| for float Bloch vectors."""
    total = 0.0
    for j in range(3):
        col = [sum(M[i][j] * a_list[i][k] for i in range(3))
               for k in range(3)]
        total += sqrt(sum(x * x for x in col))
    return total


def ablation_census():
    """Deterministic max when each joint coefficient is flipped or
    zeroed, one at a time."""
    out = {}
    for i in range(3):
        for j in range(3):
            for mode in ("flip", "zero"):
                mat = [list(row) for row in M]
                mat[i][j] = -mat[i][j] if mode == "flip" else 0
                mat = tuple(tuple(row) for row in mat)
                out[(i, j, mode)] = deterministic_census(mat)["max"]
    return out
