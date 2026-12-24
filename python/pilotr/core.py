"""Portable numerical core for pilotr.

Everything here is implemented to be bit-identical with the R package. The
components are a shared L'Ecuyer (1988) combined LCG for uniforms, Wichura's
AS 241 inverse-normal, a Cholesky factorisation written out in full, inverse-CDF
transforms for the response families and a port of R's round(). The routines
avoid NumPy randomness, so the random stream remains aligned across the two
languages.
"""

from __future__ import annotations
import math
import sys

# --- L'Ecuyer (1988) combined LCG -------------------------------------------------
# All products stay below 2**53, so integer arithmetic is exact in IEEE-754 doubles.

_M1 = 2147483563
_M2 = 2147483399
_A1 = 40014
_A2 = 40692


class RNG:
    """Shared cross-language random-number generator.

    The combined linear congruential generator of L'Ecuyer (1988), implemented identically
    in R and Python so that a given seed yields the same stream in both. All intermediate
    products stay below `2**53`, so the arithmetic is exact in IEEE-754 doubles. The
    order of the draws is documented in the specification at
    https://github.com/pablobernabeu/pilotr/blob/main/spec/SPEC.md.

    Parameters
    ----------
    seed : int
        Seed for the generator. Its absolute value is used, truncated to an integer, so a seed
        and its negation give the same stream.

    References
    ----------
    L'Ecuyer, P. (1988). Efficient and portable combined random number generators.
    *Communications of the ACM, 31*(6), 742-751. https://doi.org/10.1145/62959.62969
    """

    __slots__ = ("s1", "s2")

    def __init__(self, seed: int):
        seed = int(abs(seed))
        self.s1 = 1 + (seed % (_M1 - 1))
        self.s2 = 1 + ((_A2 * self.s1) % (_M2 - 1))
        for _ in range(10):  # warm-up
            self.uniform()

    def uniform(self) -> float:
        """Return one draw from the standard uniform distribution on (0, 1)."""
        self.s1 = (_A1 * self.s1) % _M1
        self.s2 = (_A2 * self.s2) % _M2
        d = self.s1 - self.s2
        if d < 1:
            d += _M1 - 1
        return d / _M1

    def normal(self) -> float:
        """Return one draw from the standard normal distribution."""
        return as241(self.uniform())

    def normals(self, k: int) -> list[float]:
        """Return a list of `k` standard-normal draws."""
        return [self.normal() for _ in range(k)]


def replicate_seeds(base, n: int) -> list[int]:
    """The seeds pilotr's replicate loops give to their replicates, from a specification's seed.

    The simpler rule, ``base + i``, will not do, because consecutive seeds are not independent
    streams in this generator. Seeding is affine in the seed, setting ``s1`` to
    ``1 + (seed mod 2147483562)`` and ``s2`` from ``s1``, and each component recurrence is linear,
    so the ``k``-th draws of consecutive seeds differ by very nearly the same amount mod 1. For the
    first draw, that step is -0.0091: seeds 1000 to 1005 begin with 0.7027, 0.6937, 0.6846, 0.6755,
    0.6665 and 0.6574. Draws in arithmetic progression mod 1 with step ``d`` correlate
    ``1 - 6|d|(1 - |d|)``, so over 2,000 replicates the first draw of replicate ``i`` correlated
    0.95 with the first draw of ``i + 1``. A longer warm-up changes ``d`` and leaves the progression
    in place: with 50 warm-up draws in place of 10, the step is -0.32 and the correlation -0.30.

    An arithmetic scramble does not fix that, because the seeding rule is affine in the seed:
    adding a Weyl increment and applying a Lehmer step left the first draws correlated at -0.27.
    Any affine rule for the seeds keeps the draws in progression, as Matsumoto et al. (2007)
    describe for the initialisation of other linear generators. Drawing the seeds from the shared
    generator does work, since the combined generator is designed so that its successive outputs
    behave as independent draws. Duplicates are skipped, so no two replicates are handed the same
    seed and silently produce identical data. The skipping is deterministic, so this matches the R
    implementation exactly.

    Parameters
    ----------
    base : int
        The specification's seed.
    n : int
        How many replicate seeds to return.

    Returns
    -------
    list of int
        `n` distinct seeds.

    References
    ----------
    Matsumoto, M., Wada, I., Kuramoto, A., & Ashihara, H. (2007). Common defects in
    initialization of pseudorandom number generators. *ACM Transactions on Modeling and Computer
    Simulation, 17*(4), Article 15. https://doi.org/10.1145/1276927.1276928
    """
    rng = RNG(base)
    out, seen = [], set()
    while len(out) < n:
        s = math.floor(rng.uniform() * (_M1 - 1)) + 1
        if s not in seen:
            seen.add(s)
            out.append(s)
    return out


# --- Wichura (1988) Algorithm AS 241: inverse normal CDF (PPND16) -----------------

def as241(p: float) -> float:
    """Inverse standard-normal CDF (quantile function), Wichura's (1988) Algorithm AS 241.

    The PPND16 routine underlying R's `qnorm`, accurate to full double precision. The tail
    branch, which about 15% of uniform draws reach, calls `log()`. Where Python and R do not share
    a maths library, the two can therefore return different doubles for the same `p`. On Windows,
    14 of 1,000,000 draws differed, by 1 to 3 units in the last place.

    Parameters
    ----------
    p : float
        A probability in the open interval (0, 1).

    Returns
    -------
    float
        The standard-normal quantile for `p`.

    References
    ----------
    Wichura, M. J. (1988). Algorithm AS 241: The percentage points of the normal distribution.
    *Applied Statistics, 37*(3), 477-484. https://doi.org/10.2307/2347330
    """
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        num = (((((((2509.0809287301226727 * r + 33430.575583588128105) * r +
                    67265.770927008700853) * r + 45921.953931549871457) * r +
                  13731.693765509461125) * r + 1971.5909503065514427) * r +
                133.14166789178437745) * r + 3.387132872796366608)
        den = (((((((5226.495278852854561 * r + 28729.085735721942674) * r +
                    39307.89580009271061) * r + 21213.794301586595867) * r +
                  5394.1960214247511077) * r + 687.1870074920579083) * r +
                42.313330701600911252) * r + 1.0)
        return q * num / den
    r = p if q < 0 else 1.0 - p
    r = math.sqrt(-math.log(r))
    if r <= 5.0:
        r -= 1.6
        num = (((((((7.7454501427834140764e-4 * r + 0.0227238449892691845833) * r +
                    0.24178072517745061177) * r + 1.27045825245236838258) * r +
                  3.64784832476320460504) * r + 5.7694972214606914055) * r +
                4.6303378461565452959) * r + 1.42343711074968357734)
        den = (((((((1.05075007164441684324e-9 * r + 5.475938084995344946e-4) * r +
                    0.0151986665636164571966) * r + 0.14810397642748007459) * r +
                  0.68976733498510000455) * r + 1.6763848301838038494) * r +
                2.05319162663775882187) * r + 1.0)
    else:
        r -= 5.0
        num = (((((((2.01033439929228813265e-7 * r + 2.71155556874348757815e-5) * r +
                    0.0012426609473880784386) * r + 0.026532189526576123093) * r +
                  0.29656057182850489123) * r + 1.7848265399172913358) * r +
                5.4637849111641143699) * r + 6.6579046435011037772)
        den = (((((((2.04426310338993978564e-15 * r + 1.4215117583164458887e-7) * r +
                    1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r +
                  0.0148753612908506148525) * r + 0.13692988092273580531) * r +
                0.59983220655588793769) * r + 1.0)
    z = num / den
    return -z if q < 0 else z


# --- Linear algebra (kept hand-rolled so rounding matches the R port exactly) -----

def dot(a, b, m: int) -> float:
    """Inner product of the first `m` elements, as an explicit IEEE-754 double fold.

    Neither language's built-in reduction is a plain double fold, and the two disagree with
    each other: CPython's `sum` has applied Neumaier compensation to float sequences since
    version 3.12, while base R's `sum` accumulates in 80-bit long double on x86 and rounds the
    total to double. Rounding a second time can land R's on another double even for two terms
    (`sum(c(1, 2^-53 + 2^-80))` is 1, where the fold gives the next double up), and CPython's
    compensation can move a sum of three terms or more. Spelling the loop out keeps the
    arithmetic identical, which is what the cross-language guarantee needs.
    """
    s = 0.0
    for k in range(m):
        s += a[k] * b[k]
    return s


def _column_at(cols, i: int) -> str:
    """A random-effect column as a message names it, by its position when it has no known name."""
    if cols is not None and len(cols) > i:
        return "column '%s'" % cols[i]
    return "position %d" % (i + 1)


def _stop_not_pd(label, cols, i: int, reason: str):
    """Report which grouping factor failed, which random-effect column the factorisation
    reached, and why, in `reason`. The offending column is more actionable than the
    smallest eigenvalue of the whole matrix, because it points at the correlations the user has
    to change, and it costs no extra numerics, so the R and Python ports report it identically.
    """
    involved = ("" if cols is None else " Check the correlations among %s."
                % ", ".join("'%s'" % c for c in cols[:i + 1]))
    raise ValueError(
        "the random-effect covariance for '%s' is not positive definite: the Cholesky "
        "factorisation failed at %s (%s).%s No random-effect distribution has the requested "
        "standard deviations and correlations."
        % (label if label is not None else "unknown group", _column_at(cols, i), reason, involved))


def cholesky(cov: list[list[float]], label=None, cols=None) -> list[list[float]]:
    """Lower Cholesky factor L with L Lᵀ = cov (Cholesky-Banachiewicz).

    A negative pivot means the covariance implied by the specified standard deviations and
    correlations is not positive definite, so no random-effect distribution has those moments.
    Clamping the pivot at zero and carrying on would not fail, but it would not honour the
    specification either: the factor returned would generate random effects whose standard
    deviations are several times the requested ones. A correlation set that leaves a negative
    pivot has to be an error, because the alternative is plausible-looking data from a process
    the user never described.

    A pivot of exactly zero is left alone. It is a useful case, and no kind of failure: it is
    what a slope with a standard deviation of zero produces, which is how a term is held fixed
    while the rest of the structure is kept intact. The tolerance absorbs the rounding of an
    exactly-singular matrix, so a term that is negative only numerically, with no true
    negativity behind it, is clamped at zero.

    A column whose pivot is zero has no variance beyond that of the columns before it, so nothing
    may remain of its covariance with a later column. When something does, the correlations
    contradict one another, as 1, 0.5 and -0.5 do among three terms, and no later pivot shows it.
    Up to 1e-6 of the two standard deviations' product is taken for rounding.
    """
    n = len(cov)
    L = [[0.0] * n for _ in range(n)]
    tol = sys.float_info.epsilon * n * max([cov[i][i] for i in range(n)] + [1.0])
    for i in range(n):
        for j in range(i + 1):
            s = dot(L[i], L[j], j)
            if i == j:
                d = cov[i][i] - s
                if d < -tol:
                    _stop_not_pd(label, cols, i, "pivot %g" % d)
                L[i][j] = math.sqrt(max(d, 0.0))
            elif L[j][j] != 0.0:
                L[i][j] = (cov[i][j] - s) / L[j][j]
            else:
                rest = cov[i][j] - s
                if abs(rest) > 1e-6 * math.sqrt(cov[i][i]) * math.sqrt(cov[j][j]):
                    _stop_not_pd(label, cols, i, "a remaining covariance of %g with %s, whose "
                                 "pivot is 0" % (rest, _column_at(cols, j)))
    return L


def matvec(L: list[list[float]], z: list[float]) -> list[float]:
    return [dot(L[i], z, len(z)) for i in range(len(L))]


# --- Response transforms (inverse-CDF / link functions) ---------------------------

def inv_logit(x: float) -> float:
    """Logistic (inverse-logit) link, `1 / (1 + exp(-x))`.

    The two branches keep the exponent negative on either side of zero, so a large `|x|`
    underflows towards 0 or 1 where a single expression would overflow `math.exp`. The R package
    branches at the same value, so both languages evaluate the same expression for a given `x`.

    Parameters
    ----------
    x : float
        A value on the logit scale.

    Returns
    -------
    float
        The corresponding probability, in [0, 1]. It rounds to exactly 1 from an `x` of about
        36.7 and underflows to exactly 0 below about -745.1.
    """
    if x >= 0:
        return 1.0 / (1.0 + math.exp(-x))
    e = math.exp(x)
    return e / (1.0 + e)


# The largest mean the inverse-CDF walk serves. The walk starts from exp(-lam), which is
# subnormal once lam passes -log of the smallest normal double, 1022 * log(2). A subnormal keeps
# fewer significant bits, and from a mean of about 738 the cumulative distribution no longer
# sums to 1. Counts came out biased there (a mean of 744 drew a mean of 733.5), or the walk
# never reached the uniform, until exp(-lam) underflowed to zero near 745. The literal is the
# double nearest 1022 * log(2), and core.R compares against the same one, so both twins refuse
# the same means.
_POISSON_MAX_MEAN = 708.3964185322641


def _stop_poisson_mean(lam: float):
    """Refuse a mean beyond the inverse-CDF walk's accurate range. Both twins raise this text
    byte for byte. Python renders an infinite value as "inf" where R prints "Inf", hence the
    normalisation.
    """
    raise ValueError(
        "the poisson mean exp(eta) = %s is too large for the inverse-CDF sampler: beyond a "
        "mean of about 708.4, exp(-mean) is subnormal and the walk loses accuracy. Lower the "
        "poisson intercept or coefficients until the implied mean is at most 708."
        % ("Inf" if math.isinf(lam) else "%g" % lam))


def poisson_inv(lam: float, u: float) -> int:
    """Inverse-CDF Poisson draw from a uniform u.

    Each term is ``p_k = (p_{k-1} * lam) / k``, multiplied before it is divided, as in the R
    package. spec/SPEC.md fixes that bracketing, because the other one, ``p * (lam / k)``, lands on
    a different double for most terms, and a uniform falling between the two cumulative sums would
    then draw a different count. Within the cap, the cumulative sum reaches
    every uniform the generator draws long before the iteration cap, so the check after the loop
    only keeps an out-of-range ``u`` from being returned as a count.
    """
    if lam > _POISSON_MAX_MEAN:
        _stop_poisson_mean(lam)
    p = math.exp(-lam)
    cum = p
    k = 0
    while u > cum and k < 1_000_000:
        k += 1
        p = p * lam / k
        cum += p
    if u > cum:
        _stop_poisson_mean(lam)
    return k


def ordinal_inv(eta: float, thresholds: list[float], u: float) -> int:
    """Cumulative-logit ordinal draw: P(Y<=k) = invlogit(theta_k - eta). 1-indexed category."""
    for k, th in enumerate(thresholds):
        if u <= inv_logit(th - eta):
            return k + 1
    return len(thresholds) + 1


def gamma_mt(rng, shape: float) -> float:
    """Marsaglia-Tsang Gamma(shape, scale=1) draw from the shared RNG (normals and uniforms in a
    rejection loop). The floating-point operations are identical in R and Python, so the
    decisions to accept or reject also agree, which preserves parity across the two languages.

    The cube is written as two multiplications rather than ``** 3``. Python's ``**`` calls the
    library pow(), whereas R's ``^`` computes a square, and from R 4.6.0 a cube, by repeated
    multiplication. Measured over 200,000 draws in this generator's range, the two disagree on
    a third of inputs, by up to 6 ulp. Two explicit multiplies are exactly rounded in both
    languages, and they also decide the rejection step, so aligning them keeps the
    sequence of acceptances and rejections (and hence the number of draws consumed) identical.

    The boost ``u ** (1 / shape)`` calls the library pow(), as R's ``^`` does, except for an
    exponent of exactly 2. R computes that square as ``u * u``, and on Linux ``u ** 2.0`` differed
    from ``u * u`` for 0.08% of this generator's uniforms, so the boost is computed as ``u * u``
    here too. From R 4.6.0, R also computes a cube or a fourth power by repeated multiplication,
    where earlier versions call pow(). This function calls pow() for those exponents, as R before
    4.6.0 does, so under R 4.6.0 or later, a shape of exactly 1/3 or 1/4 can draw a different
    variate here than in the R package. spec/SPEC.md sets the case out under Scope of the guarantee.
    """
    if shape < 1.0:
        g = gamma_mt(rng, shape + 1.0)
        u = rng.uniform()
        e = 1.0 / shape
        return g * (u * u if e == 2.0 else u ** e)
    d = shape - 1.0 / 3.0
    c = 1.0 / math.sqrt(9.0 * d)
    while True:
        x = rng.normal()
        t = 1.0 + c * x
        v = t * t * t
        if v <= 0.0:
            continue
        if math.log(rng.uniform()) < 0.5 * x * x + d - d * v + d * math.log(v):
            return d * v


# The doubles nearest 1 and 0 inside the open interval, where a beta response of exactly 1 or 0 is
# moved. 1 - 2^-53 is the largest double below 1, and 2^-1074 the smallest positive double, a
# subnormal. Both products are exact, and core.R forms the same two from .Machine.
_BETA_HI = 1.0 - sys.float_info.epsilon / 2
_BETA_LO = sys.float_info.min * sys.float_info.epsilon


def _r_g(x) -> str:
    """`x` as R's ``sprintf("%g")`` writes it. The digits agree, but R spells a value that is not
    finite as Inf, -Inf or NaN, where Python writes inf, -inf or nan."""
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return "%g" % x


# Both twins raise these three texts byte for byte.
def _stop_lognormal_overflow(family: str, eta: float):
    raise ValueError(
        "the %s response exp(eta + sigma * z) overflows at a linear predictor of %s, so no "
        "response can be drawn. Lower the intercept or the coefficients." % (family, _r_g(eta)))


def _stop_beta_shape(eta: float, phi: float):
    raise ValueError(
        "the beta mean invlogit(eta) at a linear predictor of %s and precision phi = %s leaves a "
        "shape parameter of zero, so no proportion can be drawn. Keep eta between about -745 and "
        "36.7 and phi large enough that mu * phi and (1 - mu) * phi stay positive."
        % (_r_g(eta), _r_g(phi)))


def _stop_beta_underflow(eta: float, phi: float):
    raise ValueError(
        "both Gamma variates underflowed to zero at a linear predictor of %s and precision "
        "phi = %s, so the proportion is undefined. Raise phi." % (_r_g(eta), _r_g(phi)))


def lognormal_exp(w: float, family: str, eta: float) -> float:
    """``exp(w)`` for the two lognormal families, where ``w = eta + sigma * z``.

    ``exp()`` overflows beyond about 709.78, where ``math.exp`` raises a bare OverflowError and R's
    ``exp()`` returns Inf. Both packages refuse the value instead, with the same message. The test
    is on the value, as in R, so an infinite eta, for which ``math.exp`` returns inf without
    raising, is refused too. The refusal names eta, since ``exp(eta)``
    itself can be finite in a row whose normal draw carries ``w`` past the limit.
    """
    try:
        y = math.exp(w)
    except OverflowError:
        y = math.inf
    if not math.isfinite(y):
        _stop_lognormal_overflow(family, eta)
    return y


def beta_response(rng, eta: float, phi: float) -> float:
    """A beta response for linear predictor `eta` and precision `phi`, strictly inside (0, 1).

    The draw is ``x / (x + y)``, where `x` and `y` are Gamma variates with shapes ``mu * phi``
    and ``(1 - mu) * phi``, drawn in that order, and ``mu = inv_logit(eta)``.

    A shape of zero leaves no distribution to draw from. ``inv_logit(eta)`` rounds to 1 from an eta
    of about 36.74 and underflows to 0 below about -745.1, and a tiny `phi` can take either product
    to zero by itself. `gamma_mt` would then divide by zero. When both shapes are tiny, both
    variates can also underflow to zero and leave 0 / 0. Both cases are refused before the division,
    with the R package's message.

    Otherwise, the ratio rounds to exactly 1 whenever `y` is below about 2^-54 of `x`, as happens
    at realistic means near a ceiling, and it is exactly 0 when `x` underflows. brms's ``Beta()``
    refuses both values, since they lie outside the family's support. Each becomes the nearest
    double inside the interval, 1 - 2^-53 or 2^-1074. Where both variates were representable, a
    ratio that rounded to 1 lay between 1 - 2^-53 and 1, so no double inside the interval is
    nearer the draw. The move is a comparison and draws nothing, so the stream is unchanged.
    """
    mu = inv_logit(eta)
    a, b = mu * phi, (1.0 - mu) * phi
    if a == 0.0 or b == 0.0:
        _stop_beta_shape(eta, phi)
    x = gamma_mt(rng, a)
    y = gamma_mt(rng, b)
    if x + y == 0.0:
        _stop_beta_underflow(eta, phi)
    p = x / (x + y)
    if p == 1.0:
        return _BETA_HI
    if p == 0.0:
        return _BETA_LO
    return p


# --- Rounding a response: R's round(), src/nmath/fround.c -------------------------
# log10(2) as Rmath.h writes it, the decimal digits a double always carries (float.h's DBL_DIG)
# and the largest power of ten a double holds (DBL_MAX_10_EXP).

_M_LOG10_2 = 0.301029995663981195213738894724493027
_DBL_DIG = 15
_MAX10E = 308


def _pow_di(x: float, n: int) -> float:
    """`x` to the integer power `n` by binary powering, as R's R_pow_di() computes it.

    10^n is exact up to n = 22 however it is computed. From n = 25, repeated multiplication can
    land on a different double, so the multiplications have to follow R's order.
    """
    xn = 1.0
    if n != 0:
        negative = n < 0
        if negative:
            n = -n
        while True:
            if n & 1:
                xn *= x
            n >>= 1
            if not n:
                break
            x *= x
        if negative:
            xn = 1.0 / xn
    return xn


def fround(x: float, digits) -> float:
    """Round `x` to `digits` decimal places exactly as R's ``round(x, digits)`` does.

    A port of R's ``fround()`` (src/nmath/fround.c), whose algorithm dates from R 4.0.0. It
    returns whichever of ``floor(x * 10^d) / 10^d`` and ``ceil(x * 10^d) / 10^d`` lies nearer to
    `x` when the distances are computed in double precision, with ``d = digits``. A tie goes to
    the candidate whose last digit is even. CPython's ``round()`` rounds the exact binary value
    of `x` instead, so near a decimal tie the two can take different candidates. For instance,
    ``round(1.05, 1)`` is 1 in R and 1.1 in CPython. See 'Rounding' in spec/SPEC.md.

    Parameters
    ----------
    x : float
        The value to round.
    digits : int or float
        Decimal places. A value that is not whole counts as ``floor(digits + 0.5)``, as in R.

    Returns
    -------
    float
        The value R's ``round()`` returns, to the bit.
    """
    if math.isnan(x) or math.isnan(digits):
        return x + digits
    if math.isinf(x) or digits > _MAX10E + _DBL_DIG or x == 0.0:
        return x
    if digits < -_MAX10E:
        return 0.0
    if digits == 0:
        # C's nearbyint(): the nearest whole number, a tie going to the even one. CPython's
        # round() computes exactly that with 0 digits, and keeps the sign of a zero result.
        return round(x, 0)
    dig = math.floor(digits + 0.5)
    sign = 1.0
    if x < 0.0:
        sign, x = -1.0, -x
    # The first term approximates log10(x) from the binary exponent alone. frexp() gives
    # x = m * 2^e with m in [0.5, 1), so e - 1 is C's logb(x). A rounding position beyond the 15
    # significant digits a double always carries leaves x as it is.
    if _M_LOG10_2 * (0.5 + (math.frexp(x)[1] - 1)) + dig > _DBL_DIG:
        return sign * x
    if dig <= _MAX10E:
        pow10 = _pow_di(10.0, dig)
        x10 = x * pow10
        i10 = float(math.floor(x10))
        xd = i10 / pow10
        xu = float(math.ceil(x10)) / pow10
    else:
        # 10^dig would overflow, so R applies 10^308 and then the rest, in that order.
        p10 = _pow_di(10.0, dig - _MAX10E)
        pow10 = _pow_di(10.0, _MAX10E)
        x10 = (x * pow10) * p10
        i10 = float(math.floor(x10))
        xd = i10 / pow10 / p10
        xu = float(math.ceil(x10)) / pow10 / p10
    du, dd = xu - x, x - xd
    return sign * (xu if du < dd or (math.fmod(i10, 2.0) == 1.0 and du == dd) else xd)


def beta_round(y: float, digits) -> float:
    """A beta response rounded by `fround`, with a result of exactly 0 or 1 moved inside (0, 1).

    Rounding sends every value below half a unit in the last place kept to 0. That happened to
    17% of the rows of one realistic low-mean design, and brms's ``Beta()`` refuses such data. The
    bounds are the nearest values inside the interval at that many decimals, ``lo = 1 / 10^d``
    and ``hi = 1 - lo``: `fround` itself returns `lo` up to 22 places and `hi` up to 15.
    ``10^d`` is built by multiplication, exact up to 22 places and free of either language's
    ``pow()``. Beyond 22 places, `lo` falls back to 2^-1074, and from 17 places, where ``1 - lo``
    rounds to 1, `hi` falls back to 1 - 2^-53, the bounds of an unrounded response. See
    'Rounding' in spec/SPEC.md.

    Parameters
    ----------
    y : float
        A beta response, inside (0, 1).
    digits : int or float
        Decimal places, read as `fround` reads them.

    Returns
    -------
    float
        The rounded response, strictly inside (0, 1).
    """
    y = fround(y, digits)
    if 0.0 < y < 1.0:
        return y
    dig = math.floor(digits + 0.5)  # the number of places fround() itself uses
    lo = _BETA_LO
    if 1 <= dig <= 22:
        p10 = 1.0
        for _ in range(dig):
            p10 *= 10.0
        lo = 1.0 / p10
    if y <= 0.0:
        return lo
    hi = 1.0 - lo
    return hi if hi < 1.0 else _BETA_HI
