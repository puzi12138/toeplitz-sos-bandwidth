"""Check the finite arithmetic in the translated Hankel corner certificate.

Only the binary exponents of the exceptionally small gaps are represented.
The finite seed and translation proofs supply the Gram, harmonic-measure and
operator estimates. No large finite dual is needed for these integer tests.
"""

from fractions import Fraction


# The first angular Taylor block from the previously published certificate.
WEIGHTS = (
    1024, 608, 411, 301, 231, 184, 151, 126, 108, 93, 81, 71, 63,
    57, 51, 46, 42, 38, 35, 32, 30, 28, 26, 24, 22, 21, 20, 18,
    17, 16, 15, 15, 14, 13, 12, 12, 11, 11, 10, 10, 9, 9, 8,
    8, 8, 7, 7, 7, 7, 6, 6, 6,
)


def verify():
    omega = 1 << 304
    modes = 1 << 644
    log_inverse_gap = 1 << 321
    assert (64 * omega) << 10 == 1 << 320
    assert modes * Fraction(1, 1 << 320) == 1 << 324
    assert 512 * 2 ** 9 < 2 ** 20
    # Quarter-disk lower barrier. The inputs used in the proof satisfy
    # y <= 17 Omega / 16, arctan'(u) >= 16/17 and 2/pi > 3/5.
    assert Fraction(3, 5) * Fraction(16, 17) ** 2 - Fraction(1, 32) > Fraction(1, 2)
    assert Fraction(1, 2) * (Fraction(1, 64) - Fraction(1, 1024)) > Fraction(1, 144)
    assert 20 - Fraction(log_inverse_gap, 2 * 144 * omega) < -304
    # The independent half-disk estimate for each pure Gram factor is
    # 2^12 (2^-6 / Omega)^(3/8). Two factors occur in the residual.
    residual_exponent = 24 - Fraction(3, 4) * (6 + 304)
    assert residual_exponent == -Fraction(417, 2)
    assert 3 * Fraction(3, 2) ** 4 + 28 * Fraction(3, 2) ** 3 < 128
    assert 7 - log_inverse_gap < -213 and 1 - 4 * 304 < -213
    # 2^(-1/2) < 3/4 absorbs the two remaining errors of size 2^-213.
    assert Fraction(3, 4) ** 2 > Fraction(1, 2)
    assert Fraction(3, 4) + 2 * Fraction(1, 32) < 1
    diagonal = sum(2 * i * (i + 1) * v * v for i, v in enumerate(WEIGHTS, 1))
    minimum_kernel = sum(sum(WEIGHTS[k:]) ** 2 for k in range(len(WEIGHTS)))
    cauchy_weight = sum(v * 2 ** (2 * i - 1) for i, v in enumerate(WEIGHTS, 1))
    assert len(WEIGHTS) == 52 and sum(WEIGHTS) == 4186
    # Evaluate the signed quadratic form a second way, directly on all entries.
    direct_value = sum(
        first * second * ((2 * i * (i + 1) if i == j else 0) - min(i, j))
        for i, first in enumerate(WEIGHTS, 1)
        for j, second in enumerate(WEIGHTS, 1)
    )
    assert direct_value == diagonal - minimum_kernel == -160853
    assert cauchy_weight == 81341752562942977450748646413024
    assert cauchy_weight ** 2 < 1 << 213
    assert diagonal - minimum_kernel + (1 << (213 - 196)) == -29781
    # Standard, undilated seed for the endpoint placement.
    upper_depth = 12 * modes + 96 + 12 * log_inverse_gap
    assert upper_depth + 1 < 16 * modes
    # With e > 2, the analytic tail estimate reduces to this binary exponent.
    assert 4 + 2 * modes - Fraction(upper_depth, 6) <= -12 - 2 * log_inverse_gap
    assert Fraction(3, 4) - 8 * Fraction(3, 2) * Fraction(2, 64) == Fraction(3, 8)
    assert Fraction(3, 8) / Fraction(9, 4) == Fraction(1, 6)
    placement_exponent = log_inverse_gap // 2 + 2 * 644 + 6
    reported_exponent = (1 << 320) + 1300
    previous_exponent = (1 << 326) + 335
    assert placement_exponent == (1 << 320) + 1294
    assert placement_exponent < reported_exponent < previous_exponent
    # In the rational recurrence the initial excess is > 2d/3. We use d'=d/2.
    log_inverse_half_gap = log_inverse_gap + 1
    rational_upper_depth = 12 * modes + 96 + 12 * log_inverse_half_gap
    assert rational_upper_depth + 1 < 16 * modes
    rational_placement_exponent = (log_inverse_half_gap + 1) // 2 + 2 * 644 + 6
    assert rational_placement_exponent == (1 << 320) + 1295 < reported_exponent
    assert Fraction(1, 2) * Fraction(1, 6) == Fraction(1, 12)

    print("52 Taylor weights: fixed quadratic value -160853. Putative Gram test < -29781.")
    print("m=2^644 and d=2^(-2^321): the finite seed multiplier exceeds 1+d.")
    print("At U=1-2^(-(2^320+1300)), the optimal-dual bound gives gamma(U)>1+d/6.")
    print("The rational recurrence has raw energy >1+2d/3 and gives band excess >=d/12.")


if __name__ == "__main__":
    verify()
