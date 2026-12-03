"""Verify the interval bound for the unit-energy Toeplitz quadrature bias.

Run with standard Python. All calculations for formula (6) are integer or
rational calculations. Each individual cell contribution is rounded upward.
"""

from fractions import Fraction


GRID_SIZE = 400
ROUNDING_SCALE = 10**9


def upper_cell_contribution(lag_index, lower_z_index, upper_z_index):
    """Return formula (6) in units of 1 / ROUNDING_SCALE, rounded upward."""
    depth = GRID_SIZE - lag_index
    lower_z_index = max(0, lower_z_index)
    if upper_z_index < 0 or lower_z_index > depth:
        return 0

    # Bound z / (z + t) by its value at the upper z and lower t endpoints.
    ratio_numerator = upper_z_index
    ratio_denominator = upper_z_index + lag_index
    if ratio_denominator == 0:
        ratio_numerator = ratio_denominator = 1

    # P(lower_z_index / depth) with P(r) = 1 - 197*r^2/120 + 5*r^4/6.
    sine_denominator = 120 * depth**4
    sine_numerator = (
        sine_denominator
        - 197 * lower_z_index**2 * depth**2
        + 100 * lower_z_index**4
    )
    weight_numerator = 25 * depth**2 - 16 * GRID_SIZE**2
    numerator = (
        ROUNDING_SCALE * weight_numerator * sine_numerator**2 * ratio_numerator
    )
    denominator = (
        4 * depth**2 * (depth - 1) * sine_denominator**2 * ratio_denominator
    )
    return (numerator + denominator - 1) // denominator


def main():
    upper_integrals = []
    for physical_index in range(GRID_SIZE):
        upper_integral = 0
        for lag_index in range(GRID_SIZE // 5):
            upper_integral += upper_cell_contribution(
                lag_index, physical_index, physical_index + 1
            )
            upper_integral += upper_cell_contribution(
                lag_index, physical_index - lag_index - 1, physical_index - lag_index + 1
            )
        upper_integrals.append(upper_integral)

    maximum = max(upper_integrals)
    if Fraction(maximum, ROUNDING_SCALE) >= Fraction(11, 32):
        raise ArithmeticError("The integral enclosure must be strictly below 11/32.")

    energy_ratio = Fraction(25, 16) - Fraction(11, 32)
    bias_factor = energy_ratio / 12
    if bias_factor != Fraction(13, 128) or bias_factor * Fraction(157, 50)**2 <= 1:
        raise ArithmeticError("The final bound must have the stated factor and exceed one.")

    print(f"Checked {GRID_SIZE} physical cells and {GRID_SIZE // 5} lag cells with two terms per cell.")
    print(f"Largest upper bound {maximum}/{ROUNDING_SCALE} at physical cell {upper_integrals.index(maximum)}.")
    print(f"(2/pi^2) times the squared even-part norm is at least {energy_ratio}.")
    print(f"The signed quadrature bias is at least ({bias_factor}) * pi^2 > 1.")


if __name__ == "__main__":
    main()
