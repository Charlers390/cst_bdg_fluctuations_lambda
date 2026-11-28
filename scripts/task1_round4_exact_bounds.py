from fractions import Fraction


def main():
    c = Fraction(1, 705600)
    overlap_volume = Fraction(1, 1455300)
    endpoint_exposure = Fraction(529, 72765000)
    error_coefficient = 625 * overlap_volume + 800 * endpoint_exposure
    assert error_coefficient == Fraction(9089, 1455300)

    # K_0/C = -800 eps + 270 eps^2 and |K-K_0| <= eps L error_coefficient.
    # The sufficient negative interval is controlled by the minimum over eps in (0, 1].
    threshold_at_eps_one = c * (800 - 270) / error_coefficient
    assert threshold_at_eps_one == Fraction(8745, 72712)
    assert threshold_at_eps_one > Fraction(3, 25)

    # The exact known first L coefficient is positive on (0, 1].
    # Its factored quadratic decreases on [0, 1], so its minimum is at eps=1.
    k1_at_one = Fraction(43084, 165) - Fraction(4956, 55) + Fraction(826, 165)
    assert k1_at_one == Fraction(29042, 165)
    assert k1_at_one > 0

    print("[exact] integral error coefficient =", error_coefficient)
    print("[bound] K(L, eps) < 0 for every eps in (0, 1] when 0 < L <", threshold_at_eps_one)
    print("[bound] decimal threshold = %.15f" % float(threshold_at_eps_one))
    print("[exact] threshold exceeds 3/25 by", threshold_at_eps_one - Fraction(3, 25))
    print("[exact] K1(1)/C =", k1_at_one)
    print("[bound] uniform threshold is only about 0.22% above 3/25")


if __name__ == "__main__":
    main()