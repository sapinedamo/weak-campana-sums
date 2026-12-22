"""Final rational comparisons for the signed-sum application of Paper III.

Height, ratio and finite lower bounds from Section 24 of M are inputs.
No floating-point value enters a decision. Run with Python 3.
"""
from fractions import Fraction as Q


def log_lower(x, terms=25):
    """Sum positive terms of 2 atanh((x-1)/(x+1)), for x > 1."""
    assert x > 1
    t = Q(x - 1, x + 1)
    return 2 * sum(t**k / k for k in range(1, 2*terms, 2))


def check():
    height = Q('112.129')
    l2, l3 = log_lower(2), log_lower(3)
    # Split the reciprocal ratios to keep the series arguments small.
    margins = {
        'odd at 101': 101*l3 + 2*l2 + log_lower(Q(250,130)) - height,
        'mixed at 101': 101*(l2 + l3) - height,
        'even at 159': 159*l2 + 3*l2 + log_lower(Q(125,78)) - height,
        'quota floor': Q('.249865') * 68*l2 - Q('11.77713')
    }
    for label, margin in margins.items():
        bound = (margin * 10**9) // 1
        if bound <= 0:
            raise ArithmeticError(label)
        print(f'{label} margin > {bound} / 10^9')


if __name__ == '__main__':
    check()
