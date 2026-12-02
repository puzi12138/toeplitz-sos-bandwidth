"""Exact fixed-point check of the 128-node Toeplitz corner obstruction."""

J = 0
for r in (1, 6):
    for s in (1, 6):
        C = 4 * r * s
        for j in range(1, 33):
            q_rj = (1 if r == 1 else 10) * j * (33 - j)
            for k in range(1, 33):
                q_sk = (1 if s == 1 else 10) * k * (33 - k)
                A_p = (r + s)**2 + 4 * (j - k)**2
                A_m = (r + s)**2 + 4 * (j + k)**2
                num = 2 * q_rj * q_sk * (A_m - A_p)
                num *= 2 * C * (A_m + A_p) - A_p * A_m
                den = C * A_p**2 * A_m**2
                J += (2**40 * num) // den
assert J == -17882809053693894
assert J + 4096 < -16000 * 2**40
print("128 nodes, 4096 grouped terms, scaled floor sum", J)
