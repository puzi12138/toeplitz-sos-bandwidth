# Toeplitz SOS bandwidth certificate

The certificate applies at half-bandwidth ratio 127/128. The continuous mixed operator has norm at most 9999/10000 and the pure cross-block operator has norm at most 255/256. The files specify a Plücker transfer and a Schur weight. The proof gives the reduction from the continuous kernels to the finite checks. [English proof](../../../proofs/rational-bracket/depth-transfer.md) · [中文证明](../../../proofs/rational-bracket/depth-transfer.zh-CN.md) · [复核记录](verification.zh-CN.md)

## Reproduction

Run the following in this directory with Python 3.9 or newer and assertions enabled. The mixed check uses the 64-bit Windows .NET Framework C# compiler. It compiles the two supplied C# files in a temporary directory. The profile and weights are read locally.

~~~text
python -B verify_pure.py profile-127-128-coarse.json
python -B verify_triangles.py profile-127-128-coarse.json weights-127-128.json
python -B verify_triangles.py profile-127-128-coarse.json weights-127-128.json --normalized
python -B verify_dilation.py weights-127-128.json
~~~

The first check accepts all 29 gap intervals at level 255/256. The second check, run without a strip restriction, ends with the following line.

~~~text
Through strip 254, triangles 129032, minimum 10420266960/629145600
~~~

The minimum is an outward lower bound for the degree-six Bernstein coefficients of the raw mixed row residual with the supplied integer weights. The same run checks strict positivity of the interpolated weight on the entire physical triangle. The normalized version additionally computes the exact coefficients of the metric and checks all 3,612,896 coefficient ratios. Its certified normalized slack is 2968061191/160186779234560. Either version checks the full domain. The final script verifies the rational arithmetic of dilation using both the global residual and the coefficientwise bounds.

## Input identity

| File | SHA-256 |
| --- | --- |
| profile-127-128-coarse.json | ad63796571f8a19900a991cdb109cd84ad4796de30e8ca0ea5dde8123e034b66 |
| weights-127-128.json | cd7e51ce5b15e5c08adb61fdb18224e6bd0dd3cd571120454dee1a1c08c257f7 |

The pure-block program uses the integer fields of the profile. The mixed verifier reads the same integer offsets and cutoffs. The two floating-point arrays in the profile are unused. The weight file contains integers, including signed values outside the physical domain. The exact row evaluator uses signed mathematical floors and outward interval arithmetic.
