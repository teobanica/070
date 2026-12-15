# Von Neumann algebras of large free spheres

Run the programs from this directory using Python 3.8 or later.
Both use only the standard library, with no external data or random samples.

```sh
python3 small32.py
python3 verify.py
```

## Finite estimates for N >= 32

The paper uses `small32.py` in the proof of Lemma 1.9. The scripts use
q for 1/sqrt(N) and p or rho for the weight R^2. The letter F in the
derivative tests denotes the iteration map of that lemma.
The expected term counts are 7611, 16109 and 25989.

A pairing is encoded by the partner of each position, starting at zero. Each
key (i, u) stands for the normalized pairing u times the i-th power of
q = 1/sqrt(N). The program constructs the order-nine approximation,
checks reversal symmetry and bounds the residual, derivative and
operator norm at Q = 176777/1000000. Only the product of the centered
part with E(a) is cut at total input order ten. The scalar term times
E(a) is included in full.

The program compares integers and fractions. Square roots are rounded
up on the grid of step 10^(-15). Decimal output is for display only.
The six reported bounds are as follows.

| Output | Quantity | Strict upper bound |
| --- | --- | ---: |
| base | Derivative at -d | 0.706 |
| extra | Change in derivative | 0.197 |
| quadratic | Bilinear norm | 2.8 |
| error | Retained residual | 0.000129 |
| tail | Omitted input orders | 0.000235 |
| operator | Operator norm of E(h_* + d) | 0.083 |

The manuscript also gives a hand proof for N >= 48.

## Independent checks

The supplementary program `verify.py` constructs the blocks of -F'(-d)
at N = 32 on the unnormalized noncrossing pairing bases. It treats input
lengths 2, 4, 6, 8 and 10 and positive output lengths up to 14. It computes
the Gram matrices by counting loops. For a block A it tests whether

    t^2 G_in - A^* G_out A

is positive definite by fraction-free elimination over the integers,
after clearing denominators. Bisection brackets the norm of each of the
22 blocks in an interval of width 0.00001. The paper gives the bounds
for arbitrary input lengths.

The program also checks 55 scalar inequalities from Sections 2 and 5 to 8
at N = 32, 48 and 64, as appropriate. These include the two Wick cost
maxima, the harmonic product estimate, bounds on the derivatives and
the final monotonicity estimate. It uses rational arithmetic with outward
square-root bounds. Printed decimals are for inspection only.

Both programs raise an exception on failure. The last line of the
second program should read `All checks passed.`
