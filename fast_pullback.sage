#!/usr/bin/env sage
"""Compute the exact modular pullback of the Apéry DE via degree-3 equation.

The Hauptmodul t(τ) and t(3τ) satisfy a known degree-3 relation Φ₃(x,y) = 0.
Here we solve exactly for x(y) = Σ c_n y^n, substitute into Apéry A(x),
and find the new accelerated recurrence using ore_algebra.

Usage: mamba run -n sage sage fast_pullback.sage
"""
import os
import sys
from pathlib import Path
conda_prefix = os.environ.get("CONDA_PREFIX")
if conda_prefix:
    py_ver = f"python{sys.version_info.major}.{sys.version_info.minor}"
    sp = Path(conda_prefix) / "lib" / py_ver / "site-packages"
    if sp.is_dir():
        sp_str = str(sp)
        if sp_str not in sys.path:
            sys.path.insert(0, sp_str)
from sage.all import QQ, PowerSeriesRing, O

print("=" * 60)
print("Exact Modular Pullback of Apéry DE (Degree 3)")
print("=" * 60)

PREC = 150  # We want 150 terms of b_n

PHI3_TERMS = [
    (-1, 1, 1), (36, 1, 2), (36, 2, 1), (1, 0, 4),
    (-198, 1, 3), (2798, 2, 2), (-198, 3, 1), (1, 4, 0),
    (-36, 1, 4), (7200, 2, 3), (7200, 3, 2), (-36, 4, 1),
    (1, 1, 5), (-33608, 3, 3), (1, 5, 1), (-36, 2, 5),
    (7200, 3, 4), (7200, 4, 3), (-36, 5, 2), (1, 2, 6),
    (-198, 3, 5), (2798, 4, 4), (-198, 5, 3), (1, 6, 2),
    (36, 4, 5), (36, 5, 4), (-1, 5, 5),
]

# 1. Expand x in powers of q, where y = q^3.
# Let x = q + x_2 q^2 + x_3 q^3 + ...
# Φ₃(x, q^3) = 0
# Lowest order dominant terms near 0 are -xy + x^4 = 0 => x^3 = y => x = q.
# For x = q + ... + x_k q^k,
# The variation of Φ₃ with respect to x_k q^k is approximately:
# (dΦ₃/dx)(q, q^3) * x_k q^k = (-q^3 + 4q^3) x_k q^k = 3 x_k q^{k+3}.
# So x_k is uniquely determined by the coefficient of q^{k+3} in Φ₃(x_{<k}, q^3).

T_PREC = 3 * PREC + 5
R = PowerSeriesRing(QQ, 'q', default_prec=T_PREC)
q = R.gen()

print(f"1. Computing Puiseux expansion x(q) to O(q^{T_PREC})...")
x_coeffs = [QQ(0)] * T_PREC
x_coeffs[1] = QQ(1)

# We update x_poly iteratively.
# To compute Φ₃ efficiently, we keep track of x^i
# Actually, since T_PREC is up to ~450, we can just use polynomials and truncate.
x_poly = sum(x_coeffs[m] * q**m for m in range(2))

for k in range(2, T_PREC):
    # Compute Φ₃ truncated to order k + 3 + 1
    # We only need the term of order q^{k+3}
    # y = q^3
    val = R(0)
    for c, i, j in PHI3_TERMS:
        # y^j = q^{3j}
        # x^i at precision k+4
        val += c * (x_poly.O(k+4))**i * q**(3*j)
    
    coeff = val[k+3]
    # To cancel this, we need 3 * x_k = -coeff => x_k = -coeff / 3
    x_k = -coeff / QQ(3)
    x_coeffs[k] = x_k
    x_poly += x_k * q**k
    
    if k <= 10 or k % 50 == 0:
        print(f"   k={k}: x_{k} = {x_k}")

x_series = x_poly + O(q**T_PREC)

print(f"2. Checking if x is a power series in y = q^3...")
non_triple = 0
for k in range(1, 30):
    if k % 3 != 0 and x_coeffs[k] != 0:
        print(f"   x_{k} = {x_coeffs[k]} (k mod 3 = {k%3}) *** NON-ZERO ***")
        non_triple += 1

if non_triple == 0:
    print("   All non-triple coefficients are zero! x is a perfect power series in y.")
else:
    print(f"   {non_triple} early non-triple coefficients are nonzero.")
    print("   x is a Puiseux series. We will extract the y-powers from A(x(q)).")

print(f"3. Composing A(x(q))...")
# Apéry sequence a_n
a = [QQ(1), QQ(5)]
for i in range(1, T_PREC + 10):
    a.append(((2*i+1)*(17*i**2+17*i+5)*a[i] - i**3*a[i-1]) / (i+1)**3)

B_series = R(0)
for n in range(min(T_PREC, len(a))):
    B_series += a[n] * (x_poly.O(T_PREC))**n

print("4. Extracting b_n = [y^n] B(y) (which is [q^{3n}] B(q))...")
b_n = []
for n in range(PREC):
    coeff = B_series[3*n]
    b_n.append(coeff)
    if n < 15:
        print(f"   b_{n} = {coeff}")

print(f"5. Guessing recurrence using ore_algebra...")
try:
    from ore_algebra import OreAlgebra
    from ore_algebra.guessing import guess
    from sage.all import PolynomialRing
    
    Pn = PolynomialRing(QQ, 'n')
    An = OreAlgebra(Pn, 'Sn')
    
    rec = guess(b_n, An)
    print("\n*** IDENTIFIED RECURRENCE FOR ACCELERATED SERIES ***")
    print(rec)
    print(f"Order: {rec.order()}")
    print(f"Degree: {rec.degree()}")
    
    print("\nSaving to modular_degree3_recurrence.txt...")
    with open("modular_degree3_recurrence.txt", "w") as f:
        f.write(str(rec) + "\n")
        f.write(f"Order: {rec.order()}\n")
        
except Exception as e:
    print(f"Error loading/using ore_algebra: {e}")

print("=" * 60)
print("DONE")
print("=" * 60)
