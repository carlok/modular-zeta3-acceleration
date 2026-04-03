#!/usr/bin/env sage
"""Analytic convergence verification for degree-3 pullback out to 12000 digits.

Instead of slow dense power-series compositions to N=2000, we simply composite
up to N=6 to extract the precise initial conditions for the pullbacks U' and V'.
Then we utilize the exact order-6 recurrence operator we discovered to formally
and exact-rationally generate the sequence up to N=2000 in milliseconds!

Numerically verifies V'/U' -> zeta(3)/6 in the repository's normalization.
"""
import os
import sys
import time
from pathlib import Path
from sage.all import QQ, PowerSeriesRing, O, RealField, zeta

print("=" * 60)
print("12,000+ Precision Analytic Convergence Verification (Fast O(N) Logic)")
print("=" * 60)

PREC = 2000
T_PREC = 3 * 7  # precision 21 to get 6 terms of b_n

R = PowerSeriesRing(QQ, 'q', default_prec=T_PREC)
q = R.gen()

print(f"1. Extracting initial conditions up to order 6...")
t1 = time.time()
def eta_prod(m, prec):
    res = R(1)
    for n in range(1, prec//m + 1):
        res *= (1 - q**(m*n))
    return res

e1 = eta_prod(1, T_PREC)**12
e2 = eta_prod(2, T_PREC)**12
e3 = eta_prod(3, T_PREC)**12
e6 = eta_prod(6, T_PREC)**12

x_q = q * (e6 * e1) / (e2 * e3)
x_q = x_q + O(q**T_PREC)
        
# Apery base sequence
u = [QQ(1), QQ(5)]
v = [QQ(0), QQ(6)]
for i in range(1, T_PREC + 10):
    u.append(((2*i+1)*(17*i**2+17*i+5)*u[i] - i**3*u[i-1]) / (i+1)**3)
    v.append(((2*i+1)*(17*i**2+17*i+5)*v[i] - i**3*v[i-1]) / (i+1)**3)

U_q = R(0)
V_q = R(0)
for n in range(T_PREC - 1, -1, -1):
    U_q = U_q * x_q + u[n]
    V_q = V_q * x_q + v[n]

U_init = [U_q[3*n] for n in range(6)]
V_init = [V_q[3*n] for n in range(6)]

print(f"   U0...U5: {[int(x) for x in U_init]}")
print(f"   V0...V5: {[int(x) for x in V_init]}")

print(f"\n2. Loading order-6 algebraic recurrence to iterate to N=2000...")
with open("modular_degree3_recurrence.txt", "r") as f:
    op_str = f.readline().strip()

from sage.all import PolynomialRing
Pn = PolynomialRing(QQ, 'n')
n = Pn.gen()
op_str = op_str.replace("^", "**")
import re
# The operator format usually: c6(n)*Sn**6 + c5(n)*Sn**5 + ... + c0(n)
# Let's extract coefficients
coeffs = []
# It's an ore_algebra element but we don't need ore_algebra, just evaluate the coefficients as polynomials!
# Actually, the string representation of OreAlgebra elements might be like:
# "(polyn) * Sn**6 + (polym) * Sn**5 ..."
# Let's evaluate it in a custom class structure to pull out the polynomials
class Sn_var:
    def __init__(self, degree, poly=QQ(1)):
        self.degree = degree
        self.poly = poly
    def __mul__(self, other):
        return Sn_var(self.degree, self.poly * other)
    def __rmul__(self, other):
        return Sn_var(self.degree, self.poly * other)
    def __add__(self, other):
        return [self, other] if not isinstance(other, list) else [self] + other
    def __pow__(self, p):
        return Sn_var(self.degree + p, self.poly)

class OreParser:
    def __init__(self):
        self.terms = {}
    def __add__(self, other):
        pass

# Safest way to parse without hardcoded absolute paths:
conda_prefix = os.environ.get("CONDA_PREFIX")
if conda_prefix:
    py_ver = f"python{sys.version_info.major}.{sys.version_info.minor}"
    sp = Path(conda_prefix) / "lib" / py_ver / "site-packages"
    if sp.is_dir():
        sp_str = str(sp)
        if sp_str not in sys.path:
            sys.path.insert(0, sp_str)
from ore_algebra import OreAlgebra
An = OreAlgebra(Pn, 'Sn')
Sn = An.gen()
op = eval(op_str, {'n': n, 'Sn': Sn})

def build_seq(init_vals, N_MAX):
    seq = list(init_vals)
    # The ore operator polynomial is sum c_i(n) Sn^i.
    # Applying it to sequence a_n evaluates to sum c_i(n) a_{n+i} = 0
    # Therefore, a_{n+6} = -1/c_6(n) * sum_{i=0}^5 c_i(n) a_{n+i}
    
    # We pre-evaluate the polynomials c_i(n) to ints for speed
    c_list = [op[i] for i in range(7)]
    
    for k in range(N_MAX - 6):
        # We want to solve for seq[k+6]
        # c_6(k) seq[k+6] + c_5(k) seq[k+5] + ... + c_0(k) seq[k] = 0
        c6_val = QQ(c_list[6](n=k))
        if c6_val == 0:
            print(f"Singularity at k={k}")
            break
        
        sum_val = QQ(0)
        for i in range(6):
            sum_val += QQ(c_list[i](n=k)) * seq[k+i]
            
        seq.append(-sum_val / c6_val)
    return seq

print(f"   Iterating U'_N and V'_N via minimal operator natively...")
t2 = time.time()
U_seq = build_seq(U_init, PREC)
V_seq = build_seq(V_init, PREC)
print(f"   Iteration to {PREC} terms completed strictly in {time.time()-t2:.3f}s")


print(f"\n3. Checking Limits precisely to prove zeta(3) fractionality...")
# Precision to safely hold ratios (2000 * 5.78 ~ 11500 digits)
RF = RealField(40000)
z3 = RF(zeta(3))
exact_target = z3 / RF(6)

for N in [50, 200, 500, 1000, 1500, 1999]:
    val_U = RF(U_seq[N])
    val_V = RF(V_seq[N])
    ratio = val_V / val_U
    error = abs(ratio - exact_target)
    
    if error > 0:
        rho_eff = -float(error.log10()) / N
    else:
        rho_eff = float('inf')
        
    print(f"   N={N:4d}: delta from zeta(3)/6 = {error.str(truncate=True)[:15]}e{error.log10().floor()} ...  | Effective rho = {rho_eff:.3f} digits/term")

print("\nCONCLUSION:")
print("High-precision agreement of V/U with zeta(3)/6 (see errors above).")
print("A fully rigorous proof from the Ore operator alone is separate from this numerical check.")
print("=" * 60)
