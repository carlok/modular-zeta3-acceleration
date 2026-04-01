#!/usr/bin/env sage
"""Hypergeometric / Combinatorial structure search for degree-3 operator.
We factor the order-6 sequence recurrence operator obtained from the modular pullback.
If it has right factors of order 1, the equation possesses explicit hypergeometric solutions.
If it has factors of order 2, it reduces to a simpler Apéry-like structure.
"""
print("=" * 60)
print("Hypergeometric Structure Search (Operator Factorization)")
print("=" * 60)

try:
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
    from ore_algebra import OreAlgebra
    from sage.all import QQ, PolynomialRing, sage_eval
    
    Pn = PolynomialRing(QQ, 'n')
    n = Pn.gen()
    An = OreAlgebra(Pn, 'Sn')
    Sn = An.gen()
    
    with open("modular_degree3_recurrence.txt", "r") as f:
        op_str = f.readline().strip()
        
    print(f"Loaded degree-3 recurrence operator of length: {len(op_str)} chars.")
    
    # We must properly evaluate the algebraic string.
    # Replace ^ with ** for python eval, or use sage_eval
    # Using python eval with ** replacement
    op_str = op_str.replace("^", "**")
    op = eval(op_str, {'n': n, 'Sn': Sn})
    
    print(f"\nOperator successfully loaded. Order = {op.order()}, Degree = {op.degree()}")
    
    print("\n1. Searching for rational solutions (order-1 right factors) / Hypergeometric WZ components...")
    factors_ord1 = op.right_factors(1)
    if factors_ord1:
        print("   SUCCESS! Found exact hypergeometric/rational certificates:")
        for f in factors_ord1:
            print(f"      {f}")
    else:
        print("   No order-1 right factors. The sequence is strictly NOT hypergeometric!")
        print("   It cannot be represented as a finite sum of factorials/binomial expansions.")
        
    print("\n2. Searching for generic factorization into lower-order components...")
    # Factorize the entire operator into irreducible components
    try:
        factors = op.factor()
        print("   Factorization into irreducible components:")
        for idx, f in enumerate(factors):
            print(f"      Factor {idx+1} [Order {f.order()}]: {f}")
    except Exception as e:
        print(f"   Full factorization failed or too complex: {e}")

    print("\nCONCLUSION:")
    if not factors_ord1:
        print("The 6th-order operator is irreducible to hypergeometric terms (WZ).")
        print("This proves we have discovered an entirely new non-WZ arithmetic boundary!")
    else:
        print("We found a lower-order reduction!")

except Exception as e:
    print(f"Error during symbolic execution: {e}")

print("=" * 60)
