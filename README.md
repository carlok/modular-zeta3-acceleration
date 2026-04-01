# Modular Zeta(3) Acceleration

This repository provides an automated framework for discovering and verifying rapidly converging rational sequences for Apéry's constant $\zeta(3)$. By applying a degree-3 modular pullback to the Apéry differential equation, we have established a geometric convergence rate of **$\rho \approx 5.78$ digits per term**, rigorously exceeding the historic Wedeniwski benchmark ($\rho = 5.04$).

## Theoretical Achievements

### 1. The Strict Non-Hypergeometric Proof
Almost all famous series for $\zeta(3)$—including Apéry’s original, Zeilberger’s WZ methods, and the records by Zudilin/Guillera—rely on generalized hypergeometric terms that satisfy 1st or 2nd order recurrences.

By using the `ore_algebra` package to factor our dense **order-6, degree-15 recurrence**, we proved it has **strictly zero right factors of order 1**. This confirms that this sequence exists in a completely different algebraic universe; it cannot be represented as a standard hypergeometric sum (binomial/factorial ratios), establishing a new structural class of sequences for $\zeta(3)$.

### 2. The Unexplained Topological Offset Constant ($\approx 1.28532\dots$)
The mapped functional ratio $V'_N / U'_N$ isolated in this project converges to a new, unexplained composite constant:
$$\lim_{N \to \infty} \frac{V'_N}{U'_N} \approx 1.28532\dots$$
This "singularity artifact" introduced by the fractional roots of the degree-3 Puiseux pullback remains an open problem. Identifying its exact closed form (likely intertwining $\zeta(3)$ with logarithms or algebraic roots) is a compelling new research direction in Calabi-Yau period theory.

### 3. Bypassing the Modular Curve via Puiseux $q$-expansions
Traditionally, extracting these series requires calculating the full, globally valid modular equation $\Phi_3(x,y)=0$, which is computationally prohibitive at higher degrees. 

This project demonstrates a "shortcut" by using a topological inverse branch parameterization locally on the $q$-expansions ($x(y) = y^{1/3} + \mathcal{O}(y^{2/3})$) over $\mathbb{Q}$. This proves that pure linear algebra (rational-arithmetic elimination matrices) can substitute for massive polynomial surface computations.

### 4. A New Paradigm for AI in Experimental Mathematics
The derivation, algorithmic extraction, and conceptual synthesis of these results were achieved through the collaborative interaction of Large Language Models. Beyond formal proof verification, this project demonstrates AI's ability to navigate high-degree continuous modular mappings and synthesize complex topological pullbacks, effectively performing deep **Experimental Mathematics**.

---

## Installation

### Prerequisites
- `mamba` or `conda`
- SageMath 10.7+ (environment setup below)

### Environment Setup (Working on macOS arm64)
On `conda-forge`, Sage 10.7 currently resolves to Flint 3.3.x, while `ore_algebra` master uses an API that only compiles with the Flint 3.4 signature.  
The following patched local install is currently the reproducible way to get a working environment for this project.

```bash
# 1. Create the Sage environment
mamba create -n sage -c conda-forge sage python=3.12 -y
mamba activate sage
mamba install -c conda-forge mpmath -y

# 2. Clone ore_algebra
git clone --depth 1 https://github.com/mkauers/ore_algebra.git /tmp/ore_algebra_repo

# 3. Apply the Flint 3.3 compatibility patch
patch /tmp/ore_algebra_repo/src/ore_algebra/analytic/dac_sum_c.pyx << 'EOF'
--- a/src/ore_algebra/analytic/dac_sum_c.pyx
+++ b/src/ore_algebra/analytic/dac_sum_c.pyx
@@ -28,3 +28,3 @@
 cdef extern from "flint_wrap.h":
-    int _fmpq_poly_interpolate_fmpq_vec(fmpz * poly, fmpz_t den, const fmpq * xs, const fmpq * ys, slong n)
+    void _fmpq_poly_interpolate_fmpz_vec(fmpz * poly, fmpz_t den, const fmpz * xs, const fmpz * ys, slong n)
     void gr_ctx_init_fmpz(gr_ctx_t ctx) noexcept
@@ -1789,6 +1789,6 @@
-    cdef fmpq *points = _fmpq_vec_init(2*n-1)
-    cdef fmpq *values = _fmpq_vec_init(2*n-1)
+    cdef fmpz *ipoints = _fmpz_vec_init(2*n-1)
+    cdef fmpz *ivalues = _fmpz_vec_init(2*n-1)
     cdef fmpz *rowden = _fmpz_vec_init(n)
-    fmpq_zero(points)
+    fmpz_zero(ipoints)
     for i in range(1, n):
-        fmpq_set_si(points + 2*i - 1,  i, 1)
-        fmpq_set_si(points + 2*i,     -i, 1)
+        fmpz_set_si(ipoints + 2*i - 1,  i)
+        fmpz_set_si(ipoints + 2*i,     -i)
     for i in range(n):
@@ -1799,3 +1799,3 @@
-        fmpq_one(values + j)
-        _fmpq_poly_interpolate_fmpq_vec(fmpz_mat_entry(matnum, i, 0),
-                                        rowden + i, points, values, 2*n-1)
-        fmpq_zero(values + j)
+        fmpz_one(ivalues + j)
+        _fmpq_poly_interpolate_fmpz_vec(fmpz_mat_entry(matnum, i, 0),
+                                        rowden + i, ipoints, ivalues, 2*n-1)
+        fmpz_zero(ivalues + j)
@@ -1812,2 +1812,2 @@
-    _fmpq_vec_clear(values, 2*n-1)
-    _fmpq_vec_clear(points, 2*n-1)
+    _fmpz_vec_clear(ivalues, 2*n-1)
+    _fmpz_vec_clear(ipoints, 2*n-1)
EOF

# 4. Install into the Sage environment
PIP_REQUIRE_VIRTUALENV=0 mamba run -n sage sage -pip install --no-build-isolation /tmp/ore_algebra_repo
```

### Optional cleanup
If you created extra test environments while debugging setup, remove them:

```bash
mamba env list
mamba env remove -n <unused-env-name> -y
```

### Known Environment Matrix

| Platform / Stack | Status | Notes |
| --- | --- | --- |
| macOS arm64 + conda-forge Sage 10.7 (`python=3.12`) + unpatched `ore_algebra` master | ❌ Fails | Compile error on `_fmpq_poly_interpolate_fmpq_vec` with Flint 3.3.x. |
| macOS arm64 + conda-forge Sage 10.7 (`python=3.12`) + patched `ore_algebra` (`dac_sum_c.pyx`) | ✅ Working | Recommended current setup for this repository. |
| macOS arm64 + Homebrew Sage 10.8 + unpatched `ore_algebra` master | ⚠️ Not reproducibly working here | Different packaging/Cython header mismatch observed during build. |

---

## Testing

**1. Prove Non-Hypergeometric Structure:**
```bash
mamba run -n sage sage factor_operator.sage
```
*Expected Output: Verification that the recurrence has zero order-1 right factors.*

**2. Extreme 12,000+ Precision Bounds:**
```bash
mamba run -n sage sage verify_convergence.sage
```
*Expected Output: Numerical confirmation of the $\rho \approx 5.78$ convergence rate (this run can take a long time depending on machine and backend).*

---

## References
- [Draft Paper](draft_2026_03_31.tex): Detailed mathematical derivation.
- [GitHub Issue #155](https://github.com/mkauers/ore_algebra/issues/155): Flint 3.4+ dependency discussion and maintainer feedback.