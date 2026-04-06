# Modular Zeta(3) Acceleration

Computational experiment: a **degree-3 modular pullback** of Apéry-type data produces a holonomic sequence converging to Apéry's constant $\zeta(3)$ at about **$\rho \approx 5.78$ digits per term** (empirically in the implementation) faster than Apéry's classical recurrence and than Wedeniwski's WZ benchmark ($\rho \approx 5.04$), but well below the strongest modular accelerations in the literature.

**Main point (structural):** the minimal recurrence is **order 6** (dense coefficients, degree 15 in $n$). In our `ore_algebra` factorization run it has **no order-1 right factors**, so the sequence does **not** look like a classical low-order hypergeometric/WZ progression. That is **computational evidence**, not a general classification theorem.

**Secondary check:** `verify_convergence.sage` confirms numerically $\lim_N V'_N/U'_N = \zeta(3)/6$ for the auxiliary pair in the chosen normalization; a proof from the operator alone is open.

**Code paths:** `fast_pullback.sage` uses the explicit $\Phi_3$ polynomial iteration for the Hauptmodul branch in $y=q^3$; `verify_convergence.sage` builds the same modular input via a quotient of $\eta$-products in $q$—two independent implementations of the formal Puiseux/$q$-expansion picture in the draft.

**Discovery tooling:** Algebraic extraction, refactoring, and file organization were assisted by large language models. The useful pattern was iterative *ping-pong*: propose a step, run Sage, read errors or numerics, compress the feedback, and repeat—not a one-shot answer. What matters for reproducibility is the committed Sage scripts and the TeX, not the chat logs.

**Repository:** [https://github.com/carlok/modular-zeta3-acceleration](https://github.com/carlok/modular-zeta3-acceleration)

The short write-up is `draft_2026_03_31.tex`.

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

**1. Check factorization (non-hypergeometric in the Ore sense):**
```bash
mamba run -n sage sage factor_operator.sage
```
*Expected Output: Verification that the recurrence has zero order-1 right factors.*

**2. Numerical convergence / ratio check:**
```bash
mamba run -n sage sage verify_convergence.sage
```
*Expected Output: Numerical confirmation of the $\rho \approx 5.78$ convergence rate (this run can take a long time depending on machine and backend).*

---

## References
- [Draft Paper](draft_2026_03_31.tex): Detailed mathematical derivation.
- [GitHub Issue #155](https://github.com/mkauers/ore_algebra/issues/155): Flint 3.4+ dependency discussion and maintainer feedback.