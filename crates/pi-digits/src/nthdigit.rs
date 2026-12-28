//! Low-memory n-th decimal digit extraction for π.
//!
//! Implements Xavier Gourdon, "Computation of the n-th decimal digit of π with low
//! memory" (2003), Theorem 1 / Algorithm 1 / Algorithm 2. See `docs/nthdigit.md` for a
//! summary and `docs/findings-bbp-hunt.md` for how we got here (this is unrelated to the
//! PSLQ-based BBP hunt elsewhere in this crate).
//!
//! # The formula
//!
//! Accelerating `π/4 = Σ (-1)^k/(2k+1)` with the Cohen-Villegas-Zagier process and
//! `P(x) = x^M (1-x)^N` gives (Gourdon eq. 7)
//!
//! ```text
//! S = Σ_{k=0}^{(M+1)N-1} (-1)^k 4/(2k+1)  -  Σ_{k=0}^{N-1} (-1)^k 4 s_k / (2^N (2MN+2k+1))
//! s_k = Σ_{j=0}^{k} C(N,j)
//! |S - π| <= π/(2eM)^N
//! ```
//!
//! With `M`, `N` chosen as in [`Params::new`], `frac(10^n π)` is approximated (Gourdon
//! Proposition 1, error < `10^-n0`) by `frac(B - C)`, where every numerator below is an
//! *integer* (that's the whole trick: `N <= n + 2` makes `4*10^n` and
//! `5^(N-2) 10^(n-N+2)` integers, so the sums only need modular arithmetic on
//! machine-word-sized numbers, not big floats):
//!
//! ```text
//! B = Σ_{k=0}^{(M+1)N-1} (-1)^k (4*10^n mod (2k+1)) / (2k+1)
//! C = Σ_{k=0}^{N-1}      (-1)^k (5^(N-2) 10^(n-N+2) s_k mod m_k) / m_k,   m_k = 2MN+2k+1
//! ```
//!
//! # Memory bound
//!
//! Every term of `B` and `C` is computed independently from `n`, `M`, `N` and `k` alone,
//! using only fixed-size (`u64`/`u128`) scratch state: no array is ever sized by `N` or
//! `n`. Algorithm 2 (below) needs `O(log m)` extra `u64`s for the prime factors of `m`
//! that are `<= k`. So per-thread memory is `O(log^2 n)` (Gourdon's theorem 1), and total
//! memory is that times the (small, fixed) thread count — **with the default
//! [`USE_SIEVED_FACTORING`] path**, `c_sum` additionally holds one process-wide list of
//! primes `<= sqrt(2MN)` (`O(pi(sqrt(2MN)))` words, a few KiB through n=10^6, an estimated
//! low single-digit MiB by n=10^9) to replace `O(k)` trial division per `k` with a segmented
//! sieve; see `docs/nthdigit.md` for why (short version: trial division was never actually
//! the dominant cost, so this alone was a small win — Montgomery multiplication in
//! [`s_k_mod_with_primes`] is what the real speedup came from) and for the strict-memory
//! fallback that keeps the bound above exactly.
//!
//! # Fixed-point accumulation and its error budget
//!
//! Each term `(x mod m)/m` is stored as a `u128` fixed-point fraction `f` with
//! `f / 2^128` approximating the true rational value, computed by [`frac_fixed_point`] via
//! exact 128-by-64 long division (`floor(x * 2^128 / m)`, so the representation error is
//! strictly less than one ulp = `2^-128`). Terms are accumulated with `wrapping_add` /
//! `wrapping_sub`: since we only ever want the *fractional part* of `B - C`, arithmetic
//! modulo 1 is exactly arithmetic modulo `2^128` on this fixed-point encoding, so wrapping
//! add/sub is exact (order-independent) arithmetic on `frac(sum) mod 1` — no error is
//! introduced by accumulation itself, only by the one `floor` per term.
//!
//! Total representation error after summing `(M+1)N + N` terms is therefore
//! `< ((M+1)N + N) * 2^-128`, astronomically below `2^-128` relative to any error bound
//! `10^-n0` we ever ask for in practice (`(M+1)N` stays well under `2^64` for any n this
//! implementation is remotely capable of running in a human lifetime). The error that
//! actually matters is Gourdon's own truncation bound `π/(2eM)^N < 10^-(n+n0)`, which is
//! what `n0` is chosen to satisfy.
//!
//! # Digit-boundary safety
//!
//! [`digits`] never returns a digit it can't certify: it computes `frac_10n_pi` with a
//! guard band of extra digits (`n0 = count + guard`), and re-extracts the requested
//! `count` digits from `x`, `x + err` and `x - err` (`err` = the `10^-n0` error bound
//! converted to fixed-point units). If those three don't agree digit-for-digit, the true
//! value is too close to a rounding boundary (e.g. a run of `9`s or `0`s) for this guard to
//! resolve, so the guard is doubled and the whole computation retried.

// `rug` is only a non-dev dependency under `gmp` (see bignum.rs's module docs); under `pure`
// it's still a dev-dependency (tests cross-check against it), so these imports stay available
// for `#[cfg(test)]` code even when `gmp` is off. `Float`/`Constant` are only used by the
// `gmp`-only MPFR fallback below, so they're gated tighter than `Integer`/`Pow` (used by tests
// under both backends), to avoid an unused-import warning under `pure`.
#[cfg(feature = "gmp")]
use rug::{Float, float::Constant};
#[cfg(any(feature = "gmp", test))]
use rug::{Integer, ops::Pow};

use crate::par::{maybe_into_par_iter, maybe_join, maybe_reduce};
#[cfg(feature = "parallel")]
use rayon::iter::ParallelIterator as _;

// ---------------------------------------------------------------------------------
// Parameters (Gourdon Algorithm 1, step 1 / eq. 8)
// ---------------------------------------------------------------------------------

/// `M` and `N` for one Algorithm 1 run: extracting digits certified to `10^-n0` at decimal
/// position `n` (i.e. computing `frac(10^n π)`).
#[derive(Debug, Clone, Copy)]
pub struct Params {
    /// Degree parameter `M` of `P(x) = x^M (1-x)^N`. Always even, `>= 4`.
    pub m: u64,
    /// Degree parameter `N`. Always even. Gourdon requires `N <= n + 2`, checked here.
    pub big_n: u64,
}

impl Params {
    /// Computes `M`, `N` per Gourdon eq. (8). Panics if `N > n + 2` (Gourdon: this holds
    /// once `n >= 4*n0` or so; too-small `n` for the requested `n0` should use the direct
    /// exact fallback instead ([`crate::pi_ref::digits`], via [`digits`]).
    pub fn new(n: u64, n0: u32) -> Self {
        assert!(n >= 1, "n must be >= 1");
        let nf = n as f64;
        let ln_n = nf.ln();
        let raw_m = (nf / ln_n.powi(3)).ceil().max(1.0) as u64;
        let mut m = 2 * raw_m;
        if m < 4 {
            m = 4;
        }

        let log_2em = (2.0 * std::f64::consts::E * m as f64).ln();
        let raw_n = (((n + n0 as u64 + 1) as f64) * 10f64.ln() / log_2em).ceil();
        let mut big_n = raw_n as u64;
        if !big_n.is_multiple_of(2) {
            big_n += 1;
        }
        if big_n < 2 {
            big_n = 2;
        }

        assert!(
            big_n <= n + 2,
            "N={big_n} exceeds n+2={} for n={n}, n0={n0}: n is too small for the requested \
             precision (Gourdon requires roughly n >= 4*n0); use the exact fallback instead",
            n + 2
        );

        Params { m, big_n }
    }

    /// `log10` of Gourdon's bound `π/(2eM)^N` on `|S - π|` (always negative).
    pub fn error_bound_log10(&self) -> f64 {
        let log_2em = (2.0 * std::f64::consts::E * self.m as f64).ln();
        (std::f64::consts::PI.ln() - self.big_n as f64 * log_2em) / 10f64.ln()
    }
}

// ---------------------------------------------------------------------------------
// Modular arithmetic on u64
// ---------------------------------------------------------------------------------

/// `a * b mod m`, exact, via a `u128` intermediate.
#[inline]
pub fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

/// `base^exp mod m`, by binary exponentiation.
pub fn powmod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut result = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            result = mulmod(result, base, m);
        }
        base = mulmod(base, base, m);
        exp >>= 1;
    }
    result
}

/// `a * b mod m`, for `a <= 4` and `m < 2^62` (every real modulus in this module, per
/// [`Montgomery::new`]'s documented bound). [`mulmod`]'s `u128` intermediate exists to hold a
/// product of two values that can both be up to `m - 1`; when one side is this small, `a * b`
/// fits in a `u64` outright (`<= 4 * (2^62 - 1) < 2^64`), so the whole thing is plain `u64`
/// arithmetic — one hardware `div` for the final `% m`, not `__umodti3`.
#[inline]
fn mulmod_small(a: u64, b: u64, m: u64) -> u64 {
    debug_assert!(a <= 4, "only meant for the tiny-multiplier case");
    a.wrapping_mul(b) % m
}

/// `2^64 mod m`, for any `m >= 1`. The direct computation (`(1u128 << 64) % m as u128`) is a
/// `u128 % u128`, which compiles to the software `__umodti3` routine regardless of `m`'s actual
/// size (x86-64 has no hardware instruction for a full 128÷128 divide). Since the dividend here
/// is the fixed constant `2^64 = u64::MAX + 1`, this avoids that entirely: `u64::MAX % m` is a
/// plain `u64 % u64` (one hardware `div`), and `2^64 mod m` is just that plus one, wrapped back
/// into `[0, m)` for the case for `u64::MAX % m == m - 1`.
#[inline]
fn two_pow_64_mod(m: u64) -> u64 {
    (u64::MAX % m).wrapping_add(1) % m
}

/// Montgomery multiplication context for a fixed *odd* modulus `m`. Every modulus in this
/// module is odd (`m_k = 2MN + 2k + 1` and `2k + 1` in `b_sum` are both of the form `2x+1`),
/// so this applies everywhere `mulmod`'s repeated `u128` divisions show up as the hot loop's
/// bottleneck — see [`s_k_mod_with_primes`], by far the dominant cost (profiling: the
/// binomial loop is ~25x the cost of factoring itself, sieved or not — see
/// `docs/nthdigit.md`). Montgomery reduction ([`Self::redc`]) replaces each `u128` division
/// with a handful of multiplications and a shift, at the cost of keeping values in
/// "Montgomery form" (`x*2^64 mod m`) for the duration, converting in/out at the boundary.
#[derive(Clone, Copy)]
struct Montgomery {
    m: u64,
    /// `-m^-1 mod 2^64`.
    m_inv_neg: u64,
    /// `2^64 mod m`: the Montgomery form of `1`.
    r_mod_m: u64,
    /// `(2^64)^2 mod m`: multiplying a plain residue by this (then reducing) converts it to
    /// Montgomery form.
    r2_mod_m: u64,
}

impl Montgomery {
    /// `m` must be odd (so it's invertible mod `2^64`) — checked with a `debug_assert`, not
    /// enforced at runtime, since every caller in this module already guarantees it structurally.
    fn new(m: u64) -> Self {
        debug_assert!(
            !m.is_multiple_of(2),
            "Montgomery reduction needs an odd modulus"
        );
        // `redc`'s intermediate `t + mprime*m` can overflow `u128` once `m` gets within a
        // small constant factor of `2^64` (worst case around `m ≈ 1.24 * 2^63`); every real
        // `m` in this module (`2*M*N + 2k + 1`, `2k + 1`) stays many orders of magnitude
        // below this for any `n` the crate could plausibly run, so this is a documented
        // assumption, not a limitation that bites in practice.
        debug_assert!(
            m < (1u64 << 62),
            "Montgomery reduction here assumes m < 2^62"
        );
        let inv = inverse_mod_2_64(m);
        let m_inv_neg = inv.wrapping_neg();
        let r_mod_m = two_pow_64_mod(m);
        let r2_mod_m = mulmod(r_mod_m, r_mod_m, m);
        Montgomery {
            m,
            m_inv_neg,
            r_mod_m,
            r2_mod_m,
        }
    }

    /// `t * 2^-64 mod m`, for `t < m * 2^64` (which covers any product of a value `< m` and a
    /// `u64`). The low 64 bits of `t + (t*m_inv_neg mod 2^64)*m`
    /// are exactly zero by construction of `m_inv_neg`, so the shift below is an exact
    /// division, and the result needs at most one conditional subtraction to land in `[0,
    /// m)` (it's `< 2m` beforehand).
    #[inline]
    fn redc(&self, t: u128) -> u64 {
        let mprime = (t as u64).wrapping_mul(self.m_inv_neg);
        let sum = t + (mprime as u128) * (self.m as u128);
        let mut result = (sum >> 64) as u64;
        if result >= self.m {
            result -= self.m;
        }
        result
    }

    /// The Montgomery form of `1` (i.e. `2^64 mod m`) — the correct initial accumulator
    /// value for a running Montgomery-form product (in place of plain `1 % m`).
    #[inline]
    fn one(&self) -> u64 {
        self.r_mod_m
    }

    /// Converts any `a` into Montgomery form (`a * 2^64 mod m`).
    #[inline]
    fn encode(&self, a: u64) -> u64 {
        self.redc(a as u128 * self.r2_mod_m as u128)
    }

    /// Converts a Montgomery-form value back to a plain residue.
    #[inline]
    fn decode(&self, a: u64) -> u64 {
        self.redc(a as u128)
    }

    /// Multiplies two Montgomery-form values, giving a Montgomery-form result (i.e. this is
    /// `mulmod` on the underlying plain values, without ever leaving Montgomery form).
    #[inline]
    fn mul(&self, a: u64, b: u64) -> u64 {
        self.redc(a as u128 * b as u128)
    }
}

/// `base^exp mod m`, via Montgomery reduction instead of [`powmod`]'s `u128` division —
/// same algorithm (binary exponentiation), same result, but every multiply along the way is
/// a [`Montgomery::mul`] instead of a `mulmod`. Plain in, plain out (encodes `base` going in,
/// decodes the result coming out), so it's a drop-in replacement anywhere the modulus is
/// already known to be odd and used for more than a handful of multiplies — which `powmod`
/// always is, one binary-exponentiation bit at a time.
fn powmod_mont(mont: &Montgomery, base: u64, mut exp: u64) -> u64 {
    let mut result = mont.one();
    let mut base_mont = mont.encode(base % mont.m);
    while exp > 0 {
        if exp & 1 == 1 {
            result = mont.mul(result, base_mont);
        }
        base_mont = mont.mul(base_mont, base_mont);
        exp >>= 1;
    }
    mont.decode(result)
}

/// Modular inverse of `a` mod `m` (which must be coprime to `m`), via the extended
/// Euclidean algorithm on `i128` (large enough to hold every intermediate for `u64` inputs
/// without overflow).
pub(crate) fn mod_inverse(a: u64, m: u64) -> u64 {
    fn ext_gcd(a: i128, b: i128) -> (i128, i128, i128) {
        if b == 0 {
            (a, 1, 0)
        } else {
            let (g, x1, y1) = ext_gcd(b, a % b);
            (g, y1, x1 - (a / b) * y1)
        }
    }
    let (g, x, _) = ext_gcd(a as i128, m as i128);
    debug_assert_eq!(g, 1, "{a} is not invertible mod {m}");
    (((x % m as i128) + m as i128) % m as i128) as u64
}

/// `((hi as u128) << 64 | lo as u128) / d` and `% d`, via the native x86-64 `div` instruction
/// instead of the portable `u128 / u128` / `u128 % u128` (`__udivti3`/`__umodti3`, a slow
/// software routine — x86-64 has no hardware instruction for a full 128÷128 divide; see
/// `docs/nthdigit.md`). The hardware instruction handles exactly the 128-by-64 case directly,
/// in one instruction, but *only* when the quotient fits in 64 bits (`hi < d`) — every caller
/// must guarantee this structurally, since violating it faults the whole process (`SIGFPE`),
/// not a catchable panic. [`frac_fixed_point`]'s two call sites both do (see there).
///
/// Falls back to the portable computation on non-x86-64 targets (this crate also builds for
/// WASM under the `pure` backend).
#[inline]
fn divrem_u128_by_u64(hi: u64, lo: u64, d: u64) -> (u64, u64) {
    debug_assert!(hi < d, "quotient would overflow 64 bits");
    #[cfg(target_arch = "x86_64")]
    {
        let mut quot = lo;
        let mut rem = hi;
        // SAFETY: `div` requires `hi < d` (checked above) and `d != 0` (`frac_fixed_point`
        // asserts `m > 0`, and `d` is always that `m`) — exactly the hardware precondition
        // for a 128-by-64 divide that doesn't fault. No memory or stack use, and every output
        // is declared, so `nomem, nostack` is accurate.
        unsafe {
            core::arch::asm!(
                "div {d}",
                inout("rax") quot,
                inout("rdx") rem,
                d = in(reg) d,
                options(nomem, nostack),
            );
        }
        (quot, rem)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let x = ((hi as u128) << 64) | lo as u128;
        ((x / d as u128) as u64, (x % d as u128) as u64)
    }
}

/// `floor((x mod m) * 2^128 / m)` as an exact `u128`: `x/m` encoded as a 128-bit
/// fixed-point fraction in `[0, 1)`. Requires `x < m`.
///
/// Computed by explicit long division of the 192-bit numerator `x * 2^128` (three 64-bit
/// limbs: `x`, `0`, `0`, most significant first) by the 64-bit divisor `m`, one limb at a
/// time, via [`divrem_u128_by_u64`] (each per-limb quotient and remainder fits in `u64` since
/// the running remainder is always `< m`, the hardware `div`'s own precondition). This is
/// exact: the only "error" is the final `floor`, i.e. strictly less than one ulp = `2^-128`.
pub fn frac_fixed_point(x: u64, m: u64) -> u128 {
    debug_assert!(m > 0);
    debug_assert!(x < m);
    // First limb is x itself (remainder after it is just x, since x < m means the
    // quotient contribution of this limb is 0). Second limb (value 0): divide x << 64.
    let (q_hi, r) = divrem_u128_by_u64(x, 0, m);
    // Third limb (value 0): divide the remainder, shifted, again.
    let (q_lo, _) = divrem_u128_by_u64(r, 0, m);
    ((q_hi as u128) << 64) | q_lo as u128
}

// ---------------------------------------------------------------------------------
// Algorithm 2: Σ_{j=0}^{k} C(N,j) mod m, with low memory
// ---------------------------------------------------------------------------------

/// Primes `<= k` dividing `m`, found by trial division of `m` against `2..=k` (stopping
/// early once `m`'s cofactor is fully spent). `O(k)` time, `O(log m)` memory. This is the
/// strict-memory fallback (see [`USE_SIEVED_FACTORING`]): correct and `O(log^2 n)` memory
/// on the nose, but the dominant cost of the whole C-sum once `k` gets into the hundreds of
/// thousands (measured: ~100 s at n=10^6, ~2 h at n=10^7 on 6 cores). [`factor_segment`]
/// below replaces this for the hot path.
fn primes_le_k_dividing(m: u64, k: u64) -> Vec<u64> {
    let mut temp = m;
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d <= k && d <= temp {
        if temp.is_multiple_of(d) {
            primes.push(d);
            while temp.is_multiple_of(d) {
                temp /= d;
            }
        }
        d += 1;
    }
    primes
}

/// `n^-1 mod 2^64` for odd `n`, by Newton's method: `n` is its own inverse mod 8 (3 correct
/// bits), and each iteration doubles the number of correct bits (6, 12, 24, 48, 96).
fn inverse_mod_2_64(n: u64) -> u64 {
    let mut inv = n;
    for _ in 0..5 {
        inv = inv.wrapping_mul(2u64.wrapping_sub(n.wrapping_mul(inv)));
    }
    debug_assert_eq!(n.wrapping_mul(inv), 1, "{n} must be odd");
    inv
}

/// One odd prime `p <= k` dividing `m`, with the state Algorithm 2 keeps for it.
struct StrippedPrime {
    p: u64,
    /// `p^-1 mod 2^64`. Multiplying by it maps exactly the multiples of `p` onto
    /// `0..=max_quotient`, each to its quotient (Granlund–Montgomery), which tests
    /// divisibility and divides with no hardware division.
    inv: u64,
    max_quotient: u64,
    /// `R_i = p^{e_i}`, exact.
    r: u64,
    /// The next step `j` at which `p` divides `a* = N - j + 1`, and `b* = j`.
    next_a: u64,
    next_b: u64,
}

impl StrippedPrime {
    fn new(p: u64, big_n: u64) -> Self {
        StrippedPrime {
            p,
            inv: inverse_mod_2_64(p),
            max_quotient: u64::MAX / p,
            r: 1,
            next_a: big_n % p + 1,
            next_b: p,
        }
    }

    /// The first step at or after which `p` divides `a*` or `b*`.
    fn next_step(&self) -> u64 {
        self.next_a.min(self.next_b)
    }

    /// Step `j`: strips `p` out of `a*` and `b*` if it divides them. True if `R_i` changed.
    fn advance(&mut self, j: u64, a_star: &mut u64, b_star: &mut u64) -> bool {
        let (mut alpha, mut beta) = (0, 0);
        if self.next_a == j {
            alpha = self.strip(a_star);
            self.next_a += self.p;
        }
        if self.next_b == j {
            beta = self.strip(b_star);
            self.next_b += self.p;
        }
        for _ in beta..alpha {
            self.r *= self.p;
        }
        for _ in alpha..beta {
            // Exact: `R_i` stays a non-negative power of `p` (Gourdon lemma 1).
            self.r = self.r.wrapping_mul(self.inv);
        }
        alpha != beta
    }

    /// Strips every factor of `p` out of `*x > 0`, returning how many there were.
    #[inline]
    fn strip(&self, x: &mut u64) -> u32 {
        let mut count = 0;
        loop {
            let quotient = x.wrapping_mul(self.inv);
            if quotient > self.max_quotient {
                return count;
            }
            *x = quotient;
            count += 1;
        }
    }
}

/// `Σ_{j=0}^{k} C(N,j) mod m` via Gourdon's Algorithm 2, for `k <= N/2` (see
/// [`sum_binomials_mod`] for the complement trick that handles `k > N/2`).
///
/// Finds the primes `<= k` dividing `m` by trial division (`O(k)`, the strict-memory path;
/// see [`USE_SIEVED_FACTORING`]), then defers to [`s_k_mod_with_primes`] for the actual
/// Algorithm 2 loop.
fn s_k_mod_direct(big_n: u64, k: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    #[cfg(feature = "nthdigit-profile")]
    let t0 = std::time::Instant::now();
    let primes = primes_le_k_dividing(m, k);
    #[cfg(feature = "nthdigit-profile")]
    {
        FACTOR_NS.fetch_add(
            t0.elapsed().as_nanos() as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
    }
    #[cfg(feature = "nthdigit-profile")]
    let t1 = std::time::Instant::now();
    let result = s_k_mod_with_primes(big_n, k, m, &primes);
    #[cfg(feature = "nthdigit-profile")]
    {
        LOOP_NS.fetch_add(
            t1.elapsed().as_nanos() as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
    }
    result
}

/// The actual Algorithm 2 loop: `Σ_{j=0}^{k} C(N,j) mod m`, given the (distinct) primes
/// `<= k` dividing `m` (however they were found — trial division or the segmented sieve).
///
/// Maintains `A = Π a* mod m`, `B = Π b* mod m` (numerator/denominator of the binomial
/// product with every prime factor `p_i <= k` of `m` stripped out), and for each such
/// prime `p_i` a running *exact* integer `R_i = p_i^{e_i}` where `e_i` is the cumulative
/// sum of `v_{p_i}(a) - v_{p_i}(b)` so far. Gourdon proves `e_i` is always `>= 0` and
/// `R_i <= N`, so `R_i` fits in a `u64` and never needs to be reduced mod `m` on its own
/// (only the product `Π R_i` is, when it's folded into `C`). `C` accumulates
/// `C := C * b* + A * (Π R_i) mod m`, so that after step `j`, `C/B mod m = Σ_{i=0}^{j}
/// C(N,i) mod m`. At the end, `s_k mod m = C * B^-1 mod m` (`B` is coprime to `m` because
/// every prime factor of any `b* <= k` that also divides `m` has already been stripped).
fn s_k_mod_with_primes(big_n: u64, k: u64, m: u64, primes: &[u64]) -> u64 {
    // `m` is always odd here (every caller's `m` is `2*something + 1`), so Montgomery
    // reduction applies; see [`Montgomery`] for why this loop is where it matters (measured
    // as ~96% of the whole computation's cost, dwarfing prime-factoring by ~25x whichever
    // way the factors are found). A step is three reductions and no division.
    let mont = Montgomery::new(m);
    let mut stripped: Vec<StrippedPrime> = primes
        .iter()
        .map(|&p| StrippedPrime::new(p, big_n))
        .collect();
    // `Π R_i` in Montgomery form, rebuilt only on the steps where some `R_i` changes.
    let mut r_mont = vec![mont.one(); primes.len()];
    let mut r_prod = mont.one();
    // After step `j` these hold `A·2^-64j`, `B·2^-64j` and `C·2^-64j` (mod `m`): each step
    // reduces once without converting `a*`/`b*` to Montgomery form, and the shared factor
    // cancels in `C/B`.
    let (mut a_acc, mut b_acc, mut c_acc) = (1u64, 1u64, 1u64);
    let mut step = |a_star: u64, b_star: u64, r_prod: u64| {
        a_acc = mont.mul(a_acc, a_star);
        b_acc = mont.mul(b_acc, b_star);
        // Both products are reduced together: `c·b* + a·r < m·(b* + m) < m·2^64`.
        c_acc = mont.redc(c_acc as u128 * b_star as u128 + a_acc as u128 * r_prod as u128);
    };

    // The next step at which some prime divides `a*` or `b*`; until then nothing is stripped.
    let mut event = stripped
        .iter()
        .map(StrippedPrime::next_step)
        .min()
        .unwrap_or(u64::MAX);
    let mut j = 1;
    while j <= k {
        for quiet in j..event.min(k + 1) {
            step(big_n - quiet + 1, quiet, r_prod);
        }
        if event > k {
            break;
        }
        j = event;
        let (mut a_star, mut b_star) = (big_n - j + 1, j);
        let mut changed = false;
        event = u64::MAX;
        for (prime, r_mont) in stripped.iter_mut().zip(&mut r_mont) {
            if prime.advance(j, &mut a_star, &mut b_star) {
                *r_mont = mont.encode(prime.r);
                changed = true;
            }
            debug_assert!(prime.r <= big_n, "R_i must stay <= N (Gourdon lemma 1)");
            event = event.min(prime.next_step());
        }
        if changed {
            r_prod = r_mont.iter().fold(mont.one(), |acc, &r| mont.mul(acc, r));
        }
        step(a_star, b_star, r_prod);
        j += 1;
    }

    let b_inv = mod_inverse(mont.decode(b_acc), m);
    mulmod(mont.decode(c_acc), b_inv, m)
}

/// `Σ_{j=0}^{k} C(N,j) mod m` (Gourdon Algorithm 2), for `0 <= k < N`.
///
/// Uses the complement identity `Σ_{j<=k} C(N,j) = 2^N - Σ_{j<=N-k-1} C(N,j)` when
/// `k > N/2`, halving the work in that regime.
pub fn sum_binomials_mod(big_n: u64, k: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    if 2 * k > big_n {
        let comp_k = big_n - k - 1;
        let s_comp = s_k_mod_direct(big_n, comp_k, m);
        let two_pow_n = powmod(2, big_n, m);
        (two_pow_n + m - s_comp % m) % m
    } else {
        s_k_mod_direct(big_n, k, m)
    }
}

/// Same as [`sum_binomials_mod`], but given `m`'s *full* distinct prime factorisation
/// (every prime factor of `m`, not just those `<= k`) instead of computing it internally.
/// Used by the segmented-sieve path: [`factor_segment`] finds all prime factors of `m` (up
/// to and including a possible large cofactor) once per segment, and this filters that list
/// down to `<= k` (or `<= comp_k` under the complement trick — the same factorisation of
/// `m` serves either threshold, since it doesn't depend on `k` at all).
fn sum_binomials_mod_sieved(big_n: u64, k: u64, m: u64, all_factors: &[u64]) -> u64 {
    if m == 1 {
        return 0;
    }
    if 2 * k > big_n {
        let comp_k = big_n - k - 1;
        let primes: Vec<u64> = all_factors
            .iter()
            .copied()
            .filter(|&p| p <= comp_k)
            .collect();
        let s_comp = s_k_mod_with_primes(big_n, comp_k, m, &primes);
        let two_pow_n = powmod(2, big_n, m);
        (two_pow_n + m - s_comp % m) % m
    } else {
        let primes: Vec<u64> = all_factors.iter().copied().filter(|&p| p <= k).collect();
        s_k_mod_with_primes(big_n, k, m, &primes)
    }
}

// ---------------------------------------------------------------------------------
// Segmented sieve over the arithmetic progression m_k = c0 + 2k (Gourdon §3.1-3.2 leaves
// the choice of factoring method open; this is the practical replacement for
// `primes_le_k_dividing`'s O(k) trial division in the hot C-sum loop).
// ---------------------------------------------------------------------------------

/// Selects the factoring strategy [`c_sum`] uses to find, for each `k`, the primes `<= k`
/// dividing `m_k = 2MN + 2k + 1`:
///
/// - `true` (default): the segmented sieve below. Needs an extra `O(pi(sqrt(2MN)))` words
///   for the small-prime list (a few thousand to a few hundred thousand `u64`s across the
///   whole n=10^4..10^9 range we care about — see "Memory bound" in `docs/nthdigit.md`),
///   plus small per-segment scratch. In exchange it turns the dominant cost of the whole
///   computation (O(k) trial division per k, i.e. O(N^2) over the C-sum) into an O(N log
///   log N)-ish sieve pass, which is why n=10^6 goes from ~100 s to low single-digit
///   seconds (see the benchmark table).
/// - `false`: falls back to `primes_le_k_dividing`'s O(k) trial division per k (the original
///   v1 path), giving back the strict `O(log^2 n)` per-thread memory bound Gourdon's
///   theorem promises, at the cost of the 60x-100x slowdown this change fixes. Flip this if
///   the sieve's extra memory is ever actually a problem (it isn't at any n we've run: peak
///   RSS stays in the single-digit MiB through 10^7).
const USE_SIEVED_FACTORING: bool = true;

/// Target number of segments *per thread* for [`c_sum_sieved`]'s rayon split. Algorithm 2's
/// per-`k` cost is `O(k)`, i.e. wildly skewed across a segment range (the last segment costs
/// ~`N` times more than the first), so we deliberately oversubscribe well past the thread
/// count and let rayon's work-stealing even out the imbalance; 32x was enough in practice
/// (see `docs/nthdigit.md` — an earlier fixed `SEGMENT_SIZE = 2^15` regressed n=10^4..10^6
/// by 4-5x because it collapsed to only 1-2 segments total at those `N`, i.e. no
/// parallelism at all, before the per-`k` sieve savings had a chance to matter).
const SEGMENTS_PER_THREAD: u64 = 32;

/// Floor on segment length, so the fixed per-segment cost of scanning `small_primes` (an
/// `O(1)` modular check per prime, to find that prime's first hit in the segment) doesn't
/// dominate at very small `N` (where `big_n / (threads * SEGMENTS_PER_THREAD)` would
/// otherwise round down to single digits or zero).
const MIN_SEGMENT_SIZE: u64 = 64;

/// Segment length for [`c_sum_sieved`]: `big_n` split into roughly
/// `available_threads * SEGMENTS_PER_THREAD` pieces (never shorter than
/// [`MIN_SEGMENT_SIZE`]). Scales with `N`, not fixed, precisely so it keeps giving rayon
/// enough independent tasks to load-balance regardless of how big the run is.
fn segment_size_for(big_n: u64) -> u64 {
    let threads = crate::par::current_threads();
    (big_n / (threads * SEGMENTS_PER_THREAD)).max(MIN_SEGMENT_SIZE)
}

/// Integer square root of `x` (largest `r` with `r*r <= x`), via `f64::sqrt` plus an exact
/// correction (needed since `f64` can't represent every `u64` exactly).
fn isqrt(x: u64) -> u64 {
    if x == 0 {
        return 0;
    }
    let mut r = (x as f64).sqrt() as u64;
    while r > 0 && r.checked_mul(r).is_none_or(|sq| sq > x) {
        r -= 1;
    }
    while (r + 1).checked_mul(r + 1).is_some_and(|sq| sq <= x) {
        r += 1;
    }
    r
}

/// All primes `<= bound`, via a plain sieve of Eratosthenes. `O(bound)` time and space,
/// called once per [`c_sum_sieved`] invocation (not per segment, not per k) — `bound` here
/// is `sqrt(2MN)`, not `N` itself, so this stays cheap even though it's the one place in
/// this module whose memory does scale with `n` (see [`USE_SIEVED_FACTORING`]).
fn primes_up_to(bound: u64) -> Vec<u64> {
    if bound < 2 {
        return Vec::new();
    }
    let bound = bound as usize;
    let mut is_composite = vec![false; bound + 1];
    let mut p = 2usize;
    while p * p <= bound {
        if !is_composite[p] {
            let mut j = p * p;
            while j <= bound {
                is_composite[j] = true;
                j += p;
            }
        }
        p += 1;
    }
    (2..=bound)
        .filter(|&i| !is_composite[i])
        .map(|i| i as u64)
        .collect()
}

/// For each `k` in `[k0, k0+len)`, the complete set of distinct prime factors of
/// `m_k = c0 + 2*k` (which is always odd), found by:
///
/// 1. Dividing every `m_k` in the segment by every prime in `small_primes` that hits it
///    (located via modular arithmetic: `m_k ≡ 0 (mod p)` iff `k ≡ -c0 * inv2(p) (mod p)`,
///    and `inv2(p) = (p+1)/2` for odd `p`, so no extended-gcd is needed).
/// 2. Whatever's left of each `m_k` after that is `1` or a single prime `> sqrt(max m_k)`
///    (that's what `small_primes` covering everything up to `sqrt(max m_k)` guarantees) —
///    included as-is if it's `> 1`.
///
/// `small_primes` must contain every odd prime `<= sqrt(c0 + 2*(k0+len-1))`; it's the
/// caller's job to size it for the whole k-range once (see [`c_sum_sieved`]), not just this
/// segment, so it can be shared read-only across every segment/thread.
///
/// Callers filter the returned lists down to primes `<= k` (or `<= comp_k`) themselves —
/// see [`sum_binomials_mod_sieved`] — since Algorithm 2 only cares about primes that small,
/// but the same factorisation serves both the direct and complement thresholds.
fn factor_segment(c0: u64, k0: u64, len: u64, small_primes: &[u64]) -> Vec<Vec<u64>> {
    let len_usize = len as usize;
    let mut cofactor: Vec<u64> = (0..len).map(|i| c0 + 2 * (k0 + i)).collect();
    let mut factors: Vec<Vec<u64>> = vec![Vec::new(); len_usize];

    for &p in small_primes {
        if p == 2 {
            // m_k = c0 + 2k is always odd (c0 = 2MN+1 is odd); 2 never divides it.
            continue;
        }
        let inv2 = p.div_ceil(2);
        // k (absolute) with (c0 + 2k) ≡ 0 (mod p)  <=>  k ≡ -c0 * inv2 (mod p).
        let target_k_mod_p = ((p - c0 % p) % p) * inv2 % p;
        // Segment-relative index i (k0+i ≡ target_k_mod_p mod p) of the first hit.
        let mut i = ((target_k_mod_p + p - k0 % p) % p) as usize;
        while i < len_usize {
            debug_assert!(cofactor[i].is_multiple_of(p));
            while cofactor[i].is_multiple_of(p) {
                cofactor[i] /= p;
            }
            factors[i].push(p);
            i += p as usize;
        }
    }

    for i in 0..len_usize {
        if cofactor[i] > 1 {
            factors[i].push(cofactor[i]);
        }
    }
    factors
}

// ---------------------------------------------------------------------------------
// The two sums, and frac(10^n π)
// ---------------------------------------------------------------------------------

#[inline]
pub(crate) fn signed(term: u128, k: u64) -> u128 {
    if k.is_multiple_of(2) {
        term
    } else {
        term.wrapping_neg()
    }
}

pub(crate) fn b_sum(n: u64, terms: u64) -> u128 {
    let iter = maybe_into_par_iter!(0..terms).map(|k| {
        let m = 2 * k + 1;
        let mont = Montgomery::new(m);
        let pow10 = powmod_mont(&mont, 10, n);
        let x = mulmod_small(4 % m, pow10, m);
        signed(frac_fixed_point(x, m), k)
    });
    maybe_reduce!(iter, || 0u128, u128::wrapping_add)
}

fn c_sum(n: u64, p: Params) -> u128 {
    if USE_SIEVED_FACTORING {
        c_sum_sieved(n, p)
    } else {
        c_sum_trial_division(n, p)
    }
}

/// The strict-`O(log^2 n)`-memory C-sum: one rayon task per `k`, `O(k)` trial division to
/// find `m_k`'s prime factors `<= k` (see [`USE_SIEVED_FACTORING`]).
fn c_sum_trial_division(n: u64, p: Params) -> u128 {
    let (big_n, big_m) = (p.big_n, p.m);
    let iter = maybe_into_par_iter!(0..big_n).map(|k| {
        let m = 2 * big_m * big_n + 2 * k + 1;
        let s = sum_binomials_mod(big_n, k, m);
        let e1 = big_n - 2;
        let e2 = n - big_n + 2;
        let pow5 = powmod(5, e1, m);
        let pow10 = powmod(10, e2, m);
        let y = mulmod(mulmod(pow5, pow10, m), s, m);
        signed(frac_fixed_point(y, m), k)
    });
    maybe_reduce!(iter, || 0u128, u128::wrapping_add)
}

/// The segmented-sieve C-sum: `k in 0..N` is chunked into [`segment_size_for`]-sized ranges,
/// one rayon task per chunk. Each task sieves its own segment's `m_k` values against a
/// once-per-call list of primes `<= sqrt(max m_k)` (via [`factor_segment`]), then runs
/// Algorithm 2's `O(k)` binomial loop for every `k` in the segment using the factors just
/// found (via [`sum_binomials_mod_sieved`]) instead of re-deriving them by trial division.
fn c_sum_sieved(n: u64, p: Params) -> u128 {
    let (big_n, big_m) = (p.big_n, p.m);
    let c0 = 2 * big_m * big_n + 1; // m_k = c0 + 2k, always odd
    let m_max = c0 + 2 * (big_n - 1);
    let small_primes = primes_up_to(isqrt(m_max));
    let segment_size = segment_size_for(big_n);

    let segment_starts: Vec<u64> = (0..big_n).step_by(segment_size as usize).collect();
    let iter = maybe_into_par_iter!(segment_starts).map(|k0| {
        let len = segment_size.min(big_n - k0);
        #[cfg(feature = "nthdigit-profile")]
        let t0 = std::time::Instant::now();
        let factors = factor_segment(c0, k0, len, &small_primes);
        #[cfg(feature = "nthdigit-profile")]
        {
            FACTOR_NS.fetch_add(
                t0.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }
        #[cfg(feature = "nthdigit-profile")]
        let t1 = std::time::Instant::now();
        let e1 = big_n - 2;
        let e2 = n - big_n + 2;
        let mut partial = 0u128;
        for (i, prime_factors) in factors.iter().enumerate() {
            let k = k0 + i as u64;
            let m = c0 + 2 * k;
            let s = sum_binomials_mod_sieved(big_n, k, m, prime_factors);
            let pow5 = powmod(5, e1, m);
            let pow10 = powmod(10, e2, m);
            let y = mulmod(mulmod(pow5, pow10, m), s, m);
            partial = partial.wrapping_add(signed(frac_fixed_point(y, m), k));
        }
        #[cfg(feature = "nthdigit-profile")]
        {
            LOOP_NS.fetch_add(
                t1.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }
        partial
    });
    maybe_reduce!(iter, || 0u128, u128::wrapping_add)
}

#[cfg(feature = "nthdigit-profile")]
static FACTOR_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
#[cfg(feature = "nthdigit-profile")]
static LOOP_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Throwaway profiling hook (see `nthdigit-profile` feature): total time spent inside
/// [`factor_segment`] and total time spent in the per-segment binomial loop, summed across
/// every thread, since the process started (nanoseconds).
#[cfg(feature = "nthdigit-profile")]
pub fn profile_totals_ns() -> (u64, u64) {
    (
        FACTOR_NS.load(std::sync::atomic::Ordering::Relaxed),
        LOOP_NS.load(std::sync::atomic::Ordering::Relaxed),
    )
}

/// `frac(10^n π)` to within `10^-n0`, as a 128-bit fixed-point fraction (value = `x /
/// 2^128`). Requires `n` large enough that [`Params::new`] doesn't panic (roughly `n >=
/// 4*n0`); see [`digits`] for a version with an exact fallback (`pi_ref`; MPFR under `gmp`
/// for the rare large-n boundary case) for small `n`.
pub fn frac_10n_pi(n: u64, n0: u32) -> u128 {
    let p = Params::new(n, n0);
    let terms = (p.m + 1) * p.big_n;
    let (b, c) = maybe_join!(|| b_sum(n, terms), || c_sum(n, p));
    b.wrapping_sub(c)
}

// ---------------------------------------------------------------------------------
// Decimal digit extraction
// ---------------------------------------------------------------------------------

/// Multiplies the fixed-point fraction `*x` (value `= *x / 2^128`) by 10 in place,
/// returning the digit that carries out (`0..=9`) — i.e. one step of the standard
/// "multiply by the base, take the integer part" digit-extraction loop, done exactly in
/// `u128` by splitting into 64-bit halves so the intermediate `x * 10` (up to 132 bits)
/// never overflows.
pub(crate) fn next_digit(x: &mut u128) -> u8 {
    let x_hi = (*x >> 64) as u64;
    let x_lo = *x as u64;
    let lo_prod = (x_lo as u128) * 10;
    let carry = lo_prod >> 64;
    let new_lo = lo_prod as u64;
    let hi_prod = (x_hi as u128) * 10 + carry;
    let digit = (hi_prod >> 64) as u8;
    let new_hi = hi_prod as u64;
    *x = ((new_hi as u128) << 64) | (new_lo as u128);
    digit
}

pub(crate) fn extract_digits(mut x: u128, count: usize) -> String {
    let mut s = String::with_capacity(count);
    for _ in 0..count {
        s.push((b'0' + next_digit(&mut x)) as char);
    }
    s
}

/// A conservative bound, in fixed-point units (`err / 2^128`), on the total error of
/// `frac_10n_pi`: the series truncation (`< 10^-n0`, Gourdon's Proposition 1, rounded up)
/// plus one ulp of fixed-point rounding for each of the `terms` accumulated fractions
/// (each is floored once, then added or subtracted exactly).
pub(crate) fn error_units(n0: u32, terms: u64) -> u128 {
    assert!(
        (1..=38).contains(&n0),
        "n0 out of the u128-certifiable range"
    );
    let d = 10u128.pow(n0);
    (u128::MAX / d + 1).saturating_add(terms as u128)
}

/// Largest `n0` worth attempting: rounding costs up to one ulp (2^-128) per term, and there
/// are ~2^45 terms by n ~ 10^9 (~10^-25), so a truncation bound much below 10^-24 can't be
/// certified anyway. `error_units` still accounts for the rounding exactly; this only stops
/// the guard-doubling loop from chasing precision the accumulator doesn't have.
pub(crate) const MAX_N0: u32 = 24;

/// Most digits one evaluation hands out; longer requests are split (see [`digits`]).
pub(crate) const CHUNK: usize = 16;

/// Below this position, just ask [`crate::pi_ref::digits`] (exact Machin sum) for π
/// directly — it's cheap there, and it sidesteps [`Params::new`]'s `N <= n + 2` precondition
/// for small `n`.
pub(crate) const SMALL_N_THRESHOLD: u64 = 2000;

/// `count` decimal digits of π at positions `n+1 ..= n+count` after the decimal point
/// (position 1 is the '1' in 3.14159...).
///
/// For small `n` (below [`SMALL_N_THRESHOLD`], or too small relative to `count` for
/// Gourdon's method to apply), falls back to the exact `pi_ref` fallback (MPFR is used only
/// for a separate, rare large-n boundary case — see [`digits_fallback`]). Otherwise
/// uses [`frac_10n_pi`] with a guard band of extra digits, doubling the guard and retrying
/// whenever the requested digits are too close to a rounding boundary to certify (see the
/// module docs).
pub fn digits(n: u64, count: usize) -> String {
    if count == 0 {
        return String::new();
    }
    if count > CHUNK {
        // One fixed-point evaluation can only certify ~MAX_N0 digits, so long requests are
        // stitched together from independent chunks.
        return (0..count)
            .step_by(CHUNK)
            .map(|i| digits(n + i as u64, CHUNK.min(count - i)))
            .collect();
    }
    let mut guard: u64 = 4;
    loop {
        let n0 = count as u64 + guard;
        if n < SMALL_N_THRESHOLD || n < 4 * n0 || n0 > MAX_N0 as u64 {
            // Past MAX_N0 the u128 accumulator can't certify the digits (a pathological run of
            // ~20 equal digits right after the block).
            return digits_fallback(n, count);
        }
        let n0 = n0 as u32;
        let x = frac_10n_pi(n, n0);
        let p = Params::new(n, n0);
        let err = error_units(n0, (p.m + 1) * p.big_n + p.big_n);
        let base = extract_digits(x, count);
        let plus = extract_digits(x.wrapping_add(err), count);
        let minus = extract_digits(x.wrapping_sub(err), count);
        if base == plus && base == minus {
            return base;
        }
        guard *= 2;
    }
}

/// Computes `count` digits of π at position `n+1..=n+count`, used by both [`digits`] and
/// [`crate::nthdigit2::digits`] whenever the fixed-point certification loop can't be trusted
/// directly: either the position is too small for Gourdon's method (`n < SMALL_N_THRESHOLD` or
/// `n < 4*n0`, "case (a)") or a rare run of ~20+ equal digits right after the requested block
/// pushed the guard past [`MAX_N0`] ("case (b)", which can happen at any `n`, including
/// n ~ 1e7 — see the module docs' "Digit-boundary safety" section).
///
/// Case (a) only ever happens for `n < SMALL_N_THRESHOLD`: `n < 4*n0` with `n0 <= MAX_N0`
/// implies `n < 4*MAX_N0`, well under the threshold. So case (a) always uses the exact,
/// fast-for-small-n [`crate::pi_ref::digits`] — the same code path in every backend.
///
/// Case (b) can happen at large `n`, where `pi_ref`'s Machin sum (quadratic-ish in the digit
/// count) would be far too slow — hours where MPFR takes seconds. So under the `gmp` feature
/// this rare case still uses MPFR (`rug::Float`), kept as small as possible since it exists
/// purely for this one case; the `pure` backend (no MPFR available) pays the `pi_ref` cost
/// there too.
pub(crate) fn digits_fallback(n: u64, count: usize) -> String {
    if n < SMALL_N_THRESHOLD {
        return crate::pi_ref::digits(n, count);
    }
    digits_fallback_large_n(n, count)
}

/// `x`'s decimal string, left-padded with zeros to `width` digits, then sliced to
/// `[start, end)`. Shared helper for [`certify_window`] below (mirrors
/// [`crate::pi_ref::digits`]'s own `extract`, but over a plain `Integer` instead of `Big`).
#[cfg(feature = "gmp")]
fn integer_digit_window(x: &Integer, width: usize, start: usize, end: usize) -> String {
    let s = x.to_string();
    let s = if s.len() < width {
        format!("{}{s}", "0".repeat(width - s.len()))
    } else {
        s
    };
    s[start..end].to_string()
}

/// Certifies a digit window `[start, end)` (out of `width` total decimal digits) given a
/// verified bracket `[value, value + err]` (`err >= 0`) that is known to contain the true
/// integer (e.g. `floor(pi * 10^total)`): returns the window if it's the same read from both
/// ends of the bracket, `None` otherwise.
///
/// This is the same "agree at both ends or refuse" certification [`crate::pi_ref::digits`]
/// and [`digits`] (above) use via their own `base`/`plus`/`minus` checks: since decimal digit
/// extraction only ever changes, as the underlying integer increases by 1, by a carry running
/// through some suffix of digits, two brackets that already agree on `[start, end)` force
/// every integer strictly between them to agree too — so if the true value lies in `[value,
/// value + err]` and both ends of that range share the same window, the true value's window
/// must be that one. If they don't agree, the true value might sit inside a carry (e.g. a run
/// of `9`s rolling over to `0`s) somewhere in `[start, end)`, and this function refuses rather
/// than guess which side of it the truth falls on.
#[cfg(feature = "gmp")]
fn certify_window(
    value: &Integer,
    err: &Integer,
    width: usize,
    start: usize,
    end: usize,
) -> Option<String> {
    debug_assert!(*err >= 0, "err must be non-negative");
    let lo_window = integer_digit_window(value, width, start, end);
    let hi_value = Integer::from(value + err);
    let hi_window = integer_digit_window(&hi_value, width, start, end);
    if lo_window == hi_window {
        Some(lo_window)
    } else {
        None
    }
}

/// Case (b) of [`digits_fallback`] (`n0 > MAX_N0` forced the call at `n >= SMALL_N_THRESHOLD`):
/// MPFR computes π directly to `n + count + guard` digits, which stays fast even at large `n`
/// (unlike `pi_ref`'s Machin sum) — but certified, the same way [`crate::pi_ref::digits`] is,
/// rather than trusting MPFR's single round-to-nearest `to_integer()` blindly (which has no
/// boundary check at all: a run of `9`s or `0`s right where the requested window falls could
/// silently return the wrong digit).
///
/// The certification: round π itself both down and up at the working precision (`pi_lo <= π
/// <= pi_hi`, both exact bounds — MPFR's directional rounding, not an approximation), multiply
/// by the exactly-representable `10^total`, again rounding the product outward
/// (`prod_lo <= π*10^total <= prod_hi`), then floor each bound explicitly (`Round::Down`,
/// i.e. truncate-toward-zero, which is floor for these positive values) — floor is monotonic,
/// so `[floor(prod_lo), floor(prod_hi)]` is a valid (if occasionally loose) bracket on
/// `floor(π * 10^total)` itself. [`certify_window`] then either extracts a certified window
/// from that bracket or reports it can't, in which case the guard is widened and the whole
/// computation retried — exactly [`digits`]'s own retry loop, just with MPFR's rounding
/// modes standing in for the fixed-point `x ± err` trick.
#[cfg(feature = "gmp")]
fn digits_fallback_large_n(n: u64, count: usize) -> String {
    use rug::float::Round;

    let mut guard: u64 = 20;
    loop {
        let total = n + count as u64 + guard;
        let bits = crate::digits_to_bits(total as u32) + 8;

        let (pi_lo, _) = Float::with_val_round(bits, Constant::Pi, Round::Down);
        let (pi_hi, _) = Float::with_val_round(bits, Constant::Pi, Round::Up);

        // 10^total is exactly representable at this precision (`digits_to_bits(total)` plus
        // an 8-bit margin), so this conversion introduces no rounding error of its own.
        let scale = Float::with_val(bits, Integer::from(10).pow(total as u32));

        let (prod_lo, _) = Float::with_val_round(bits, &pi_lo * &scale, Round::Down);
        let (prod_hi, _) = Float::with_val_round(bits, &pi_hi * &scale, Round::Up);

        let (lo, _) = prod_lo
            .to_integer_round(Round::Down)
            .expect("pi_lo * 10^total is finite");
        let (hi, _) = prod_hi
            .to_integer_round(Round::Down)
            .expect("pi_hi * 10^total is finite");

        let width = total as usize + 1;
        let start = (n + 1) as usize;
        let end = start + count;
        let err = Integer::from(&hi - &lo);

        if let Some(digits) = certify_window(&lo, &err, width, start, end) {
            return digits;
        }
        guard *= 2;
    }
}

/// Case (b) of [`digits_fallback`] on the `pure` backend: no MPFR to fall back on, so this
/// rare case pays the `pi_ref` Machin-sum cost even at large `n`.
#[cfg(not(feature = "gmp"))]
fn digits_fallback_large_n(n: u64, count: usize) -> String {
    crate::pi_ref::digits(n, count)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn error_bound_includes_rounding_per_term() {
        let base = error_units(20, 0);
        assert_eq!(error_units(20, 1_000), base + 1_000);
        // At n0 = 30 the truncation bound is below what 10^10 rounded terms can promise.
        assert!(error_units(30, 10_000_000_000) > 2 * error_units(30, 0));

        // Cross-check the u128-only computation against the old rug-based one, done inline
        // here with rug as a reference (rug stays a dev-dependency for exactly this purpose).
        let num = Integer::from(1) << 128u32;
        let den = Integer::from(10).pow(20u32);
        let mut q = Integer::from(&num / &den);
        let rem = Integer::from(&num - &q * &den);
        if rem > 0 {
            q += 1;
        }
        let rug_base: u128 = q.to_u128().unwrap();
        assert_eq!(base, rug_base, "error_units(20, 0) vs rug computation");
    }

    /// A tiny xorshift64 PRNG (deterministic, no external `rand` dependency), mirroring the
    /// one in `tests/nthdigit.rs`.
    struct Xorshift(u64);
    impl Xorshift {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
    }

    /// [`Montgomery`]'s multiplication must agree with plain [`mulmod`] for random odd `m`
    /// and random `a, b < m` — the correctness oracle for the hot-loop rewrite in
    /// [`s_k_mod_with_primes`]. Also checks `encode`/`decode` round-trip and that `one()`
    /// really is the Montgomery form of `1`.
    #[test]
    fn montgomery_mul_matches_mulmod() {
        let mut rng = Xorshift(0x9E37_79B9_7F4A_7C15);
        // A handful of small, fixed edge cases first (m=1 is deliberately excluded: every
        // caller guards `m == 1` before ever constructing a `Montgomery`).
        for &m in &[3u64, 5, 7, 9, 2 * 3 * 5 * 7 + 1, (1u64 << 61) - 1] {
            check_montgomery(m, 0, 0);
            check_montgomery(m, 1 % m, 1 % m);
            check_montgomery(m, m - 1, m - 1);
        }
        for _ in 0..5_000 {
            // Kept `< 2^61` (see `Montgomery::new`'s overflow note) and odd.
            let mut m = (rng.next() % (1u64 << 61)) | 1;
            if m == 1 {
                m = 3;
            }
            let a = rng.next() % m;
            let b = rng.next() % m;
            check_montgomery(m, a, b);
        }
    }

    /// [`powmod_mont`] must agree with plain [`powmod`] for random odd `m` and random
    /// `base, exp` — the correctness oracle for routing [`b_sum`] through Montgomery
    /// reduction instead of `mulmod`'s `u128` division (profiling: `b_sum` was ~70% of
    /// Theorem 2's total time, almost all of it `__umodti3`/`__udivti3`, the software
    /// 128-bit division routines `u128 % u128` compiles to — see `docs/nthdigit.md`).
    #[test]
    fn powmod_mont_matches_powmod() {
        let mut rng = Xorshift(0x51_0E_52_7F_AD_E6_82_D1);
        for &m in &[1u64, 3, 5, 7, 9, 2 * 3 * 5 * 7 + 1, (1u64 << 61) - 1] {
            check_powmod_mont(m, 0, 0);
            check_powmod_mont(m, 10 % m.max(1), 0);
            check_powmod_mont(m, 10 % m.max(1), 1);
            check_powmod_mont(m, 10 % m.max(1), 23);
        }
        for _ in 0..5_000 {
            let mut m = (rng.next() % (1u64 << 61)) | 1;
            if m == 0 {
                m = 1;
            }
            let base = rng.next() % m.max(1);
            let exp = rng.next() % 100;
            check_powmod_mont(m, base, exp);
        }
    }

    /// [`divrem_u128_by_u64`] must agree with the portable `u128 / u128` and `u128 % u128`
    /// computation it replaces, for every `(hi, lo, d)` satisfying the hardware `div`
    /// instruction's precondition (`hi < d`, i.e. the quotient fits in 64 bits).
    #[test]
    fn divrem_u128_by_u64_matches_portable_division() {
        let mut rng = Xorshift(0x7F_4A_7C_15_F3_5A_9B_79);
        let check = |hi: u64, lo: u64, d: u64| {
            let x = ((hi as u128) << 64) | lo as u128;
            let expected = ((x / d as u128) as u64, (x % d as u128) as u64);
            assert_eq!(
                divrem_u128_by_u64(hi, lo, d),
                expected,
                "hi={hi} lo={lo} d={d}"
            );
        };
        check(0, 0, 1);
        check(0, u64::MAX, 1);
        check(0, 0, u64::MAX);
        check(u64::MAX - 1, u64::MAX, u64::MAX);
        for _ in 0..10_000 {
            let d = rng.next().max(1);
            let hi = rng.next() % d; // satisfy hi < d
            let lo = rng.next();
            check(hi, lo, d);
        }
    }

    /// The exact pre-hardware-`div` implementation, kept here only as [`frac_fixed_point`]'s
    /// correctness oracle: it was already proven correct by every MPFR cross-check in
    /// `tests/nthdigit.rs`/`tests/nthdigit2.rs` before this rewrite, so matching it bit for
    /// bit is the right bar, not a fresh derivation.
    fn frac_fixed_point_naive(x: u64, m: u64) -> u128 {
        let m128 = m as u128;
        let r = x as u128;
        let cur = r << 64;
        let q_hi = cur / m128;
        let r = cur % m128;
        let cur = r << 64;
        let q_lo = cur / m128;
        (q_hi << 64) | q_lo
    }

    #[test]
    fn frac_fixed_point_matches_naive_reference() {
        let mut rng = Xorshift(0x27_D4_EB_2F_16_57_5E_47);
        for &m in &[1u64, 2, 3, 7, u64::MAX, (1u64 << 62) - 1] {
            for x in 0..m.min(5) {
                assert_eq!(
                    frac_fixed_point(x, m),
                    frac_fixed_point_naive(x, m),
                    "x={x} m={m}"
                );
            }
        }
        for _ in 0..10_000 {
            let m = rng.next().max(1);
            let x = rng.next() % m;
            assert_eq!(
                frac_fixed_point(x, m),
                frac_fixed_point_naive(x, m),
                "x={x} m={m}"
            );
        }
    }

    /// [`mulmod_small`] must agree with [`mulmod`] for every `a` it's actually meant for.
    #[test]
    fn mulmod_small_matches_mulmod() {
        let mut rng = Xorshift(0x9E_97_96_31_4F_4C_97_51);
        for a in 0u64..=4 {
            for &m in &[1u64, 3, 5, 7, (1u64 << 62) - 1] {
                let b = m.saturating_sub(1);
                assert_eq!(mulmod_small(a, b, m), mulmod(a, b, m), "a={a} b={b} m={m}");
            }
            for _ in 0..1_000 {
                let m = (rng.next() % (1u64 << 62)).max(1);
                let b = rng.next() % m;
                assert_eq!(mulmod_small(a, b, m), mulmod(a, b, m), "a={a} b={b} m={m}");
            }
        }
    }

    /// [`two_pow_64_mod`] must agree with the direct `u128` computation it replaces, for any
    /// `m >= 1` (not just odd `m` — this fact doesn't depend on Montgomery reduction at all).
    #[test]
    fn two_pow_64_mod_matches_u128_computation() {
        let mut rng = Xorshift(0xC2_B2_AE_3D_27_D4_EB_4F);
        for &m in &[1u64, 2, 3, 4, 5, 7, u64::MAX, (1u64 << 62) - 1] {
            assert_eq!(
                two_pow_64_mod(m),
                ((1u128 << 64) % m as u128) as u64,
                "m={m}"
            );
        }
        for _ in 0..5_000 {
            let m = rng.next().max(1);
            assert_eq!(
                two_pow_64_mod(m),
                ((1u128 << 64) % m as u128) as u64,
                "m={m}"
            );
        }
    }

    fn check_powmod_mont(m: u64, base: u64, exp: u64) {
        if m == 1 {
            assert_eq!(
                powmod_mont(&Montgomery::new(m), base, exp),
                0,
                "m=1 is always 0"
            );
            return;
        }
        let expected = powmod(base, exp, m);
        let got = powmod_mont(&Montgomery::new(m), base, exp);
        assert_eq!(got, expected, "m={m} base={base} exp={exp}");
    }

    fn check_montgomery(m: u64, a: u64, b: u64) {
        let mont = Montgomery::new(m);
        assert_eq!(
            mont.decode(mont.one()),
            1 % m,
            "m={m}: one() must be Montgomery-form 1"
        );
        assert_eq!(
            mont.decode(mont.encode(a)),
            a,
            "m={m} a={a}: encode/decode round-trip"
        );
        let expected = mulmod(a, b, m);
        let got = mont.decode(mont.mul(mont.encode(a), mont.encode(b)));
        assert_eq!(
            got, expected,
            "m={m} a={a} b={b}: Montgomery mul disagrees with mulmod"
        );
    }

    /// The full distinct-prime factorisation of `m`, by trial division against every
    /// integer up to `m` itself (i.e. [`primes_le_k_dividing`] with no `k` cutoff) — an
    /// independent (if slower) way to factor `m`, used below as ground truth for
    /// [`factor_segment`].
    fn full_factorisation(m: u64) -> Vec<u64> {
        let mut v = primes_le_k_dividing(m, m);
        v.sort_unstable();
        v
    }

    /// [`factor_segment`]'s output (a full factorisation per `k`, before any `<= k`
    /// filtering) must agree with trial division for every `k` in `0..big_n`, across several
    /// `(M, N)` pairs and several segment sizes (including ones that don't evenly divide
    /// `big_n`, to exercise the last-segment-is-short case).
    #[test]
    fn sieved_factorisation_matches_trial_division() {
        let cases: &[(u64, u64)] = &[(4, 20), (10, 50), (6, 200), (2, 733)];
        for &(big_m, big_n) in cases {
            let c0 = 2 * big_m * big_n + 1;
            let m_max = c0 + 2 * (big_n - 1);
            let small_primes = primes_up_to(isqrt(m_max));
            for &seg_len in &[big_n, 7, 32] {
                let mut k0 = 0u64;
                while k0 < big_n {
                    let len = seg_len.min(big_n - k0);
                    let factors = factor_segment(c0, k0, len, &small_primes);
                    assert_eq!(factors.len(), len as usize);
                    for (i, sieved) in factors.iter().enumerate() {
                        let k = k0 + i as u64;
                        let m = c0 + 2 * k;
                        let mut got = sieved.clone();
                        got.sort_unstable();
                        assert_eq!(
                            got,
                            full_factorisation(m),
                            "M={big_m} N={big_n} k={k} m={m} seg_len={seg_len}"
                        );
                    }
                    k0 += len;
                }
            }
        }
    }

    /// A hand-picked `m` with a repeated small prime factor (`3^2`) and a large prime
    /// cofactor (`9973`, well above `sqrt(m) ≈ 669.9`) that the sieve must recover as a
    /// single prime even though it never appears in `small_primes`.
    #[test]
    fn sieved_factorisation_handles_repeated_factor_and_large_cofactor() {
        let m: u64 = 3 * 3 * 5 * 9973; // = 448785, odd, sqrt ≈ 669.9
        assert!(!m.is_multiple_of(2), "m must be odd");
        let small_primes = primes_up_to(isqrt(m));
        assert!(small_primes.contains(&5));
        assert!(
            !small_primes.contains(&9973),
            "9973 should be the leftover cofactor, not sieved"
        );
        let factors = factor_segment(m, 0, 1, &small_primes);
        let mut got = factors[0].clone();
        got.sort_unstable();
        assert_eq!(got, vec![3, 5, 9973]);
    }

    /// `sum_binomials_mod` (trial division) and the sieved path must agree end-to-end for
    /// every `k < N`, given the same `(M, N)` — i.e. the sieve doesn't just factor correctly
    /// in isolation, it also feeds Algorithm 2 the right `<= k` subset (both directly and
    /// under the `k > N/2` complement trick).
    #[test]
    fn sieved_algorithm2_matches_trial_division_algorithm2() {
        let cases: &[(u64, u64)] = &[(4, 20), (10, 50), (6, 200)];
        for &(big_m, big_n) in cases {
            let c0 = 2 * big_m * big_n + 1;
            let m_max = c0 + 2 * (big_n - 1);
            let small_primes = primes_up_to(isqrt(m_max));
            let factors = factor_segment(c0, 0, big_n, &small_primes);
            for k in 0..big_n {
                let m = c0 + 2 * k;
                let expected = sum_binomials_mod(big_n, k, m);
                let got = sum_binomials_mod_sieved(big_n, k, m, &factors[k as usize]);
                assert_eq!(got, expected, "M={big_m} N={big_n} k={k} m={m}");
            }
        }
    }

    // --- digits_fallback_large_n certification (gmp only: it's the only backend with this
    // fallback — see its own docs for why the `pure` backend uses `pi_ref` there instead) ---

    /// [`certify_window`] must refuse (return `None`) when the bracket `[value, value+err]`
    /// straddles a carry inside the requested window, rather than silently picking one side.
    /// Hand-built: `value = 12499`, `err = 2` (bracket `[12499, 12501]`), window = chars
    /// `[1, 4)` out of 5 digits. `"12499"[1..4] = "249"`; `"12501"[1..4] = "250"` — different,
    /// so the true value (somewhere in the bracket, e.g. `12500`, itself a carry) can't be
    /// certified from these ends alone.
    #[cfg(feature = "gmp")]
    #[test]
    fn certify_window_refuses_across_a_carry() {
        let value = Integer::from(12499);
        let err = Integer::from(2);
        assert_eq!(certify_window(&value, &err, 5, 1, 4), None);
    }

    /// The same bracket, but with a window that doesn't touch the carry (`[0, 1)`, just the
    /// leading digit): both ends agree (`'1'`), so it must certify.
    #[cfg(feature = "gmp")]
    #[test]
    fn certify_window_accepts_when_bracket_agrees() {
        let value = Integer::from(12499);
        let err = Integer::from(2);
        assert_eq!(certify_window(&value, &err, 5, 0, 1), Some("1".to_string()));
    }

    /// A zero-width error bracket (a single exact value) always certifies, at any window.
    #[cfg(feature = "gmp")]
    #[test]
    fn certify_window_accepts_exact_value() {
        let value = Integer::from(31415);
        let err = Integer::from(0);
        assert_eq!(
            certify_window(&value, &err, 5, 1, 4),
            Some("141".to_string())
        );
    }

    /// [`digits_fallback_large_n`] is a pure function of `(n, count)` — it has no precondition
    /// tying it to large `n`, it's just not reached there in the normal `digits_fallback`
    /// flow. Calling it directly at small `n` and comparing against [`crate::pi_ref::digits`]
    /// (the exact reference used everywhere else in this crate) checks the MPFR certification
    /// path agrees with the known-correct exact path, independent of when each is actually
    /// invoked in production.
    #[cfg(feature = "gmp")]
    #[test]
    fn digits_fallback_large_n_matches_pi_ref() {
        for &n in &[0u64, 1, 100, 762, 1000, 2000, 5000] {
            for &count in &[1usize, 5, 16] {
                let got = digits_fallback_large_n(n, count);
                let want = crate::pi_ref::digits(n, count);
                assert_eq!(got, want, "n={n} count={count}");
            }
        }
    }
}
