// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Batched marker evidence on CPU or CUDA.
//!
//! Two kernels share one module and one retained context: the Yates
//! chi-squared p-value used by `signif`, and the Bayes factor with directional
//! posterior used by `triage`. Both consume the same per-marker presence
//! counts, so a caller that already staged counts for one can evaluate the
//! other without re-reading the marker table.

use rgsafemath_core::{ln_certified, ln1p_certified};
#[cfg(feature = "cuda")]
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

#[cfg(any(feature = "cuda", test))]
const CUDA_KERNEL_SOURCE: &str = r#"
    struct AssociationCounts {
        unsigned int group1;
        unsigned int group2;
    };

    struct PrevalencePrior {
        unsigned int kind;
        unsigned int padding;
        double first;
        double second;
    };

    struct BetaPrior {
        double alpha;
        double beta;
    };

    struct DirectionalModel {
        double log_prior_odds;
        double log_group1_weight;
        double log_group2_weight;
        struct PrevalencePrior posterior_linked;
        struct PrevalencePrior posterior_null;
        struct BetaPrior bayes_group1;
        struct BetaPrior bayes_group2;
        struct BetaPrior bayes_null;
    };

    // The functions from here to rsx_log_beta_binomial, and rsx_deviance to rsx_is_likelier
    // below, follow `special.rs` term by term. Their constants are written in front of this
    // source.
    __device__ double rsx_stirling_correction(double x) {
        const double terms[] = RSX_STIRLING;
        double t = 1.0 / (x * x);
        double sum = 0.0;
        for (int i = (int)(sizeof(terms) / sizeof(terms[0])) - 1; i >= 0; --i) {
            sum = sum * t + terms[i];
        }
        return sum / x;
    }

    __device__ double rsx_log1p_gap(double m) {
        double s = m / (2.0 + m);
        double square = s * s;
        double series = 0.0;
        for (int k = RSX_ATANH_TERMS - 1; k >= 0; --k) {
            series = series * square + 1.0 / (2 * k + 3);
        }
        return s * (m - 2.0 * square * series);
    }

    __device__ double rsx_ln_rising(double a, double k) {
        if (a < RSX_STIRLING_FROM) return lgamma(a + k) - lgamma(a);
        return k * (log(a + k) - 1.0)
             + (a - 0.5) * log1p(k / a)
             + (rsx_stirling_correction(a + k) - rsx_stirling_correction(a));
    }

    __device__ double rsx_ln_rising_ratio(double a, double s, double k) {
        if (k > s) {
            double other = s;
            s = k;
            k = other;
        }
        if (k == 0.0) return 0.0;
        if (a < RSX_STIRLING_FROM) return rsx_ln_rising(a, k) - rsx_ln_rising(a + s, k);
        double whole = fmin(a + s, RSX_MAX);
        double logs = k <= a
            ? (whole - 0.5) * rsx_log1p_gap(k / whole)
                - (a - 0.5) * rsx_log1p_gap(k / a)
                - 0.5 * (k / a) * (s / whole)
            : (a - 0.5) * log1p(k / a) - (whole - 0.5) * log1p(k / whole);
        double corrections = (rsx_stirling_correction(a + k) - rsx_stirling_correction(a))
            - (rsx_stirling_correction(whole + k) - rsx_stirling_correction(whole));
        return -k * log1p(s / (a + k)) + logs + corrections;
    }

    __device__ double rsx_log_beta_binomial(
        double k, double n, double alpha, double beta
    ) {
        double rest = n - k;
        if (alpha < beta) {
            double other = alpha;
            alpha = beta;
            beta = other;
            other = k;
            k = rest;
            rest = other;
        }
        return rsx_ln_rising_ratio(alpha, beta, k) + rsx_ln_rising_ratio(beta, alpha + k, rest);
    }

    __device__ double rsx_log_prevalence_marginal(
        double k, double n, struct PrevalencePrior prior
    ) {
        if (prior.kind == 0u) {
            return k * log(prior.first) + (n - k) * log1p(-prior.first);
        }
        return rsx_log_beta_binomial(k, n, prior.first, prior.second);
    }

    __device__ double rsx_logsumexp2(double a, double b) {
        double maximum = fmax(a, b);
        if (isinf(maximum)) return maximum;
        return maximum + log(exp(a - maximum) + exp(b - maximum));
    }

    __device__ double rsx_log_hypergeometric(
        unsigned long long a, unsigned long long b,
        unsigned long long c, unsigned long long d
    );

    __device__ double rsx_change(double a, double b, double length) {
        return a >= b ? -rsx_ln_rising_ratio(b, a - b, length)
                      : rsx_ln_rising_ratio(a, b - a, length);
    }

    __device__ double rsx_prior_shift(double k, double n, struct BetaPrior p) {
        return rsx_change(p.alpha, 1.0, k) + rsx_change(p.beta, 1.0, n - k)
             - rsx_change(p.alpha + p.beta, 2.0, n);
    }

    __device__ bool rsx_small_prior(struct BetaPrior p, double total) {
        double size = p.alpha + p.beta;
        return size * size <= total;
    }

    extern "C" __global__ void bayes_evidence(
        const struct AssociationCounts *counts,
        unsigned int total_group1,
        unsigned int total_group2,
        struct DirectionalModel model,
        double *bayes_factors,
        double *posteriors,
        unsigned long long length
    ) {
        unsigned long long index =
            (unsigned long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (index >= length) return;

        double n1 = (double)counts[index].group1;
        double n2 = (double)counts[index].group2;
        double t1 = (double)total_group1;
        double t2 = (double)total_group2;
        double total = t1 + t2;

        if (total > 4096.0 && rsx_small_prior(model.bayes_group1, total)
            && rsx_small_prior(model.bayes_group2, total)
            && rsx_small_prior(model.bayes_null, total)) {
            double base = log1p(total) - log1p(t1) - log1p(t2)
                - rsx_log_hypergeometric(n1, t1 - n1, n2, t2 - n2);
            bayes_factors[index] = exp(base + rsx_prior_shift(n1, t1, model.bayes_group1)
                + rsx_prior_shift(n2, t2, model.bayes_group2)
                - rsx_prior_shift(n1 + n2, total, model.bayes_null));
        } else {
            double log_alternative =
                rsx_log_beta_binomial(n1, t1, model.bayes_group1.alpha, model.bayes_group1.beta) +
                rsx_log_beta_binomial(n2, t2, model.bayes_group2.alpha, model.bayes_group2.beta);
            double log_null =
                rsx_log_beta_binomial(n1 + n2, total, model.bayes_null.alpha, model.bayes_null.beta);
            bayes_factors[index] = exp(log_alternative - log_null);
        }

        double linked_group1 =
            rsx_log_prevalence_marginal(n1 + (t2 - n2), total, model.posterior_linked);
        double linked_group2 =
            rsx_log_prevalence_marginal((t1 - n1) + n2, total, model.posterior_linked);
        double log_linked = rsx_logsumexp2(
            linked_group1 + model.log_group1_weight,
            linked_group2 + model.log_group2_weight
        );
        double log_null_prevalence =
            rsx_log_prevalence_marginal(n1 + n2, total, model.posterior_null);

        double log_odds = log_linked - log_null_prevalence + model.log_prior_odds;
        double odds = exp(-fabs(log_odds));
        posteriors[index] = (log_odds >= 0.0 ? 1.0 : odds) / (1.0 + odds);
    }

    // Markers are split across the grid's second dimension so the launch is
    // not limited to the few thousand upper-triangle entries. Products of two
    // depths are integers held exactly in binary64, so the partial sums may be
    // combined in any order without changing the result.
    extern "C" __global__ void gram_accumulate(
        const unsigned short *depths,
        unsigned int individuals,
        unsigned long long markers,
        unsigned long long markers_per_chunk,
        double *gram,
        double *mean
    ) {
        unsigned long long pair =
            (unsigned long long)blockIdx.x * blockDim.x + threadIdx.x;
        unsigned long long n = individuals;
        if (pair >= n * n) return;

        unsigned long long i = pair / n;
        unsigned long long j = pair % n;
        if (j < i) return;

        unsigned long long first = (unsigned long long)blockIdx.y * markers_per_chunk;
        if (first >= markers) return;
        unsigned long long last = first + markers_per_chunk;
        if (last > markers) last = markers;

        double total = 0.0;
        for (unsigned long long m = first; m < last; ++m) {
            const unsigned short *row = depths + m * n;
            total += (double)row[i] * (double)row[j];
        }
        if (total != 0.0) atomicAdd(&gram[i * n + j], total);

        if (i == j) {
            double sum = 0.0;
            for (unsigned long long m = first; m < last; ++m) {
                sum += (double)depths[m * n + i];
            }
            if (sum != 0.0) atomicAdd(&mean[i], sum);
        }
    }

    __device__ double rsx_deviance(double o, double e, double gap) {
        if (o == 0.0) return e;
        double m = gap / o;
        if (m >= -0.5 && m <= 1.0) return o * rsx_log1p_gap(m);
        return gap - o * log(e / o);
    }

    __device__ double rsx_ln_factorial_excess(double n) {
        if (n == 0.0) return 0.0;
        if (n < RSX_STIRLING_FROM) return lgamma(n + 1.0) - n * (log(n) - 1.0);
        return 0.5 * log(RSX_TAU * n) + rsx_stirling_correction(n);
    }

    __device__ double rsx_log_hypergeometric(
        unsigned long long a, unsigned long long b,
        unsigned long long c, unsigned long long d
    ) {
        unsigned long long total = a + b + c + d;
        if (total == 0ull) return 0.0;
        double n = (double)total;
        unsigned long long ad = a * d;
        unsigned long long bc = b * c;
        double size = (double)(ad > bc ? ad - bc : bc - ad) / n;
        double gap = ad > bc ? -size : size;
        double row1 = (double)(a + c);
        double row2 = (double)(b + d);
        double col1 = (double)(a + b);
        double col2 = (double)(c + d);
        double cells[4] = {(double)a, (double)b, (double)c, (double)d};
        double rows[4] = {row1, row2, row1, row2};
        double columns[4] = {col1, col1, col2, col2};
        double gaps[4] = {gap, -gap, -gap, gap};

        double sum = -rsx_ln_factorial_excess(n);
        sum += rsx_ln_factorial_excess(row1);
        sum += rsx_ln_factorial_excess(row2);
        sum += rsx_ln_factorial_excess(col1);
        sum += rsx_ln_factorial_excess(col2);
        for (int cell = 0; cell < 4; ++cell) {
            double expected = rows[cell] * columns[cell] / n;
            sum -= rsx_ln_factorial_excess(cells[cell])
                 + rsx_deviance(cells[cell], expected, gaps[cell]);
        }
        return sum;
    }

    // A number as the sum of a large and a small part. The intrinsics keep each product and
    // each sum below one rounded operation. Plain operators can become one fused operation,
    // and then the small part is the error of another number.
    struct RsxPair {
        double large;
        double small;
    };

    __device__ struct RsxPair rsx_pair_sum(double large, double small) {
        struct RsxPair sum;
        sum.large = __dadd_rn(large, small);
        sum.small = __dadd_rn(small, -__dadd_rn(sum.large, -large));
        return sum;
    }

    __device__ struct RsxPair rsx_exact_product(double x, double y) {
        struct RsxPair product;
        product.large = __dmul_rn(x, y);
        product.small = fma(x, y, -product.large);
        return product;
    }

    __device__ struct RsxPair rsx_multiply(struct RsxPair x, struct RsxPair y) {
        struct RsxPair product = rsx_exact_product(x.large, y.large);
        return rsx_pair_sum(
            product.large, product.small + (x.large * y.small + x.small * y.large)
        );
    }

    __device__ struct RsxPair rsx_divide(struct RsxPair x, struct RsxPair y) {
        double quotient = x.large / y.large;
        double rest = fma(-quotient, y.large, x.large) + (x.small - quotient * y.small);
        return rsx_pair_sum(quotient, rest / y.large);
    }

    __device__ bool rsx_is_likelier(
        unsigned long long grow1, unsigned long long grow2,
        unsigned long long shrink1, unsigned long long shrink2,
        unsigned long long steps
    ) {
        unsigned long long grown1 = grow1 + steps;
        unsigned long long grown2 = grow2 + steps;
        if ((grown1 == shrink1 && grown2 == shrink2)
            || (grown1 == shrink2 && grown2 == shrink1)) return false;
        struct RsxPair ratio = {1.0, 0.0};
        for (unsigned long long step = 0ull; step < steps; ++step) {
            struct RsxPair above =
                rsx_exact_product((double)(shrink1 - step), (double)(shrink2 - step));
            struct RsxPair below =
                rsx_exact_product((double)(grow1 + step + 1ull), (double)(grow2 + step + 1ull));
            ratio = rsx_divide(rsx_multiply(ratio, above), below);
        }
        return (ratio.large - 1.0) + ratio.small > RSX_TIE;
    }

    // Two-sided Fisher by the probability method: sum the hypergeometric
    // density over tables no more likely than the observed one, outwards from
    // it on each side. The walk makes this the test that gains most from the
    // device.
    extern "C" __global__ void fisher_exact_p_values(
        const struct AssociationCounts *counts,
        unsigned int total_group1,
        unsigned int total_group2,
        double *p_values,
        unsigned long long length
    ) {
        unsigned long long index =
            (unsigned long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (index >= length) return;

        unsigned int n1 = counts[index].group1;
        unsigned int n2 = counts[index].group2;
        if (n1 > total_group1 || n2 > total_group2) {
            p_values[index] = 1.0;
            return;
        }

        unsigned long long a = n1;
        unsigned long long b = total_group1 - n1;
        unsigned long long c = n2;
        unsigned long long d = total_group2 - n2;
        if (a > c || (a == c && b > d)) {
            unsigned long long first = a, second = b;
            a = c;
            b = d;
            c = first;
            d = second;
        }

        double observed = exp(rsx_log_hypergeometric(a, b, c, d));
        unsigned long long tables = 1ull + (b < c ? b : c) + (a < d ? a : d);
        if (observed * (double)tables <= 1.0e-16) {
            p_values[index] = 1.0e-16;
            return;
        }

        // `Sum2`: `lost` collects the rounding errors of `sum`
        double sum = 1.0;
        double lost = 0.0;
        for (int side = 0; side < 2; ++side) {
            unsigned long long growing1 = side == 0 ? a : b;
            unsigned long long growing2 = side == 0 ? d : c;
            unsigned long long shrinking1 = side == 0 ? b : a;
            unsigned long long shrinking2 = side == 0 ? c : d;
            double grow1 = (double)growing1;
            double grow2 = (double)growing2;
            double shrink1 = (double)shrinking1;
            double shrink2 = (double)shrinking2;
            double relative = 1.0;
            struct RsxPair wide = {1.0, 0.0};
            double steps = 0.0;
            while (shrink1 > 0.0 && shrink2 > 0.0) {
                grow1 += 1.0;
                grow2 += 1.0;
                double step = shrink1 * shrink2 / (grow1 * grow2);
                if (tables > 4096ull) {
                    wide = rsx_divide(
                        rsx_multiply(wide, rsx_exact_product(shrink1, shrink2)),
                        rsx_exact_product(grow1, grow2)
                    );
                    relative = wide.large;
                } else {
                    relative *= step;
                }
                shrink1 -= 1.0;
                shrink2 -= 1.0;
                steps += 1.0;
                double excess = relative - 1.0;
                bool counts_here = fabs(excess) <= RSX_STEP_ERROR * steps
                    ? !rsx_is_likelier(
                          growing1, growing2, shrinking1, shrinking2, (unsigned long long)steps
                      )
                    : excess < 0.0;
                if (counts_here) {
                    double next = sum + relative;
                    double added = next - sum;
                    lost += (sum - (next - added)) + (relative - added);
                    sum = next;
                    if (step < 1.0 && relative < 1.0e-17 * (1.0 - step)) break;
                }
            }
        }

        p_values[index] = fmax(fmin(observed * (sum + lost), 1.0), 1.0e-16);
    }

    // Log-likelihood-ratio test against the same one-degree chi-squared tail.
    extern "C" __global__ void g_test_p_values(
        const struct AssociationCounts *counts,
        unsigned int total_group1,
        unsigned int total_group2,
        double *p_values,
        unsigned long long length
    ) {
        unsigned long long index =
            (unsigned long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (index >= length) return;

        unsigned int n1 = counts[index].group1;
        unsigned int n2 = counts[index].group2;
        if (n1 > total_group1 || n2 > total_group2) {
            p_values[index] = 1.0;
            return;
        }

        double a = (double)n1;
        double b = (double)(total_group1 - n1);
        double c = (double)n2;
        double d = (double)(total_group2 - n2);
        double n = (double)total_group1 + (double)total_group2;
        if (n == 0.0) {
            p_values[index] = 1.0;
            return;
        }
        unsigned long long ad = (unsigned long long)n1 * (total_group2 - n2);
        unsigned long long bc = (unsigned long long)n2 * (total_group1 - n1);
        double size = (double)(ad > bc ? ad - bc : bc - ad) / n;
        double gap = ad > bc ? -size : size;
        double gaps[4] = {gap, -gap, -gap, gap};

        double row1 = a + c;
        double row2 = b + d;
        double col1 = a + b;
        double col2 = c + d;

        double observations[4] = {a, b, c, d};
        double rows[4] = {row1, row2, row1, row2};
        double columns[4] = {col1, col1, col2, col2};

        double g = 0.0;
        for (int cell = 0; cell < 4; ++cell) {
            double expected = rows[cell] * columns[cell] / n;
            g += rsx_deviance(observations[cell], expected, gaps[cell]);
        }
        g *= 2.0;

        if (isnan(g) || g <= 0.0) {
            p_values[index] = 1.0;
            return;
        }
        double p = erfc(sqrt(g / 2.0));
        p_values[index] = fmax(fmin(p, 1.0), 1.0e-16);
    }

    extern "C" __global__ void chi_squared_p_values(
        const AssociationCounts *counts,
        unsigned int total_group1,
        unsigned int total_group2,
        double *p_values,
        unsigned long long length
    ) {
        unsigned long long index =
            (unsigned long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (index >= length) return;

        unsigned long long n1 = counts[index].group1;
        unsigned long long n2 = counts[index].group2;
        unsigned long long t1 = total_group1;
        unsigned long long t2 = total_group2;
        double n = (double)(t1 + t2);
        double present = (double)(n1 + n2);
        double absent = n - present;

        if (n1 > t1 || n2 > t2 || t1 == 0 || t2 == 0 || present == 0.0 || absent == 0.0) {
            p_values[index] = 1.0;
            return;
        }

        unsigned long long ad = n1 * t2;
        unsigned long long bc = n2 * t1;
        double difference = (double)(ad > bc ? ad - bc : bc - ad);
        double yates = fmax(difference - n / 2.0, 0.0);
        double chi_squared = n * yates * yates /
            ((double)t1 * (double)t2 * present * absent);
        double p = chi_squared > 0.0 ? erfc(sqrt(chi_squared / 2.0)) : 1.0;
        p_values[index] = fmax(fmin(p, 1.0), 1.0e-16);
    }
"#;

/// Constants of the kernels, as binary64 numbers that `special.rs` uses as well.
#[cfg(any(feature = "cuda", test))]
fn cuda_constants() -> String {
    use crate::special::{ATANH_TERMS, STEP_ERROR, STIRLING, STIRLING_FROM, TIE};

    let stirling = STIRLING.map(|term| format!("{term:?}")).join(", ");
    format!(
        "#define RSX_STIRLING {{{stirling}}}\n\
         #define RSX_STIRLING_FROM {STIRLING_FROM:?}\n\
         #define RSX_ATANH_TERMS {ATANH_TERMS}\n\
         #define RSX_STEP_ERROR {STEP_ERROR:?}\n\
         #define RSX_TIE {TIE:?}\n\
         #define RSX_MAX {:?}\n\
         #define RSX_TAU {:?}\n",
        f64::MAX,
        std::f64::consts::TAU
    )
}

#[cfg(feature = "cuda")]
struct CachedCudaModule {
    context: std::sync::Arc<cudarc::driver::CudaContext>,
    chi_squared: cudarc::driver::CudaFunction,
    fisher_exact: cudarc::driver::CudaFunction,
    g_test: cudarc::driver::CudaFunction,
    bayes_evidence: cudarc::driver::CudaFunction,
    gram_accumulate: cudarc::driver::CudaFunction,
}

#[cfg(feature = "cuda")]
static CUDA_MODULE: OnceLock<CachedCudaModule> = OnceLock::new();

#[cfg(feature = "cuda")]
static CUDA_PINNED_RESULTS: Mutex<Vec<cudarc::driver::PinnedHostSlice<f64>>> =
    Mutex::new(Vec::new());

/// Page-locked host buffer borrowed from the process-wide CUDA pool.
#[cfg(feature = "cuda")]
#[derive(Debug)]
pub struct PooledPinnedResult {
    values: Option<cudarc::driver::PinnedHostSlice<f64>>,
    len: usize,
}

#[cfg(feature = "cuda")]
impl PooledPinnedResult {
    const RETURNED: &str = "the page-locked buffer of this CUDA result is back in the pool";

    fn acquire(
        context: &std::sync::Arc<cudarc::driver::CudaContext>,
        len: usize,
    ) -> Result<(Self, bool), Box<dyn std::error::Error>> {
        let mut pool = CUDA_PINNED_RESULTS
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(index) = pool.iter().position(|values| values.len() >= len) {
            let values = pool.swap_remove(index);
            return Ok((
                Self {
                    values: Some(values),
                    len,
                },
                true,
            ));
        }
        drop(pool);

        let values = unsafe { context.alloc_pinned::<f64>(len)? };
        Ok((
            Self {
                values: Some(values),
                len,
            },
            false,
        ))
    }

    fn try_as_mut_slice(&mut self) -> Result<&mut [f64], Box<dyn std::error::Error>> {
        let values = self.values.as_mut().ok_or(Self::RETURNED)?;
        Ok(&mut values.as_mut_slice()?[..self.len])
    }

    fn try_as_slice(&self) -> Result<&[f64], Box<dyn std::error::Error>> {
        let values = self.values.as_ref().ok_or(Self::RETURNED)?;
        Ok(&values.as_slice()?[..self.len])
    }
}

#[cfg(feature = "cuda")]
impl Drop for PooledPinnedResult {
    fn drop(&mut self) {
        let Some(values) = self.values.take() else {
            return;
        };
        let mut pool = CUDA_PINNED_RESULTS
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if pool.iter().all(|cached| cached.len() < values.len()) {
            pool.clear();
            pool.push(values);
        }
    }
}

#[cfg(feature = "cuda")]
fn cuda_module() -> Result<(&'static CachedCudaModule, f64), Box<dyn std::error::Error>> {
    use cudarc::driver::CudaContext;
    use cudarc::nvrtc::compile_ptx_with_opts;

    if let Some(module) = CUDA_MODULE.get() {
        return Ok((module, 0.0));
    }

    let started = Instant::now();
    let context = CudaContext::new(0)?;

    // Compile for the device that will run it. The Gram kernel adds doubles
    // atomically, which needs compute capability 6.0 or later, and nvrtc's
    // default target is older than that on some toolkits.
    let (major, minor) = context.compute_capability()?;
    let architecture: &'static str = Box::leak(format!("compute_{major}{minor}").into_boxed_str());
    let ptx = compile_ptx_with_opts(
        cuda_constants() + CUDA_KERNEL_SOURCE,
        cudarc::nvrtc::CompileOptions {
            arch: Some(architecture),
            ..Default::default()
        },
    )?;
    let module = context.load_module(ptx)?;
    let chi_squared = module.load_function("chi_squared_p_values")?;
    let fisher_exact = module.load_function("fisher_exact_p_values")?;
    let g_test = module.load_function("g_test_p_values")?;
    let bayes_evidence = module.load_function("bayes_evidence")?;
    let gram_accumulate = module.load_function("gram_accumulate")?;
    let module = CUDA_MODULE.get_or_init(|| CachedCudaModule {
        context,
        chi_squared,
        fisher_exact,
        g_test,
        bayes_evidence,
        gram_accumulate,
    });

    Ok((module, started.elapsed().as_secs_f64()))
}

/// Marker-presence counts for the two groups under comparison.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AssociationCounts {
    /// First group name. Empty means the caller has not chosen one yet.
    pub group1: u32,
    /// Second group name. Empty means the caller has not chosen one yet.
    pub group2: u32,
}

#[cfg(feature = "cuda")]
unsafe impl cudarc::driver::DeviceRepr for AssociationCounts {}

/// One prevalence prior in the flat form the kernel reads.
///
/// `kind` 0 carries a fixed probability in `first`; kind 1 carries Beta shapes
/// in `first` and `second`.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DevicePrevalencePrior {
    kind: u32,
    padding: u32,
    first: f64,
    second: f64,
}

impl From<crate::stats::PrevalencePrior> for DevicePrevalencePrior {
    fn from(prior: crate::stats::PrevalencePrior) -> Self {
        match prior {
            crate::stats::PrevalencePrior::Fixed { probability } => Self {
                kind: 0,
                padding: 0,
                first: probability,
                second: 0.0,
            },
            crate::stats::PrevalencePrior::Beta(beta) => Self {
                kind: 1,
                padding: 0,
                first: beta.alpha,
                second: beta.beta,
            },
        }
    }
}

/// Beta shapes for one Bayes-factor hypothesis.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeviceBetaPrior {
    alpha: f64,
    beta: f64,
}

impl From<crate::stats::BetaPrior> for DeviceBetaPrior {
    fn from(prior: crate::stats::BetaPrior) -> Self {
        Self {
            alpha: prior.alpha,
            beta: prior.beta,
        }
    }
}

/// The directional model as the kernel consumes it.
///
/// The three logarithms are taken on the host from the same expressions the
/// scalar path uses, so the device never recomputes a value that would drift
/// from the CPU result.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeviceDirectionalModel {
    log_prior_odds: f64,
    log_group1_weight: f64,
    log_group2_weight: f64,
    posterior_linked: DevicePrevalencePrior,
    posterior_null: DevicePrevalencePrior,
    bayes_group1: DeviceBetaPrior,
    bayes_group2: DeviceBetaPrior,
    bayes_null: DeviceBetaPrior,
}

impl From<&crate::stats::DirectionalModel> for DeviceDirectionalModel {
    fn from(model: &crate::stats::DirectionalModel) -> Self {
        Self {
            log_prior_odds: ln_certified(model.linkage_prior)
                - ln1p_certified(-model.linkage_prior),
            log_group1_weight: ln_certified(model.group1_linked_weight),
            log_group2_weight: ln1p_certified(-model.group1_linked_weight),
            posterior_linked: model.posterior.linked.into(),
            posterior_null: model.posterior.null.into(),
            bayes_group1: model.bayes_factor.alternative_group1.into(),
            bayes_group2: model.bayes_factor.alternative_group2.into(),
            bayes_null: model.bayes_factor.null.into(),
        }
    }
}

#[cfg(feature = "cuda")]
unsafe impl cudarc::driver::DeviceRepr for DeviceDirectionalModel {}

/// Execution backend for batched association tests and Gram accumulation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PValueBackend {
    /// Evaluate the batch on the host. This is the default.
    #[default]
    Cpu,
    /// Evaluate the batch with the CUDA kernels. Requires the `cuda` feature.
    Cuda,
}

impl PValueBackend {
    /// Parse a backend name from the CLI or a run profile.
    ///
    /// Accepted values are `cpu` and `cuda` (alias `gpu`). Selecting `cuda`
    /// on a build without the `cuda` feature returns an error at execution.
    pub fn parse_str(value: &str) -> Result<Self, String> {
        match value.to_ascii_lowercase().as_str() {
            "cpu" => Ok(Self::Cpu),
            "cuda" | "gpu" => Ok(Self::Cuda),
            _ => Err(format!(
                "backend '{value}' is not recognized. Accepted values: cpu, cuda (alias: gpu)"
            )),
        }
    }

    /// Stable token written into logs and profiles (`cpu` or `cuda`).
    pub const fn name(self) -> &'static str {
        match self {
            Self::Cpu => "cpu",
            Self::Cuda => "cuda",
        }
    }
}

/// Timing and transfer accounting for one batch evaluation.
#[derive(Debug, Clone)]
pub struct BatchMetrics {
    /// Execution backend: `cpu` or `cuda`.
    pub backend: PValueBackend,
    /// Device name reported for this batch.
    pub device: String,
    /// Number of markers in the batch.
    pub markers: usize,
    /// Bytes copied to the device.
    pub host_to_device_bytes: usize,
    /// Bytes copied back to the host.
    pub device_to_host_bytes: usize,
    /// Seconds spent preparing the device before the batch.
    pub setup_seconds: f64,
    /// Seconds spent copying inputs to the device.
    pub host_to_device_seconds: f64,
    /// Seconds spent in the kernel or the host loop.
    pub kernel_seconds: f64,
    /// Seconds spent copying results back.
    pub device_to_host_seconds: f64,
    /// Seconds from the start of the batch to the returned buffer.
    pub total_seconds: f64,
    /// Whether the page-locked result buffer was taken from the pool.
    pub output_buffer_reused: bool,
    /// Bytes of host staging memory used for the transfer.
    pub host_staging_bytes: usize,
}

/// Host storage for computed p-values.
#[derive(Debug)]
pub enum PValueBuffer {
    /// P-values owned by an ordinary `Vec`.
    Owned(Vec<f64>),
    /// P-values in page-locked memory from the CUDA pool.
    #[cfg(feature = "cuda")]
    PageLocked(PooledPinnedResult),
}

impl PValueBuffer {
    /// Borrow the p-values. Returns an error if the buffer cannot be viewed as a slice.
    pub fn try_as_slice(&self) -> Result<&[f64], Box<dyn std::error::Error>> {
        match self {
            Self::Owned(values) => Ok(values),
            #[cfg(feature = "cuda")]
            Self::PageLocked(values) => values.try_as_slice(),
        }
    }

    /// Whether this buffer is page-locked host memory.
    pub fn is_page_locked(&self) -> bool {
        match self {
            Self::Owned(_) => false,
            #[cfg(feature = "cuda")]
            Self::PageLocked(_) => true,
        }
    }

    fn into_vec(self) -> Result<Vec<f64>, Box<dyn std::error::Error>> {
        match self {
            Self::Owned(values) => Ok(values),
            #[cfg(feature = "cuda")]
            Self::PageLocked(values) => Ok(values.try_as_slice()?.to_vec()),
        }
    }
}

/// P-values and backend measurements for one batch.
#[derive(Debug)]
pub struct BatchResult {
    /// One p-value per marker in the batch.
    pub p_values: PValueBuffer,
    /// Timing and transfer sizes for this batch.
    pub metrics: BatchMetrics,
}

/// Chi-square p-value for each count pair.
pub fn compute_chi_squared_batch(
    backend: PValueBackend,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
) -> Result<Vec<f64>, Box<dyn std::error::Error>> {
    compute_chi_squared_batch_with_metrics(backend, counts, total_group1, total_group2)?
        .p_values
        .into_vec()
}

/// Chi-square p-values and timing for the batch.
pub fn compute_chi_squared_batch_with_metrics(
    backend: PValueBackend,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
) -> Result<BatchResult, Box<dyn std::error::Error>> {
    compute_p_batch_with_metrics(
        backend,
        crate::test_method::TestMethod::ChiSquared,
        counts,
        total_group1,
        total_group2,
    )
}

/// Batched p-values for any supported association test.
pub fn compute_p_batch(
    backend: PValueBackend,
    test: crate::test_method::TestMethod,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
) -> Result<Vec<f64>, Box<dyn std::error::Error>> {
    compute_p_batch_with_metrics(backend, test, counts, total_group1, total_group2)?
        .p_values
        .into_vec()
}

/// P-values and timing for the batch.
pub fn compute_p_batch_with_metrics(
    backend: PValueBackend,
    test: crate::test_method::TestMethod,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
) -> Result<BatchResult, Box<dyn std::error::Error>> {
    match backend {
        PValueBackend::Cpu => Ok(compute_cpu(test, counts, total_group1, total_group2)),
        PValueBackend::Cuda => compute_cuda(test, counts, total_group1, total_group2),
    }
}

fn compute_cpu(
    test: crate::test_method::TestMethod,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
) -> BatchResult {
    use crate::test_method::TestMethod;

    let started = Instant::now();
    let rows = total_group1 as usize + 1;
    let cols = total_group2 as usize + 1;
    let cells = rows.saturating_mul(cols);

    // Lazy-populated lattice: evaluates each distinct observed (g1, g2) cell at
    // most once, avoiding wasted precomputation on small batches while staying
    // bit-for-bit identical to scalar evaluation.
    let p_values: Vec<f64> = if counts.len() > 32 && cells <= 250_000 {
        let mut cache = vec![f64::NAN; cells];
        let mut out = Vec::with_capacity(counts.len());
        match test {
            TestMethod::ChiSquared => {
                for entry in counts {
                    if entry.group1 <= total_group1 && entry.group2 <= total_group2 {
                        let idx = entry.group1 as usize * cols + entry.group2 as usize;
                        let mut v = cache[idx];
                        if v.is_nan() {
                            v = crate::stats::p_association(
                                entry.group1,
                                entry.group2,
                                total_group1,
                                total_group2,
                            );
                            cache[idx] = v;
                        }
                        out.push(v);
                    } else {
                        out.push(crate::stats::p_association(
                            entry.group1,
                            entry.group2,
                            total_group1,
                            total_group2,
                        ));
                    }
                }
            }
            TestMethod::Fisher => {
                for entry in counts {
                    if entry.group1 <= total_group1 && entry.group2 <= total_group2 {
                        let idx = entry.group1 as usize * cols + entry.group2 as usize;
                        let mut v = cache[idx];
                        if v.is_nan() {
                            v = crate::stats::fisher_exact(
                                entry.group1,
                                entry.group2,
                                total_group1,
                                total_group2,
                            );
                            cache[idx] = v;
                        }
                        out.push(v);
                    } else {
                        out.push(crate::stats::fisher_exact(
                            entry.group1,
                            entry.group2,
                            total_group1,
                            total_group2,
                        ));
                    }
                }
            }
            TestMethod::GTest => {
                for entry in counts {
                    if entry.group1 <= total_group1 && entry.group2 <= total_group2 {
                        let idx = entry.group1 as usize * cols + entry.group2 as usize;
                        let mut v = cache[idx];
                        if v.is_nan() {
                            v = crate::stats::g_test(
                                entry.group1,
                                entry.group2,
                                total_group1,
                                total_group2,
                            );
                            cache[idx] = v;
                        }
                        out.push(v);
                    } else {
                        out.push(crate::stats::g_test(
                            entry.group1,
                            entry.group2,
                            total_group1,
                            total_group2,
                        ));
                    }
                }
            }
        }
        out
    } else {
        // Select the test once rather than per marker.
        match test {
            TestMethod::ChiSquared => counts
                .iter()
                .map(|counts| {
                    crate::stats::p_association(
                        counts.group1,
                        counts.group2,
                        total_group1,
                        total_group2,
                    )
                })
                .collect(),
            TestMethod::Fisher => counts
                .iter()
                .map(|counts| {
                    crate::stats::fisher_exact(
                        counts.group1,
                        counts.group2,
                        total_group1,
                        total_group2,
                    )
                })
                .collect(),
            TestMethod::GTest => counts
                .iter()
                .map(|counts| {
                    crate::stats::g_test(counts.group1, counts.group2, total_group1, total_group2)
                })
                .collect(),
        }
    };
    let total_seconds = started.elapsed().as_secs_f64();
    BatchResult {
        p_values: PValueBuffer::Owned(p_values),
        metrics: BatchMetrics {
            backend: PValueBackend::Cpu,
            device: "host".to_string(),
            markers: counts.len(),
            host_to_device_bytes: 0,
            device_to_host_bytes: 0,
            setup_seconds: 0.0,
            host_to_device_seconds: 0.0,
            kernel_seconds: total_seconds,
            device_to_host_seconds: 0.0,
            total_seconds,
            output_buffer_reused: false,
            host_staging_bytes: 0,
        },
    }
}

#[cfg(not(feature = "cuda"))]
fn compute_cuda(
    _test: crate::test_method::TestMethod,
    _counts: &[AssociationCounts],
    _total_group1: u32,
    _total_group2: u32,
) -> Result<BatchResult, Box<dyn std::error::Error>> {
    Err(std::io::Error::new(
        std::io::ErrorKind::Unsupported,
        "backend cuda was requested, but this build does not include the cuda feature. Rebuild with `cargo build -p rsx-cli --release --features cuda`, or pass --backend cpu",
    )
    .into())
}

#[cfg(feature = "cuda")]
fn compute_cuda(
    test: crate::test_method::TestMethod,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
) -> Result<BatchResult, Box<dyn std::error::Error>> {
    use cudarc::driver::PushKernelArg;

    let total_started = Instant::now();
    let (module, setup_seconds) = cuda_module()?;
    let kernel = match test {
        crate::test_method::TestMethod::ChiSquared => &module.chi_squared,
        crate::test_method::TestMethod::Fisher => &module.fisher_exact,
        crate::test_method::TestMethod::GTest => &module.g_test,
    };
    let context = &module.context;
    let device = context.name()?;
    let stream = context.default_stream();

    if counts.is_empty() {
        return Ok(BatchResult {
            p_values: PValueBuffer::Owned(Vec::new()),
            metrics: BatchMetrics {
                backend: PValueBackend::Cuda,
                device,
                markers: 0,
                host_to_device_bytes: 0,
                device_to_host_bytes: 0,
                setup_seconds,
                host_to_device_seconds: 0.0,
                kernel_seconds: 0.0,
                device_to_host_seconds: 0.0,
                total_seconds: total_started.elapsed().as_secs_f64(),
                output_buffer_reused: false,
                host_staging_bytes: 0,
            },
        });
    }

    let host_to_device_bytes = std::mem::size_of_val(counts);
    let device_to_host_bytes = counts.len() * std::mem::size_of::<f64>();

    let transfer_started = Instant::now();
    let device_counts = stream.clone_htod(counts)?;
    let mut device_p_values = stream.alloc_zeros::<f64>(counts.len())?;
    stream.synchronize()?;
    let host_to_device_seconds = transfer_started.elapsed().as_secs_f64();

    let kernel_started = Instant::now();
    let length = counts.len() as u64;
    let config = marker_launch_config(counts.len());
    unsafe {
        stream
            .launch_builder(kernel)
            .arg(&device_counts)
            .arg(&total_group1)
            .arg(&total_group2)
            .arg(&mut device_p_values)
            .arg(&length)
            .launch(config)?;
    }
    stream.synchronize()?;
    let kernel_seconds = kernel_started.elapsed().as_secs_f64();

    let return_started = Instant::now();
    let (mut p_values, output_buffer_reused) = PooledPinnedResult::acquire(context, counts.len())?;
    stream.memcpy_dtoh(&device_p_values, p_values.try_as_mut_slice()?)?;
    stream.synchronize()?;
    let device_to_host_seconds = return_started.elapsed().as_secs_f64();
    let total_seconds = total_started.elapsed().as_secs_f64();

    log::info!(
        "pvalue backend=cuda device={device:?} markers={} h2d_bytes={} d2h_bytes={} setup_s={setup_seconds:.9} h2d_s={host_to_device_seconds:.9} kernel_s={kernel_seconds:.9} d2h_s={device_to_host_seconds:.9} total_s={total_seconds:.9}",
        counts.len(),
        host_to_device_bytes,
        device_to_host_bytes,
    );

    Ok(BatchResult {
        p_values: PValueBuffer::PageLocked(p_values),
        metrics: BatchMetrics {
            backend: PValueBackend::Cuda,
            device,
            markers: counts.len(),
            host_to_device_bytes,
            device_to_host_bytes,
            setup_seconds,
            host_to_device_seconds,
            kernel_seconds,
            device_to_host_seconds,
            total_seconds,
            output_buffer_reused,
            host_staging_bytes: 0,
        },
    })
}

#[cfg(feature = "cuda")]
/// Threads per block for the per-marker kernels.
///
/// The Fisher tail walk needs enough registers that a full 1024-thread block
/// is refused with CUDA_ERROR_LAUNCH_OUT_OF_RESOURCES, so every per-marker
/// kernel launches at a width all three of them can occupy.
const MARKER_KERNEL_BLOCK: u32 = 256;

#[cfg(feature = "cuda")]
fn marker_launch_config(elements: usize) -> cudarc::driver::LaunchConfig {
    cudarc::driver::LaunchConfig {
        grid_dim: ((elements as u32).div_ceil(MARKER_KERNEL_BLOCK).max(1), 1, 1),
        block_dim: (MARKER_KERNEL_BLOCK, 1, 1),
        shared_mem_bytes: 0,
    }
}

/// Per-marker Bayes factors and directional posteriors with backend timings.
#[derive(Debug)]
pub struct BayesEvidenceResult {
    /// One Bayes factor per marker in the batch.
    pub bayes_factors: Vec<f64>,
    /// One posterior probability per marker in the batch.
    pub posteriors: Vec<f64>,
    /// Timing and transfer sizes for this batch.
    pub metrics: BatchMetrics,
}

/// Evaluate the Bayes factor and directional posterior for a batch of markers.
///
/// A model outside its domain or a marker count above its group total
/// returns an error before the batch reaches either backend.
pub fn compute_bayes_evidence_batch(
    backend: PValueBackend,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
    model: &crate::stats::DirectionalModel,
) -> Result<(Vec<f64>, Vec<f64>), Box<dyn std::error::Error>> {
    let result = compute_bayes_evidence_batch_with_metrics(
        backend,
        counts,
        total_group1,
        total_group2,
        model,
    )?;
    Ok((result.bayes_factors, result.posteriors))
}

/// Bayes factors, posteriors, and timing for the batch.
pub fn compute_bayes_evidence_batch_with_metrics(
    backend: PValueBackend,
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
    model: &crate::stats::DirectionalModel,
) -> Result<BayesEvidenceResult, Box<dyn std::error::Error>> {
    model.validate()?;
    if let Some((index, entry)) = counts
        .iter()
        .enumerate()
        .find(|(_, entry)| entry.group1 > total_group1 || entry.group2 > total_group2)
    {
        return Err(format!(
            "marker {}: counts ({}, {}) exceed group totals ({total_group1}, {total_group2})",
            index + 1,
            entry.group1,
            entry.group2,
        )
        .into());
    }
    match backend {
        PValueBackend::Cpu => Ok(bayes_evidence_cpu(
            counts,
            total_group1,
            total_group2,
            model,
        )),
        PValueBackend::Cuda => bayes_evidence_cuda(counts, total_group1, total_group2, model),
    }
}

fn bayes_evidence_cpu(
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
    model: &crate::stats::DirectionalModel,
) -> BayesEvidenceResult {
    let started = Instant::now();
    let mut bayes_factors = Vec::with_capacity(counts.len());
    let mut posteriors = Vec::with_capacity(counts.len());
    let rows = total_group1 as usize + 1;
    let cols = total_group2 as usize + 1;
    let cells = rows.saturating_mul(cols);

    if counts.len() > 32 && cells <= 250_000 {
        let mut cache = vec![(f64::NAN, f64::NAN); cells];
        for entry in counts {
            let idx = entry.group1 as usize * cols + entry.group2 as usize;
            let (mut bf, mut post) = cache[idx];
            if bf.is_nan() {
                bf = crate::stats::bayes_factor_2x2_with_validated_model(
                    entry.group1,
                    entry.group2,
                    total_group1,
                    total_group2,
                    &model.bayes_factor,
                );
                post = crate::stats::posterior_sex_linked_with_model(
                    entry.group1,
                    entry.group2,
                    total_group1,
                    total_group2,
                    model,
                );
                cache[idx] = (bf, post);
            }
            bayes_factors.push(bf);
            posteriors.push(post);
        }
    } else {
        for entry in counts {
            bayes_factors.push(crate::stats::bayes_factor_2x2_with_validated_model(
                entry.group1,
                entry.group2,
                total_group1,
                total_group2,
                &model.bayes_factor,
            ));
            posteriors.push(crate::stats::posterior_sex_linked_with_model(
                entry.group1,
                entry.group2,
                total_group1,
                total_group2,
                model,
            ));
        }
    }
    let total_seconds = started.elapsed().as_secs_f64();
    BayesEvidenceResult {
        bayes_factors,
        posteriors,
        metrics: BatchMetrics {
            backend: PValueBackend::Cpu,
            device: "host".to_string(),
            markers: counts.len(),
            host_to_device_bytes: 0,
            device_to_host_bytes: 0,
            setup_seconds: 0.0,
            host_to_device_seconds: 0.0,
            kernel_seconds: total_seconds,
            device_to_host_seconds: 0.0,
            total_seconds,
            output_buffer_reused: false,
            host_staging_bytes: 0,
        },
    }
}

#[cfg(not(feature = "cuda"))]
fn bayes_evidence_cuda(
    _counts: &[AssociationCounts],
    _total_group1: u32,
    _total_group2: u32,
    _model: &crate::stats::DirectionalModel,
) -> Result<BayesEvidenceResult, Box<dyn std::error::Error>> {
    Err(std::io::Error::new(
        std::io::ErrorKind::Unsupported,
        "backend cuda was requested, but this build does not include the cuda feature. Rebuild with `cargo build -p rsx-cli --release --features cuda`, or pass --backend cpu",
    )
    .into())
}

#[cfg(feature = "cuda")]
fn bayes_evidence_cuda(
    counts: &[AssociationCounts],
    total_group1: u32,
    total_group2: u32,
    model: &crate::stats::DirectionalModel,
) -> Result<BayesEvidenceResult, Box<dyn std::error::Error>> {
    use cudarc::driver::PushKernelArg;

    let total_started = Instant::now();
    let (module, setup_seconds) = cuda_module()?;
    let context = &module.context;
    let device = context.name()?;
    let stream = context.default_stream();

    if counts.is_empty() {
        return Ok(BayesEvidenceResult {
            bayes_factors: Vec::new(),
            posteriors: Vec::new(),
            metrics: BatchMetrics {
                backend: PValueBackend::Cuda,
                device,
                markers: 0,
                host_to_device_bytes: 0,
                device_to_host_bytes: 0,
                setup_seconds,
                host_to_device_seconds: 0.0,
                kernel_seconds: 0.0,
                device_to_host_seconds: 0.0,
                total_seconds: total_started.elapsed().as_secs_f64(),
                output_buffer_reused: false,
                host_staging_bytes: 0,
            },
        });
    }

    let device_model = DeviceDirectionalModel::from(model);
    let host_to_device_bytes =
        std::mem::size_of_val(counts) + std::mem::size_of::<DeviceDirectionalModel>();
    let device_to_host_bytes = 2 * counts.len() * std::mem::size_of::<f64>();

    let transfer_started = Instant::now();
    let device_counts = stream.clone_htod(counts)?;
    let mut device_bayes_factors = stream.alloc_zeros::<f64>(counts.len())?;
    let mut device_posteriors = stream.alloc_zeros::<f64>(counts.len())?;
    stream.synchronize()?;
    let host_to_device_seconds = transfer_started.elapsed().as_secs_f64();

    let kernel_started = Instant::now();
    let length = counts.len() as u64;
    let config = marker_launch_config(counts.len());
    unsafe {
        stream
            .launch_builder(&module.bayes_evidence)
            .arg(&device_counts)
            .arg(&total_group1)
            .arg(&total_group2)
            .arg(&device_model)
            .arg(&mut device_bayes_factors)
            .arg(&mut device_posteriors)
            .arg(&length)
            .launch(config)?;
    }
    stream.synchronize()?;
    let kernel_seconds = kernel_started.elapsed().as_secs_f64();

    let return_started = Instant::now();
    let bayes_factors = stream.clone_dtoh(&device_bayes_factors)?;
    let posteriors = stream.clone_dtoh(&device_posteriors)?;
    stream.synchronize()?;
    let device_to_host_seconds = return_started.elapsed().as_secs_f64();
    let total_seconds = total_started.elapsed().as_secs_f64();

    log::info!(
        "bayes backend=cuda device={device:?} markers={} h2d_bytes={host_to_device_bytes} d2h_bytes={device_to_host_bytes} setup_s={setup_seconds:.9} h2d_s={host_to_device_seconds:.9} kernel_s={kernel_seconds:.9} d2h_s={device_to_host_seconds:.9} total_s={total_seconds:.9}",
        counts.len(),
    );

    Ok(BayesEvidenceResult {
        bayes_factors,
        posteriors,
        metrics: BatchMetrics {
            backend: PValueBackend::Cuda,
            device,
            markers: counts.len(),
            host_to_device_bytes,
            device_to_host_bytes,
            setup_seconds,
            host_to_device_seconds,
            kernel_seconds,
            device_to_host_seconds,
            total_seconds,
            output_buffer_reused: false,
            host_staging_bytes: 0,
        },
    })
}

/// Upper-triangle Gram matrix, per-individual depth sums, and marker count.
pub type GramTotals = (Vec<f64>, Vec<f64>, u64);

/// Streaming accumulation of the marker-by-individual Gram matrix.
///
/// Markers arrive one at a time but the device wants many, so the host fills a
/// tile and hands whole tiles over. The CPU variant applies the same rank-1
/// update directly, which keeps PCA on one code path.
pub struct GramAccumulator {
    backend: PValueBackend,
    individuals: usize,
    tile_markers: usize,
    tile: Vec<u16>,
    gram: Vec<f64>,
    mean: Vec<f64>,
    markers: u64,
    #[cfg(feature = "cuda")]
    device: Option<CudaGramState>,
}

#[cfg(feature = "cuda")]
struct CudaGramState {
    gram: cudarc::driver::CudaSlice<f64>,
    mean: cudarc::driver::CudaSlice<f64>,
}

impl GramAccumulator {
    /// Markers per device transfer. Sized so one tile stays a few megabytes for
    /// realistic individual counts.
    const DEFAULT_TILE_MARKERS: usize = 262_144;
    /// Markers each thread walks before the grid adds another chunk.
    #[cfg(feature = "cuda")]
    const MARKERS_PER_CHUNK: u64 = 512;
    #[cfg(feature = "cuda")]
    const NO_DEVICE_STATE: &str = "the Gram accumulator has no matrix on the CUDA device";

    /// Create an empty Gram accumulator for `individuals` columns.
    pub fn new(
        backend: PValueBackend,
        individuals: usize,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        let mut accumulator = Self {
            backend,
            individuals,
            tile_markers: Self::DEFAULT_TILE_MARKERS,
            tile: Vec::new(),
            gram: vec![0.0; individuals * individuals],
            mean: vec![0.0; individuals],
            markers: 0,
            #[cfg(feature = "cuda")]
            device: None,
        };
        if backend == PValueBackend::Cuda {
            accumulator.prepare_device()?;
        }
        Ok(accumulator)
    }

    #[cfg(feature = "cuda")]
    fn prepare_device(&mut self) -> Result<(), Box<dyn std::error::Error>> {
        let (module, _) = cuda_module()?;
        let stream = module.context.default_stream();
        self.device = Some(CudaGramState {
            gram: stream.alloc_zeros::<f64>(self.individuals * self.individuals)?,
            mean: stream.alloc_zeros::<f64>(self.individuals)?,
        });
        self.tile.reserve(self.tile_markers * self.individuals);
        Ok(())
    }

    #[cfg(not(feature = "cuda"))]
    fn prepare_device(&mut self) -> Result<(), Box<dyn std::error::Error>> {
        Err(std::io::Error::new(
            std::io::ErrorKind::Unsupported,
            "backend cuda was requested, but this build does not include the cuda feature. Rebuild with `cargo build -p rsx-cli --release --features cuda`, or pass --backend cpu",
        )
        .into())
    }

    /// Fold one marker's per-individual depths into the accumulation.
    pub fn push(&mut self, depths: &[u16]) -> Result<(), Box<dyn std::error::Error>> {
        debug_assert_eq!(depths.len(), self.individuals);
        self.markers += 1;
        match self.backend {
            PValueBackend::Cpu => {
                let n = self.individuals;
                for (i, &di) in depths.iter().enumerate() {
                    let xi = f64::from(di);
                    self.mean[i] += xi;
                    let base = i * n;
                    for (j, &dj) in depths.iter().enumerate().skip(i) {
                        self.gram[base + j] += xi * f64::from(dj);
                    }
                }
                Ok(())
            }
            PValueBackend::Cuda => {
                self.tile.extend_from_slice(depths);
                if self.tile.len() >= self.tile_markers * self.individuals {
                    self.flush()?;
                }
                Ok(())
            }
        }
    }

    #[cfg(feature = "cuda")]
    fn flush(&mut self) -> Result<(), Box<dyn std::error::Error>> {
        use cudarc::driver::{LaunchConfig, PushKernelArg};

        if self.tile.is_empty() {
            return Ok(());
        }
        let (module, _) = cuda_module()?;
        let stream = module.context.default_stream();
        let state = self.device.as_mut().ok_or(Self::NO_DEVICE_STATE)?;

        let markers = (self.tile.len() / self.individuals) as u64;
        let device_tile = stream.clone_htod(&self.tile)?;
        let individuals = self.individuals as u32;
        let pairs = (self.individuals * self.individuals) as u32;

        // Spread the tile over enough chunks to fill the device: the pair count
        // alone is only a few thousand threads.
        let block = 128u32;
        let chunks = markers.div_ceil(Self::MARKERS_PER_CHUNK).max(1);
        let markers_per_chunk = markers.div_ceil(chunks).max(1);
        let config = LaunchConfig {
            grid_dim: (pairs.div_ceil(block), chunks as u32, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: 0,
        };
        unsafe {
            stream
                .launch_builder(&module.gram_accumulate)
                .arg(&device_tile)
                .arg(&individuals)
                .arg(&markers)
                .arg(&markers_per_chunk)
                .arg(&mut state.gram)
                .arg(&mut state.mean)
                .launch(config)?;
        }
        stream.synchronize()?;
        self.tile.clear();
        Ok(())
    }

    #[cfg(not(feature = "cuda"))]
    fn flush(&mut self) -> Result<(), Box<dyn std::error::Error>> {
        Ok(())
    }

    /// Upper-triangle Gram, per-individual sums, and the marker count.
    pub fn finish(mut self) -> Result<GramTotals, Box<dyn std::error::Error>> {
        if self.backend == PValueBackend::Cuda {
            self.flush()?;
            #[cfg(feature = "cuda")]
            {
                let (module, _) = cuda_module()?;
                let stream = module.context.default_stream();
                let state = self.device.as_ref().ok_or(Self::NO_DEVICE_STATE)?;
                self.gram = stream.clone_dtoh(&state.gram)?;
                self.mean = stream.clone_dtoh(&state.mean)?;
            }
        }
        Ok((self.gram, self.mean, self.markers))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::special::{ATANH_TERMS, STEP_ERROR, STIRLING, STIRLING_FROM, TIE};

    #[test]
    fn kernels_read_the_constants_of_the_host() {
        let text = cuda_constants();
        let constants: std::collections::HashMap<&str, &str> = text
            .lines()
            .map(|line| {
                let (name, value) = line
                    .strip_prefix("#define ")
                    .unwrap()
                    .split_once(' ')
                    .unwrap();
                (name, value)
            })
            .collect();
        let numbers = |name: &str| -> Vec<f64> {
            constants[name]
                .trim_matches(['{', '}'])
                .split(", ")
                .map(|number| number.parse().unwrap())
                .collect()
        };
        assert_eq!(numbers("RSX_STIRLING"), STIRLING);
        assert_eq!(numbers("RSX_STIRLING_FROM"), [STIRLING_FROM]);
        assert_eq!(numbers("RSX_ATANH_TERMS"), [ATANH_TERMS as f64]);
        assert_eq!(numbers("RSX_STEP_ERROR"), [STEP_ERROR]);
        assert_eq!(numbers("RSX_TIE"), [TIE]);
        assert_eq!(numbers("RSX_MAX"), [f64::MAX]);
        assert_eq!(numbers("RSX_TAU"), [std::f64::consts::TAU]);

        let mut used = std::collections::HashSet::new();
        for word in CUDA_KERNEL_SOURCE.split(|c: char| !c.is_ascii_alphanumeric() && c != '_') {
            if word.starts_with("RSX_") {
                used.insert(word);
            }
        }
        assert_eq!(used, constants.keys().copied().collect());
    }
}
