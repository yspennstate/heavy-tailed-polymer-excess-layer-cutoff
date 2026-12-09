// Exact single-site sum for Remark 3.1:
//   ratio = (1/lambda_n) * sum_{(i,x) reachable, 1<=i<=n} P(A_{i,x}(z)),
//   A_{i,x}(z) = { log(1 + p(i,x)(e^{beta Y}-1)) > zK },  Y = (omega-K)_+,
// for a pure Pareto tail Fbar(u)=u^-alpha (u>=1), alpha=6, beta=2, z=1, n=round(K^3).
// P(A_{i,x}(z)) = need^-alpha with need = K + log(1+e^{a})/beta, a = log(e^{zK}-1) - log p(i,x).
// The binomial kernel p(i,x) is exact (updated by the ratio of consecutive binomial coefficients).
// For fixed i the terms decrease in |x|; the x-loop stops once (number of remaining sites) * term
// < 1e-16 * lambda_n, so the neglected part is below n*1e-16 relative to lambda_n.
// Also prints the union probability 1 - prod(1-P(A_{i,x})) over the same sites.
// Compile: g++ -O2 -fopenmp exactsum.cpp -o exactsum ; run with OMP_NUM_THREADS=2.
#include <cmath>
#include <cstdio>

int main() {
    const double alpha = 6.0, beta = 2.0, z = 1.0;
    const double Ks[] = {5.0396842, 8, 12.699208, 20.158737, 50};
    for (double K : Ks) {
        const long n = std::lround(K * K * K);
        const double lam = n * std::sqrt(n * K) * std::pow(K, -alpha);
        const double thr = z * K + std::log1p(-std::exp(-z * K));  // log(e^{zK}-1)
        const double tol = 1e-16 * lam;
        long double sum = 0, logmiss = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : sum, logmiss)
        for (long i = 1; i <= n; ++i) {
            long x = i % 2, up = (i + x) / 2;
            double logp = std::lgamma(i + 1.) - std::lgamma(up + 1.) - std::lgamma(i - up + 1.) - i * std::log(2.);
            long double s = 0, lm = 0;
            for (; x <= i; x += 2, ++up) {
                double a = thr - logp;
                double need = K + (a + std::log1p(std::exp(-a))) / beta;
                double q = std::exp(-alpha * std::log(need));
                int m = x ? 2 : 1;
                s += m * (long double)q;
                lm += m * (long double)std::log1p(-q);
                if ((double)(i - x + 2) * q < tol) break;  // remaining terms are smaller than q
                if (x < i) logp += std::log(double(i - up) / (up + 1.));
            }
            sum += s;
            logmiss += lm;
        }
        const double ratio = (double)sum / lam, uni = -std::expm1((double)logmiss) / lam;
        std::printf("K=%.4g n=%ld lambda=%.4e exact_sum/lambda=%.6f union/lambda=%.6f (sum-union)/sum=%.4f%%\n",
                    K, n, lam, ratio, uni, 100 * (ratio - uni) / ratio);
        std::fflush(stdout);
    }
}
