// Probability that at least one Pareto spike exceeds the specified single-spike
// partition-function threshold. Evaluate the independent-site product in log space.
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
    constexpr double alpha = 6.0, beta = 2.0, z = 1.0;
    const double integral = std::sqrt(2*beta) / 3 * std::tgamma(0.5) *
        std::tgamma(alpha-0.5)/std::tgamma(alpha) * std::pow(1+z/beta,0.5-alpha);
    std::cout << std::setprecision(12) << "continuum_constant\t" << integral << '\n';
    std::cout << "n\tcutoff\tlambda\tsingle_spike_prob_over_lambda\n";
    for (int n : {128, 512, 2048, 8192}) {
        double k = std::cbrt(n), rate = n * std::sqrt(n*k) * std::pow(k,-alpha);
        double logmiss = 0, logthreshold = std::log(std::expm1(z*k));
        for (int i = 1; i <= n; ++i) {
            int x = i%2, up = (i+x)/2;
            double logp = std::lgamma(i+1.)-std::lgamma(up+1.)-
                          std::lgamma(i-up+1.)-i*std::log(2.);
            for (; x <= i; x+=2, ++up) {
                double a = logthreshold-logp;
                double needed = k+(a+std::log1p(std::exp(-a)))/beta;
                logmiss += (x ? 2 : 1) * std::log1p(-std::pow(needed,-alpha));
                if (x < i) logp += std::log(double(i-up)/(up+1.));
            }
        }
        std::cout << n << '\t' << k << '\t' << rate << '\t' << -std::expm1(logmiss)/rate << '\n';
    }
}
