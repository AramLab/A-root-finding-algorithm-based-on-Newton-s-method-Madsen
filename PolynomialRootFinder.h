#ifndef POLYNOMIALROOTFINDER_H
#define POLYNOMIALROOTFINDER_H

#include <vector>
#include <complex>
#include <random>

class PolynomialRootFinder {
public:
    explicit PolynomialRootFinder(std::vector<double> coefficients);

    void findRoots();
    void validateRoots() const;
    void printResults() const;

    std::complex<double> evaluate(const std::complex<double>& z) const;

    const std::vector<double>& getCoefficients() const noexcept { return original_coeffs_; }
    const std::vector<std::complex<double>>& getRoots() const noexcept { return roots_; }

private:
    std::vector<double> original_coeffs_;
    std::vector<long double> scaled_coeffs_ld_;  // ← для точности
    std::vector<std::complex<double>> roots_;
    mutable std::mt19937 rng_;  // ← mutable для const-методов

    // Внутренние вспомогательные функции (в long double)
    std::complex<long double> hornerLD(const std::complex<long double>& z) const;
    std::complex<long double> hornerDerivLD(const std::complex<long double>& z) const;

    std::complex<double> initialGuess() const;  // ← const + mutable rng_
    double adamsBound(const std::complex<double>& z) const;
    bool igarashiCheck(const std::complex<double>& z) const;
    int estimateMultiplicity(const std::complex<double>& z) const;
    bool isClose(const std::complex<double>& a, const std::complex<double>& b, double tol = 1e-6) const;
};

#endif // POLYNOMIALROOTFINDER_H