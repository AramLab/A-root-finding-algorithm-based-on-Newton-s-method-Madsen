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

    // Для тестирования
    std::complex<double> evaluate(const std::complex<double>& z) const;
    const std::vector<double>& getCoefficients() const noexcept { return original_coeffs_; }
    const std::vector<std::complex<double>>& getRoots() const noexcept { return roots_; }

private:
    std::vector<double> original_coeffs_;
    std::vector<long double> coeffs_ld_;
    std::vector<std::complex<double>> roots_;
    mutable std::mt19937 rng_;

    // Внутренние вычисления в long double
    std::complex<long double> horner(const std::complex<long double>& z) const;
    std::complex<long double> hornerDeriv(const std::complex<long double>& z) const;
    std::complex<long double> initialGuess() const;

    // Stage 1 (по Мадсену, BIT 13, 1973, стр. 72)
    std::complex<long double> stage1(const std::complex<long double>& z0, bool& to_stage2) const;

    // Критерии остановки
    double adamsBound(const std::complex<double>& z) const;
    bool igarashiCheck(const std::complex<double>& z) const;

    // Вспомогательные
    bool isClose(const std::complex<double>& a, const std::complex<double>& b, double tol = 1e-6) const;
};

#endif // POLYNOMIALROOTFINDER_H