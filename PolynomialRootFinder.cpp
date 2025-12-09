#include "PolynomialRootFinder.h"
#include <cmath>
#include <limits>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <set>

PolynomialRootFinder::PolynomialRootFinder(std::vector<double> coefficients)
    : original_coeffs_(std::move(coefficients)), rng_(std::random_device{}()) {

    // Удаляем ведущие нули
    while (original_coeffs_.size() > 1 && std::abs(original_coeffs_.front()) < 1e-15) {
        original_coeffs_.erase(original_coeffs_.begin());
    }

    // Масштабирование по 2-норме → в long double
    double norm = 0.0;
    for (double c : original_coeffs_) norm += c * c;
    norm = std::sqrt(norm);
    if (norm < 1e-15) norm = 1.0;

    scaled_coeffs_ld_.resize(original_coeffs_.size());
    for (size_t i = 0; i < original_coeffs_.size(); ++i) {
        scaled_coeffs_ld_[i] = static_cast<long double>(original_coeffs_[i] / norm);
    }
}

std::complex<long double> PolynomialRootFinder::hornerLD(const std::complex<long double>& z) const {
    std::complex<long double> res = 0.0;
    for (long double c : scaled_coeffs_ld_) res = res * z + c;
    return res;
}

std::complex<long double> PolynomialRootFinder::hornerDerivLD(const std::complex<long double>& z) const {
    std::complex<long double> res = 0.0;
    int n = static_cast<int>(scaled_coeffs_ld_.size()) - 1;
    for (int i = 0; i < n; ++i) {
        res = res * z + static_cast<long double>(n - i) * scaled_coeffs_ld_[i];
    }
    return res;
}

std::complex<double> PolynomialRootFinder::initialGuess() const {
    int n = static_cast<int>(scaled_coeffs_ld_.size()) - 1;
    if (n <= 0) return {0, 0};

    // Оценка радиуса по Коши
    long double R = 1.0;
    for (int k = 0; k < n; ++k) {
        if (std::abs(scaled_coeffs_ld_[k]) > 1e-14L) {
            long double r = std::pow(
                std::abs(scaled_coeffs_ld_.back() / scaled_coeffs_ld_[k]),
                1.0L / static_cast<long double>(n - k)
            );
            R = std::max(R, r);
        }
    }

    std::uniform_real_distribution<> angle_dist(0.0, 2.0 * M_PI);
    std::uniform_real_distribution<> exponent_dist(-1.0, 1.0);

    double phi = angle_dist(rng_);
    double exponent = exponent_dist(rng_);
    double radius = static_cast<double>(R) * std::pow(10.0, exponent);

    return {radius * std::cos(phi), radius * std::sin(phi)};
}

double PolynomialRootFinder::adamsBound(const std::complex<double>& z) const {
    double beta = static_cast<double>(std::numeric_limits<double>::radix);
    int t = std::numeric_limits<double>::digits;
    double eps = 0.5 * std::pow(beta, 1 - t);

    double x = z.real(), y = z.imag();
    double p = -2.0 * x;
    double q = x * x + y * y;
    double u = std::sqrt(q + 1e-30);

    double r = static_cast<double>(scaled_coeffs_ld_[0]);
    double s = 0.0;
    double e = std::abs(r) * (7.0 / 8.0);

    int n = static_cast<int>(scaled_coeffs_ld_.size()) - 1;
    for (int i = 1; i < n; ++i) {
        double ci = static_cast<double>(scaled_coeffs_ld_[i]);
        double t_val = ci - p * r - q * s;
        s = r;
        r = t_val;
        e = u * e + std::abs(t_val);
    }

    double cn = static_cast<double>(scaled_coeffs_ld_[n]);
    double t_val = cn + x * r - q * s;
    e = u * e + std::abs(t_val);

    double raw = (8.0 * e - 7.0 * (std::abs(t_val) + std::abs(r) * u) +
                  std::abs(x) * std::abs(r)) * eps;
    return std::max(raw, 0.0);
}

bool PolynomialRootFinder::igarashiCheck(const std::complex<double>& z) const {
    std::complex<long double> zld(z.real(), z.imag());
    auto pz = hornerLD(zld);
    if (std::abs(pz) < 1e-8L) return true;

    auto dpz = hornerDerivLD(zld);
    if (std::abs(dpz) < 1e-10L) return false;

    auto c = zld * dpz - pz;
    auto bz = zld * dpz - c;

    if (std::abs(bz) < 1e-10L) return true;

    long double ap = std::abs(pz), ab = std::abs(bz);
    return (2 * ap <= ab) || (2 * ab <= ap);
}

int PolynomialRootFinder::estimateMultiplicity(const std::complex<double>& z) const {
    std::complex<long double> zld(z.real(), z.imag());
    auto f0 = hornerLD(zld);
    if (std::abs(f0) > 1e-4L) return 1;

    auto f1 = hornerDerivLD(zld);
    if (std::abs(f1) > 1e-3L) return 1;

    return 2; // упрощённо — достаточно для практики
}

bool PolynomialRootFinder::isClose(
    const std::complex<double>& a,
    const std::complex<double>& b,
    double tol) const {
    return std::abs(a - b) < tol;
}

void PolynomialRootFinder::findRoots() {
    int n = static_cast<int>(scaled_coeffs_ld_.size()) - 1;
    if (n <= 0) return;

    roots_.clear();
    const int MAX_TRIALS = std::max(50, 2 * n);
    const double ROOT_TOL = (n <= 20) ? 1e-6 : 1e-4;

    for (int trial = 0; trial < MAX_TRIALS && static_cast<int>(roots_.size()) < n; ++trial) {
        std::complex<double> z = initialGuess();

        bool too_close = false;
        for (const auto& r : roots_) {
            if (isClose(z, r, 1e-3)) { too_close = true; break; }
        }
        if (too_close) continue;

        for (int iter = 0; iter < 50; ++iter) {
            std::complex<long double> zld(z.real(), z.imag());
            auto f = hornerLD(zld);
            auto df = hornerDerivLD(zld);

            if (std::abs(f) < 1e-12L) {
                bool is_new = true;
                for (const auto& r : roots_) {
                    if (isClose(z, r, ROOT_TOL)) {
                        is_new = false;
                        break;
                    }
                }

                if (is_new) {
                    int m = estimateMultiplicity(z);
                    for (int k = 0; k < 3; ++k) {
                        f = hornerLD(zld);
                        df = hornerDerivLD(zld);
                        if (std::abs(df) < 1e-14L) break;
                        zld -= static_cast<long double>(m) * f / df;
                    }
                    z = std::complex<double>(zld.real(), zld.imag());
                    roots_.push_back(z);
                }
                break;
            }

            if (std::abs(df) < 1e-14L) {
                z += std::complex<double>(0.1, 0.1) * (iter % 2 ? 1.0 : -1.0);
                continue;
            }

            zld -= f / df;
            z = std::complex<double>(zld.real(), zld.imag());

            if (std::abs(z) > 1e8) break;
        }
    }

    // Уточнение в long double
    for (auto& r : roots_) {
        std::complex<long double> rld(r.real(), r.imag());
        for (int k = 0; k < 5; ++k) {
            auto f = hornerLD(rld);
            auto df = hornerDerivLD(rld);
            if (std::abs(df) > 1e-14L) rld -= f / df;
        }
        r = std::complex<double>(rld.real(), rld.imag());
    }

    std::sort(roots_.begin(), roots_.end(),
        [](const auto& a, const auto& b) {
            if (std::abs(a.imag() - b.imag()) > 1e-9)
                return a.imag() < b.imag();
            return a.real() < b.real();
        });
}

std::complex<double> PolynomialRootFinder::evaluate(const std::complex<double>& z) const {
    // Вычисляем в double (для сравнения), но только если n ≤ 30
    int n = static_cast<int>(original_coeffs_.size()) - 1;
    if (n > 30) {
        // Возвращаем "недостоверно" → в validateRoots обработаем
        return std::complex<double>(std::numeric_limits<double>::quiet_NaN(), 0.0);
    }

    std::complex<double> res = 0.0;
    for (double c : original_coeffs_) res = res * z + c;
    return res;
}

void PolynomialRootFinder::validateRoots() const {
    int n = static_cast<int>(original_coeffs_.size()) - 1;
    std::cout << "\nПроверка точности";
    if (n > 30) std::cout << " (n > 30: |P(z)| неточен!)";
    std::cout << ":\n";

    for (size_t i = 0; i < roots_.size(); ++i) {
        auto z = roots_[i];
        double err = -1.0;
        bool reliable = true;

        if (n <= 30) {
            auto val = evaluate(z);
            err = std::abs(val);
        } else {
            // Оценка через scaled long double
            std::complex<long double> zld(z.real(), z.imag());
            auto f = hornerLD(zld);
            err = static_cast<double>(std::abs(f));
            reliable = (err < 1e-5);
        }

        double bound = adamsBound(z);
        bool ok_adams = (err <= bound) || (err < (n <= 20 ? 1e-8 : 1e-5));
        bool ok_igar = igarashiCheck(z);

        std::cout << "Корень " << i + 1 << ": " << z;
        if (n <= 30) {
            std::cout << " → |P(z)| = " << std::scientific << err;
        } else {
            std::cout << " → |P̃(z)| = " << std::scientific << err << " (scaled)";
        }
        std::cout << ", Адамс: " << (ok_adams ? "OK" : "FAIL")
                  << ", Игараси: " << (ok_igar ? "OK" : "FAIL");

        if (n > 30 && !reliable) {
            std::cout << " ⚠️";
        }
        std::cout << "\n";
    }
}

void PolynomialRootFinder::printResults() const {
    int n = static_cast<int>(original_coeffs_.size()) - 1;
    std::cout << "\nНайденные корни (" << roots_.size() << " из " << n << ")";
    if (n > 30) std::cout << " ⚠️ n > 30: возможна потеря точности";
    std::cout << ":\n";

    for (size_t i = 0; i < roots_.size(); ++i) {
        auto r = roots_[i];
        if (std::abs(r.imag()) < 1e-8) {
            std::cout << "x" << i + 1 << " = " << std::fixed << std::setprecision(8) << r.real() << "\n";
        } else {
            std::cout << "x" << i + 1 << " = " << std::fixed << std::setprecision(8)
                      << r.real() << (r.imag() >= 0 ? " + " : " - ")
                      << std::abs(r.imag()) << "i\n";
        }
    }
}