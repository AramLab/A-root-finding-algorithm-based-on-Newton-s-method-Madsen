#include "PolynomialRootFinder.h"
#include <cmath>
#include <limits>
#include <iostream>
#include <iomanip>
#include <algorithm>

PolynomialRootFinder::PolynomialRootFinder(std::vector<double> coefficients)
    : original_coeffs_(std::move(coefficients)), rng_(std::random_device{}()) {

    while (original_coeffs_.size() > 1 && std::abs(original_coeffs_.front()) < 1e-15)
        original_coeffs_.erase(original_coeffs_.begin());

    // Масштабирование → long double
    double norm = 0.0;
    for (double c : original_coeffs_) norm += c * c;
    norm = std::sqrt(norm);
    if (norm < 1e-15) norm = 1.0;

    coeffs_ld_.reserve(original_coeffs_.size());
    for (double c : original_coeffs_) coeffs_ld_.push_back(static_cast<long double>(c / norm));
}

std::complex<long double> PolynomialRootFinder::horner(const std::complex<long double>& z) const {
    std::complex<long double> res(0.0L, 0.0L);
    for (long double c : coeffs_ld_) res = res * z + c;
    return res;
}

std::complex<long double> PolynomialRootFinder::hornerDeriv(const std::complex<long double>& z) const {
    std::complex<long double> res(0.0L, 0.0L);
    int n = static_cast<int>(coeffs_ld_.size()) - 1;
    for (int i = 0; i < n; ++i)
        res = res * z + static_cast<long double>(n - i) * coeffs_ld_[i];
    return res;
}

std::complex<long double> PolynomialRootFinder::initialGuess() const {
    int n = static_cast<int>(coeffs_ld_.size()) - 1;
    if (n <= 0) return std::complex<long double>(0.0L, 0.0L);

    // z0 = ½ * min_{0<k<n} |a0/ak|^{1/(n−k)} * e^{i·arg(a0)}
    long double min_rad = std::numeric_limits<long double>::max();
    for (int k = 0; k < n; ++k) {
        if (std::abs(coeffs_ld_[k]) > 1e-18L) {
            long double r = std::pow(
                std::abs(coeffs_ld_.back() / coeffs_ld_[k]),
                1.0L / static_cast<long double>(n - k)
            );
            if (r < min_rad) min_rad = r;
        }
    }
    if (min_rad == std::numeric_limits<long double>::max()) min_rad = 1.0L;

    long double arg_a0 = std::arg(coeffs_ld_.back());
    return std::complex<long double>(0.5L * min_rad * std::cos(arg_a0),
                                     0.5L * min_rad * std::sin(arg_a0));
}

std::complex<long double> PolynomialRootFinder::stage1(
    const std::complex<long double>& z0,
    bool& to_stage2) const {

    const int p0 = 2;
    const long double theta = std::atan(0.75L); // arctan(0.75) ≈ 36.87°
    const std::complex<long double> I(0.0L, 1.0L); // ← вместо 1.0i

    std::complex<long double> z = z0;
    for (int iter = 0; iter < 50; ++iter) {
        auto f = horner(z);
        auto df = hornerDeriv(z);
        if (std::abs(f) < 1e-14L) { to_stage2 = true; return z; }
        if (std::abs(df) < 1e-16L) df = std::complex<long double>(1e-10L, 1e-10L);

        std::complex<long double> dz = f / df;
        auto f_next = horner(z + dz);

        // Stage 1A: |f(z + dz)| < |f(z)|
        if (std::abs(f_next) < std::abs(f)) {
            long double best_val = std::abs(f);
            std::complex<long double> best_z = z;
            int p = 1;

            for (; p <= 10; ++p) {
                auto z_try = z + static_cast<long double>(p) * dz;
                auto f_try = horner(z_try);
                long double val = std::abs(f_try);
                if (val < best_val) { best_val = val; best_z = z_try; }
                else break;
            }

            z = best_z + (std::cos(theta) + std::sin(theta) * I) * 1e-8L * dz;

            // Переход на Stage 2, если p == 1 и условие Ostrowski выполнено
            if (p == 1) {
                auto f2 = (hornerDeriv(z + 1e-6L) - hornerDeriv(z - 1e-6L)) / 2e-6L;
                if (std::abs(f_next) * std::abs(f2) < std::abs(df) * std::abs(df)) {
                    to_stage2 = true;
                    return z;
                }
            }
            continue;
        }

        // Stage 1B: |f(z + dz)| ≥ |f(z)|
        long double best_val = std::abs(f);
        std::complex<long double> best_z = z;

        for (int p = 0; p <= p0; ++p) {
            long double step = std::pow(2.0L, -static_cast<long double>(p));
            auto z_try = z + step * dz;
            auto f_try = horner(z_try);
            long double val = std::abs(f_try);
            if (val < best_val) { best_val = val; best_z = z_try; }
            else {
                if (p > 0) best_z = z + std::pow(2.0L, -static_cast<long double>(p - 1)) * dz;
                break;
            }
        }

        z = best_z + (std::cos(theta) + std::sin(theta) * I) * 1e-8L * dz;
    }
    to_stage2 = false;
    return z;
}

void PolynomialRootFinder::findRoots() {
    int n = static_cast<int>(coeffs_ld_.size()) - 1;
    if (n <= 0) return;

    roots_.clear();

    for (int root_idx = 0; root_idx < n; ++root_idx) {
        if (coeffs_ld_.size() <= 1) break;

        bool stage2 = false;
        auto z = initialGuess();

        z = stage1(z, stage2);
        if (!stage2) {
            // Повтор с другим начальным приближением
            std::uniform_real_distribution<> angle(0.0, 2.0L * M_PI);
            long double phi = angle(rng_);
            long double R = 0.1L * std::abs(z);
            z = std::complex<long double>(R * std::cos(phi), R * std::sin(phi));
            z = stage1(z, stage2);
        }

        // Stage 2: модифицированный Ньютон (с авто-кратностью)
        for (int iter = 0; iter < 20; ++iter) {
            auto f = horner(z);
            auto df = hornerDeriv(z);
            if (std::abs(f) < 1e-16L) break;
            if (std::abs(df) < 1e-14L) break;

            auto dz = f / df;
            long double f1 = std::abs(horner(z + dz));
            long double f2 = std::abs(horner(z + 2.0L * dz));

            int mult = (f1 > f2) ? 2 : 1; // авто-кратность по Мадсену
            z -= static_cast<long double>(mult) * f / df;
        }

        roots_.emplace_back(static_cast<double>(z.real()), static_cast<double>(z.imag()));

        // Дефляция (в long double!)
        if (coeffs_ld_.size() == 1) break;

        std::vector<long double> new_coeffs;
        if (std::abs(z.imag()) < 1e-10L) {
            // Вещественный корень
            if (coeffs_ld_.size() >= 2) {
                new_coeffs.resize(coeffs_ld_.size() - 1);
                new_coeffs[0] = coeffs_ld_[0];
                for (size_t i = 1; i < new_coeffs.size(); ++i)
                    new_coeffs[i] = coeffs_ld_[i] + z.real() * new_coeffs[i - 1];
            }
        } else {
            // Комплексный корень
            if (coeffs_ld_.size() >= 3) {
                long double a = -2.0L * z.real();
                long double b = z.real() * z.real() + z.imag() * z.imag();
                new_coeffs.resize(coeffs_ld_.size() - 2);
                new_coeffs[0] = coeffs_ld_[0];
                if (new_coeffs.size() > 1) {
                    new_coeffs[1] = coeffs_ld_[1] - a * new_coeffs[0];
                    for (size_t i = 2; i < new_coeffs.size(); ++i)
                        new_coeffs[i] = coeffs_ld_[i] - a * new_coeffs[i - 1] - b * new_coeffs[i - 2];
                }
            } else if (coeffs_ld_.size() == 2) {
                new_coeffs = { coeffs_ld_[0] };
            }
        }
        coeffs_ld_ = std::move(new_coeffs);
    }

    // Сортировка по модулю
    std::sort(roots_.begin(), roots_.end(),
        [](const auto& a, const auto& b) {
            double ma = std::abs(a), mb = std::abs(b);
            if (std::abs(ma - mb) > 1e-8) return ma < mb;
            if (std::abs(a.imag() - b.imag()) > 1e-9) return a.imag() < b.imag();
            return a.real() < b.real();
        });
}

std::complex<double> PolynomialRootFinder::evaluate(const std::complex<double>& z) const {
    std::complex<double> res(0.0, 0.0);
    for (double c : original_coeffs_) res = res * z + c;
    return res;
}

double PolynomialRootFinder::adamsBound(const std::complex<double>& z) const {
    double beta = static_cast<double>(std::numeric_limits<double>::radix);
    int t = std::numeric_limits<double>::digits;
    double eps = 0.5 * std::pow(beta, 1 - t);

    double x = z.real(), y = z.imag();
    double p = -2.0 * x;
    double q = x * x + y * y;
    double u = std::sqrt(q + 1e-30);

    double r = static_cast<double>(coeffs_ld_[0]);
    double s = 0.0;
    double e = std::abs(r) * (7.0 / 8.0);

    int n = static_cast<int>(coeffs_ld_.size()) - 1;
    for (int i = 1; i < n; ++i) {
        double ci = static_cast<double>(coeffs_ld_[i]);
        double t_val = ci - p * r - q * s;
        s = r;
        r = t_val;
        e = u * e + std::abs(t_val);
    }

    double cn = static_cast<double>(coeffs_ld_[n]);
    double t_val = cn + x * r - q * s;
    e = u * e + std::abs(t_val);

    double raw = (8.0 * e - 7.0 * (std::abs(t_val) + std::abs(r) * u) +
                  std::abs(x) * std::abs(r)) * eps;
    return std::max(raw, 0.0); // ← КЛЮЧЕВОЕ ИСПРАВЛЕНИЕ (было отрицательное)
}

bool PolynomialRootFinder::igarashiCheck(const std::complex<double>& z) const {
    std::complex<long double> zld(z.real(), z.imag());
    auto f = horner(zld);
    if (std::abs(f) < 1e-8L) return true;

    auto df = hornerDeriv(zld);
    if (std::abs(df) < 1e-12L) return false;

    auto c = zld * df - f;
    auto b = zld * df - c;
    if (std::abs(b) < 1e-12L) return true;

    long double af = std::abs(f), ab = std::abs(b);
    return (2.0L * af <= ab) || (2.0L * ab <= af);
}

bool PolynomialRootFinder::isClose(
    const std::complex<double>& a,
    const std::complex<double>& b,
    double tol) const {
    return std::abs(a - b) < tol;
}

void PolynomialRootFinder::validateRoots() const {
    std::cout << "\nПроверка точности (исходный полином):\n";
    for (size_t i = 0; i < roots_.size(); ++i) {
        auto z = roots_[i];
        auto val = evaluate(z);
        double err = std::abs(val);
        double bound = adamsBound(z);
        bool ok_adams = (err <= bound) || (err < 1e-10);
        bool ok_igar = igarashiCheck(z);

        std::cout << "Корень " << (i + 1) << ": " << z
                  << " → |P| = " << std::scientific << std::setprecision(2) << err
                  << ", Адамс: " << (ok_adams ? "OK" : "FAIL")
                  << ", Игараси: " << (ok_igar ? "OK" : "FAIL") << "\n";
    }
}

void PolynomialRootFinder::printResults() const {
    std::cout << "\nНайденные корни (" << roots_.size()
              << " из " << (original_coeffs_.size() - 1) << "):\n";
    for (size_t i = 0; i < roots_.size(); ++i) {
        auto r = roots_[i];
        if (std::abs(r.imag()) < 1e-8) {
            std::cout << "x" << (i + 1) << " = " << std::fixed << std::setprecision(8)
                      << r.real() << "\n";
        } else {
            std::cout << "x" << (i + 1) << " = " << std::fixed << std::setprecision(8)
                      << r.real() << (r.imag() >= 0 ? " + " : " - ")
                      << std::abs(r.imag()) << "i\n";
        }
    }
}