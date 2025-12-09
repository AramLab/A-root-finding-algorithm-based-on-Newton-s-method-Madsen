#include "PolynomialRootFinder.h"
#include <vector>
#include <complex>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <chrono>

using cd = std::complex<double>;

std::vector<double> polynomialFromRoots(const std::vector<cd>& roots) {
    if (roots.empty()) return {1.0};
    std::vector<double> coeffs = {1.0};
    for (const auto& r : roots) {
        std::vector<double> newCoeffs(coeffs.size() + 1, 0.0);
        for (size_t i = 0; i < coeffs.size(); ++i) {
            newCoeffs[i] += coeffs[i];
            newCoeffs[i + 1] -= std::real(r) * coeffs[i];
        }
        coeffs = newCoeffs;
    }
    while (coeffs.size() > 1 && std::abs(coeffs[0]) < 1e-15) {
        coeffs.erase(coeffs.begin());
    }
    return coeffs;
}

void runTest(const std::string& name, const std::vector<cd>& true_roots) {
    std::cout << "\n=== " << name << " ===" << std::endl;
    auto coeffs = polynomialFromRoots(true_roots);
    int deg = static_cast<int>(coeffs.size()) - 1;

    if (deg > 30) {
        std::cout << "⚠️  n = " << deg << " — возможна потеря точности из-за больших коэффициентов\n";
    }

    PolynomialRootFinder prf(coeffs);

    auto start = std::chrono::high_resolution_clock::now();
    prf.findRoots();
    auto end = std::chrono::high_resolution_clock::now();

    std::cout << "Степень: " << deg
              << ", найдено: " << prf.getRoots().size()
              << ", время: "
              << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count()
              << " мс" << std::endl;

    prf.printResults();
    prf.validateRoots();
}

int main() {
    std::cout << std::fixed << std::setprecision(6);

    runTest("5 простых корней", {1,2,3,4,5});
    runTest("8 корней из 1", []{
        std::vector<cd> r;
        for (int k = 0; k < 8; ++k) {
            double a = 2 * M_PI * k / 8;
            r.push_back({std::cos(a), std::sin(a)});
        }
        return r;
    }());

    runTest("Кратные: (x-1)^3 (x+2)^2", {1,1,1,-2,-2});
    runTest("Кластер: 1.0, 1.00001, 1.00002, 1.00003",
            {1.0, 1.0+1e-5, 1.0+2e-5, 1.0+3e-5});

    runTest("Вилкенсона n=10", []{
        std::vector<cd> r;
        for (int i = 1; i <= 10; ++i) r.push_back(i);
        return r;
    }());

    // Реалистичный предел для double: n=20
    runTest("Вилкенсона n=20", []{
        std::vector<cd> r;
        for (int i = 1; i <= 20; ++i) r.push_back(i);
        return r;
    }());

    // n=50 — только для демонстрации ограничений

    runTest("Вилкенсона n=50", []{
        std::vector<cd> r;
        for (int i = 1; i <= 50; ++i) r.push_back(i);
        return r;
    }());


    return 0;
}