#include <iostream>
#include <fstream>
#include <vector>
#include <complex>
#include <cmath>
#include <random>
#include <algorithm>
#include <iomanip>
#include "PolynomialRootFinder.h"

#define FROM_FILE 1
#define FROM_CONSOLE 2

using namespace std;

int main() {
    setlocale(LC_ALL, "ru");

    cout << "Выберите способ ввода данных (1 - из файла, 2 - из консоли): ";
    int choice;
    cin >> choice;

    vector<double> coefficients;
    string filePath;
    int n;

    switch (choice) {
        case FROM_FILE: {
            cout << "Введите путь к файлу: ";
            cin >> filePath;
            ifstream file(filePath);

            if (!file.is_open()) {
                cerr << "Не удалось открыть файл." << endl;
                return 1;
            }

            file >> n;
            cout << "Степень полинома (n): " << n << endl;
            coefficients.resize(n + 1);

            for (int i = 0; i <= n; ++i) {
                file >> coefficients[i];
            }

            file.close();
            break;
        }
        case FROM_CONSOLE:
            cout << "Введите степень полинома (n): ";
            cin >> n;
            coefficients.resize(n + 1);
            cout << "Введите коэффициенты полинома (от a_n до a_0):" << endl;
            for (int i = 0; i <= n; ++i) {
                cin >> coefficients[i];
            }
            break;
        default:
            cerr << "Неверный выбор." << endl;
            return 1;
    }

    cout << "\nИсходный полином:" << endl;
    for (int i = 0; i <= n; ++i) {
        cout << "a_" << (n - i) << " = " << coefficients[i] << endl;
    }

    PolynomialRootFinder prf(coefficients);
    prf.findRoots();
    prf.printResults();
    prf.validateRoots();

    return 0;
}