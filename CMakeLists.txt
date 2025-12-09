cmake_minimum_required(VERSION 4.0)
project(polinom)

set(CMAKE_CXX_STANDARD 20)

add_executable(polinom main.cpp
        PolynomialRootFinder.cpp
        PolynomialRootFinder.h
        test_polynomial_rootfinder.cpp)
