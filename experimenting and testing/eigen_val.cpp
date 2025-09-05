#include "Matrix.hpp"
#include <iostream>
#include <functional>
#include <chrono>

int main(void)
{
    Matrix A({
        { 4, -2,  1,  0,  3},
        { 2,  5, -3,  1, -1},
        { 0,  2,  4, -2,  0},
        { 1, -1,  2,  3,  4},
        {-2,  0,  1, -3,  2}
    });

    
    std::cout << "Matrix A:\n" << A << "\n";
    
    // Time the computation
    auto start = std::chrono::high_resolution_clock::now();
    auto [eigenvalues, iterations] = A.eigenValues();
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
    
    for (auto c: eigenvalues)
    {
        std::cout << c.real() << " + i" << c.imag() << "\t";
    }
    std::cout << "\n";
    
    std::cout << "\nIterations: " << iterations << std::endl;
    std::cout << "Computation time: " << duration.count() << " microseconds\n";
    
    // Verify by computing the sum of eigenvalues (should equal trace)
    double eigenvalue_sum = 0.0;
    double matrix_trace = 0.0;
    for (size_t i = 0; i < A.nRows(); ++i) {
        eigenvalue_sum += eigenvalues[i].real();
        matrix_trace += A(i, i);
    }
    
    std::cout << "\nVerification:\n";
    std::cout << "Sum of eigenvalues: " << eigenvalue_sum << std::endl;
    std::cout << "Matrix trace: " << matrix_trace << std::endl;
    std::cout << "Difference: " << std::abs(eigenvalue_sum - matrix_trace) << std::endl;
    
    return 0;
}