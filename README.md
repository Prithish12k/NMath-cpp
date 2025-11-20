# Numerical Maths - C++ Matrix Library

A robust and efficient C++ library for matrix operations and numerical analysis. This project provides a comprehensive `Matrix` class capable of handling various linear algebra computations, from basic arithmetic to complex decompositions and solving linear systems.

## Features

### Core Functionality
- **Flexible Constructors**: Create matrices by dimensions, initial value, or from 2D vectors.
- **Basic Operations**: Element access, shape querying, and row/column manipulation (get, set, swap).
- **Arithmetic**: Matrix addition, subtraction, multiplication (matrix-matrix, matrix-vector, scalar-matrix).
- **Comparison**: Equality checks.
- **Output**: Stream operator overloading for easy printing.

### Advanced Linear Algebra
- **Matrix Properties**:
  - Transpose
  - Trace
  - Determinant
  - Inverse (with singularity checks)
  - Frobenius Norm
  - Symmetry, Diagonal, Triangular checks
- **Decompositions**:
  - LU Decomposition
  - QR Decomposition (Gram-Schmidt and Householder)
  - Cholesky Decomposition
  - LDV Decomposition
- **Linear Systems**:
  - Forward Substitution
  - Backward Substitution
- **Eigenvalues**:
  - Power iteration method for finding eigenvalues.

## Getting Started

### Prerequisites
- A C++ compiler supporting C++17 or later (e.g., g++, clang++).

### Installation
Clone the repository to your local machine:
```bash
git clone https://github.com/Prithish12k/NMath-cpp.git
cd NMath-cpp
```

### Building
You can compile the source code using `g++`. For example, to compile the `Matrix.cpp` with a main file (e.g., `main.cpp`):

```bash
g++ -std=c++17 main.cpp Matrix.cpp -o matrix_app
```

To run the provided tests:
```bash
g++ -std=c++17 "experimenting and testing/matrix_test.cpp" Matrix.cpp -o test_runner
./test_runner
```

## Usage Examples

Here are some examples of how to use the `Matrix` library:

### 1. Creating Matrices
```cpp
#include "Matrix.hpp"
#include <iostream>

int main() {
    // 3x3 Identity Matrix
    Matrix I = Matrix::identity(3);

    // 2x3 Matrix with initial value 5.0
    Matrix A(2, 3, 5.0);

    // From vector of vectors
    Matrix B({{1, 2, 3}, {4, 5, 6}});

    std::cout << "Matrix B:\n" << B << std::endl;
    return 0;
}
```

### 2. Matrix Operations
```cpp
Matrix A({{1, 2}, {3, 4}});
Matrix B({{2, 0}, {1, 2}});

// Addition
Matrix C = A + B;

// Multiplication
Matrix D = A * B;

// Transpose
Matrix AT = A.T();

// Inverse
Matrix A_inv = A.inverse();
```

### 3. Solving Linear Systems
```cpp
// Solve Lx = b where L is lower triangular
Matrix L({{1, 0, 0}, {2, 1, 0}, {3, 4, 1}});
std::vector<double> b = {1, 3, 10};

std::vector<double> x = L.for_sub(b);
```

### 4. Decompositions
```cpp
Matrix A({{4, 3}, {6, 3}});

// LU Decomposition
auto [L, U, P, swaps] = A.LU();

// QR Decomposition
auto [Q, R] = A.QR();
```

## Project Structure
- `Matrix.hpp`: Header file containing the `Matrix` class definition.
- `Matrix.cpp`: Implementation of the `Matrix` class methods.
- `experimenting and testing/`: Directory containing test files and usage examples.

## License
[MIT License](LICENSE) (Assuming MIT, please verify)
