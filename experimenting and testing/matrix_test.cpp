#include "Matrix.hpp"
#include <iostream>
#include <iomanip>
#include <cassert>
#include <vector>

// Helper function to check if two doubles are approximately equal
bool isApproxEqual(double a, double b, double tolerance = 1e-9) {
    return std::abs(a - b) < tolerance;
}

// Helper function to check if two matrices are approximately equal
bool matricesEqual(const Matrix& A, const Matrix& B, double tolerance = 1e-9) {
    if (A.nRows() != B.nRows() || A.nCols() != B.nCols()) return false;
    
    for (size_t i = 0; i < A.nRows(); ++i) {
        for (size_t j = 0; j < A.nCols(); ++j) {
            if (!isApproxEqual(A(i, j), B(i, j), tolerance)) {
                return false;
            }
        }
    }
    return true;
}

void testConstructors() {
    std::cout << "=== Testing Constructors ===" << std::endl;
    
    // Test 1: Default constructor with dimensions
    Matrix A(3, 4);
    assert(A.nRows() == 3 && A.nCols() == 4);
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            assert(A(i, j) == 0.0);
        }
    }
    std::cout << "✓ Default constructor passed" << std::endl;
    
    // Test 2: Constructor with value
    Matrix B(2, 3, 5.5);
    assert(B.nRows() == 2 && B.nCols() == 3);
    for (size_t i = 0; i < 2; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            assert(B(i, j) == 5.5);
        }
    }
    std::cout << "✓ Value constructor passed" << std::endl;
    
    // Test 3: Constructor from vector
    std::vector<std::vector<double>> data = {{1, 2, 3}, {4, 5, 6}};
    Matrix C(data);
    assert(C.nRows() == 2 && C.nCols() == 3);
    assert(C(0, 0) == 1 && C(0, 1) == 2 && C(0, 2) == 3);
    assert(C(1, 0) == 4 && C(1, 1) == 5 && C(1, 2) == 6);
    std::cout << "✓ Vector constructor passed" << std::endl;
    
    // Test 4: Identity matrix
    Matrix I = Matrix::identity(4);
    assert(I.nRows() == 4 && I.nCols() == 4);
    for (size_t i = 0; i < 4; ++i) {
        for (size_t j = 0; j < 4; ++j) {
            if (i == j) assert(I(i, j) == 1.0);
            else assert(I(i, j) == 0.0);
        }
    }
    std::cout << "✓ Identity constructor passed" << std::endl;
}

void testBasicOperations() {
    std::cout << "\n=== Testing Basic Operations ===" << std::endl;
    
    Matrix A({{1, 2, 3}, {4, 5, 6}});
    
    // Test shape
    auto [rows, cols] = A.shape();
    assert(rows == 2 && cols == 3);
    std::cout << "✓ Shape function passed" << std::endl;
    
    // Test element access
    assert(A(0, 1) == 2);
    A(0, 1) = 10;
    assert(A(0, 1) == 10);
    A(0, 1) = 2; // restore
    std::cout << "✓ Element access passed" << std::endl;
}

void testRowColumnOperations() {
    std::cout << "\n=== Testing Row/Column Operations ===" << std::endl;
    
    Matrix A({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}});
    
    // Test getColumn
    std::vector<double> col1 = A.getColumn(1);
    assert(col1.size() == 3);
    assert(col1[0] == 2 && col1[1] == 5 && col1[2] == 8);
    std::cout << "✓ getColumn passed" << std::endl;
    
    // Test setColumn
    std::vector<double> newCol = {10, 11, 12};
    A.setColumn(newCol, 1);
    assert(A(0, 1) == 10 && A(1, 1) == 11 && A(2, 1) == 12);
    A.setColumn({2, 5, 8}, 1); // restore
    std::cout << "✓ setColumn passed" << std::endl;
    
    // Test getRow
    std::vector<double> row1 = A.getRow(1);
    assert(row1.size() == 3);
    assert(row1[0] == 4 && row1[1] == 5 && row1[2] == 6);
    std::cout << "✓ getRow passed" << std::endl;
    
    // Test setRow
    std::vector<double> newRow = {40, 50, 60};
    A.setRow(newRow, 1);
    assert(A(1, 0) == 40 && A(1, 1) == 50 && A(1, 2) == 60);
    A.setRow({4, 5, 6}, 1); // restore
    std::cout << "✓ setRow passed" << std::endl;
    
    // Test swapColumns
    Matrix B = A; // copy
    B.swapColumns(0, 2);
    assert(B(0, 0) == 3 && B(0, 2) == 1);
    assert(B(1, 0) == 6 && B(1, 2) == 4);
    std::cout << "✓ swapColumns passed" << std::endl;
    
    // Test swapRows
    Matrix C = A; // copy
    C.swapRows(0, 2);
    assert(C(0, 0) == 7 && C(0, 1) == 8 && C(0, 2) == 9);
    assert(C(2, 0) == 1 && C(2, 1) == 2 && C(2, 2) == 3);
    std::cout << "✓ swapRows passed" << std::endl;
}

void testMatrixOperations() {
    std::cout << "\n=== Testing Matrix Operations ===" << std::endl;
    
    // Test transpose
    Matrix A({{1, 2, 3}, {4, 5, 6}});
    Matrix AT = A.T();
    assert(AT.nRows() == 3 && AT.nCols() == 2);
    assert(AT(0, 0) == 1 && AT(0, 1) == 4);
    assert(AT(1, 0) == 2 && AT(1, 1) == 5);
    assert(AT(2, 0) == 3 && AT(2, 1) == 6);
    std::cout << "✓ Transpose passed" << std::endl;
    
    // Test trace
    Matrix B({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}});
    double tr = B.trace();
    assert(isApproxEqual(tr, 15.0)); // 1 + 5 + 9
    std::cout << "✓ Trace passed" << std::endl;
    
    // Test matrix multiplication
    Matrix C({{1, 2}, {3, 4}});
    Matrix D({{2, 0}, {1, 2}});
    Matrix CD = C * D;
    assert(CD(0, 0) == 4 && CD(0, 1) == 4);
    assert(CD(1, 0) == 10 && CD(1, 1) == 8);
    std::cout << "✓ Matrix multiplication passed" << std::endl;
    
    // Test matrix-vector multiplication
    std::vector<double> v = {1, 2};
    std::vector<double> Cv = C * v;
    assert(Cv.size() == 2);
    assert(Cv[0] == 5 && Cv[1] == 11); // [1*1+2*2, 3*1+4*2]
    std::cout << "✓ Matrix-vector multiplication passed" << std::endl;
    
    // Test scalar multiplication
    Matrix sC = C * 2.0;
    assert(sC(0, 0) == 2 && sC(0, 1) == 4);
    assert(sC(1, 0) == 6 && sC(1, 1) == 8);
    std::cout << "✓ Scalar multiplication passed" << std::endl;
    
    // Test matrix addition
    Matrix sum = C + D;
    assert(sum(0, 0) == 3 && sum(0, 1) == 2);
    assert(sum(1, 0) == 4 && sum(1, 1) == 6);
    std::cout << "✓ Matrix addition passed" << std::endl;
    
    // Test matrix subtraction
    Matrix diff = C - D;
    assert(diff(0, 0) == -1 && diff(0, 1) == 2);
    assert(diff(1, 0) == 2 && diff(1, 1) == 2);
    std::cout << "✓ Matrix subtraction passed" << std::endl;
    
    // Test matrix equality
    Matrix C2 = C;
    assert(C == C2);
    C2(0, 0) = 99;
    assert(!(C == C2));
    std::cout << "✓ Matrix equality passed" << std::endl;
    
    // Test Frobenius norm
    Matrix E({{3, 4}, {0, 0}});
    double norm_E = E.norm_F();
    assert(isApproxEqual(norm_E, 5.0)); // sqrt(3^2 + 4^2)
    std::cout << "✓ Frobenius norm passed" << std::endl;
}

void testMatrixProperties() {
    std::cout << "\n=== Testing Matrix Properties ===" << std::endl;
    
    // Test isDiagonal
    Matrix diag({{2, 0, 0}, {0, 3, 0}, {0, 0, 4}});
    assert(diag.isDiagonal());
    
    Matrix nonDiag({{1, 1, 0}, {0, 2, 0}, {0, 0, 3}});
    assert(!nonDiag.isDiagonal());
    std::cout << "✓ isDiagonal passed" << std::endl;
    
    // Test isUpperTriangular
    Matrix upper({{1, 2, 3}, {0, 4, 5}, {0, 0, 6}});
    assert(upper.isUpperTriangular());
    
    Matrix notUpper({{1, 2, 3}, {1, 4, 5}, {0, 0, 6}});
    assert(!notUpper.isUpperTriangular());
    std::cout << "✓ isUpperTriangular passed" << std::endl;
    
    // Test isLowerTriangular
    Matrix lower({{1, 0, 0}, {2, 3, 0}, {4, 5, 6}});
    assert(lower.isLowerTriangular());
    
    Matrix notLower({{1, 0, 0}, {2, 3, 1}, {4, 5, 6}});
    assert(!notLower.isLowerTriangular());
    std::cout << "✓ isLowerTriangular passed" << std::endl;
    
    // Test isSymmetric
    Matrix sym({{1, 2, 3}, {2, 4, 5}, {3, 5, 6}});
    assert(sym.isSymmetric());
    
    Matrix nonSym({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}});
    assert(!nonSym.isSymmetric());
    std::cout << "✓ isSymmetric passed" << std::endl;
}

void testDeterminantAndInverse() {
    std::cout << "\n=== Testing Determinant and Inverse ===" << std::endl;
    
    // Test 2x2 determinant
    Matrix A({{2, 1}, {1, 1}});
    double det_A = A.determinant();
    assert(isApproxEqual(det_A, 1.0)); // 2*1 - 1*1 = 1
    std::cout << "✓ 2x2 determinant passed" << std::endl;
    
    // Test 3x3 determinant
    Matrix B({{1, 2, 3}, {0, 1, 4}, {5, 6, 0}});
    double det_B = B.determinant();
    assert(isApproxEqual(det_B, 1.0)); // Should be 1
    std::cout << "✓ 3x3 determinant passed" << std::endl;
    
    // Test inverse
    Matrix inv_A = A.inverse();
    Matrix I2 = A * inv_A;
    Matrix identity2 = Matrix::identity(2);
    assert(matricesEqual(I2, identity2, 1e-10));
    std::cout << "✓ 2x2 inverse passed" << std::endl;
    
    // Test larger inverse
    Matrix C({{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}});
    Matrix inv_C = C.inverse();
    Matrix I3 = C * inv_C;
    Matrix identity3 = Matrix::identity(3);
    assert(matricesEqual(I3, identity3, 1e-10));
    std::cout << "✓ 3x3 inverse passed" << std::endl;
    
    // Test singular matrix
    Matrix singular({{1, 2}, {2, 4}});
    assert(isApproxEqual(singular.determinant(), 0.0));
    
    try {
        Matrix inv_singular = singular.inverse();
        assert(false); // Should not reach here
    } catch (const std::invalid_argument&) {
        std::cout << "✓ Singular matrix detection passed" << std::endl;
    }
}

void testDecompositions() {
    std::cout << "\n=== Testing Matrix Decompositions ===" << std::endl;
    
    // Test LU decomposition
    Matrix A({{4, 3}, {6, 3}});
    auto [L, U, P, swaps] = A.LU();
    
    // Reconstruct PA
    Matrix PA(2, 2);
    for (size_t i = 0; i < 2; ++i) {
        for (size_t j = 0; j < 2; ++j) {
            PA(i, j) = A(P[i], j);
        }
    }
    
    Matrix LU = L * U;
    assert(matricesEqual(PA, LU, 1e-10));
    std::cout << "✓ LU decomposition passed" << std::endl;
    
    // Test QR decomposition
    Matrix B({{1, 1}, {1, 0}, {0, 1}});
    auto [Q, R] = B.QR();
    Matrix QR = Q * R;
    assert(matricesEqual(B, QR, 1e-10));
    std::cout << "✓ QR decomposition passed" << std::endl;
    
    // Test Cholesky decomposition
    Matrix spd({{4, 2}, {2, 3}}); // Symmetric positive definite
    Matrix L_chol = spd.cholesky();
    Matrix LLT = L_chol * L_chol.T();
    assert(matricesEqual(spd, LLT, 1e-10));
    std::cout << "✓ Cholesky decomposition passed" << std::endl;
}

void testLinearSystems() {
    std::cout << "\n=== Testing Linear System Solvers ===" << std::endl;
    
    // Test forward substitution
    Matrix L({{1, 0, 0}, {2, 1, 0}, {3, 4, 1}});
    std::vector<double> b = {1, 3, 10};
    std::vector<double> y = L.for_sub(b);
    std::vector<double> Ly = L * y;
    
    for (size_t i = 0; i < b.size(); ++i) {
        assert(isApproxEqual(Ly[i], b[i]));
    }
    std::cout << "✓ Forward substitution passed" << std::endl;
    
    // Test backward substitution
    Matrix U({{2, 1, 3}, {0, 3, 1}, {0, 0, 2}});
    std::vector<double> c = {8, 7, 4};
    std::vector<double> x = U.back_sub(c);
    std::vector<double> Ux = U * x;
    
    for (size_t i = 0; i < c.size(); ++i) {
        assert(isApproxEqual(Ux[i], c[i]));
    }
    std::cout << "✓ Backward substitution passed" << std::endl;
}

void testVectorOperations() {
    std::cout << "\n=== Testing Vector Operations ===" << std::endl;
    
    std::vector<double> v1 = {1, 2, 3};
    std::vector<double> v2 = {4, 5, 6};
    
    // Test vector addition
    std::vector<double> sum = v1 + v2;
    assert(sum[0] == 5 && sum[1] == 7 && sum[2] == 9);
    std::cout << "✓ Vector addition passed" << std::endl;
    
    // Test vector subtraction
    std::vector<double> diff = v2 - v1;
    assert(diff[0] == 3 && diff[1] == 3 && diff[2] == 3);
    std::cout << "✓ Vector subtraction passed" << std::endl;
    
    // Test scalar multiplication
    std::vector<double> scaled = v1 * 2.0;
    assert(scaled[0] == 2 && scaled[1] == 4 && scaled[2] == 6);
    std::cout << "✓ Vector scalar multiplication passed" << std::endl;
    
    // Test dot product
    double dotProd = dot(v1, v2);
    assert(isApproxEqual(dotProd, 32.0)); // 1*4 + 2*5 + 3*6 = 32
    std::cout << "✓ Dot product passed" << std::endl;
    
    // Test norm
    std::vector<double> v3 = {3, 4, 0};
    double normV3 = norm(v3);
    assert(isApproxEqual(normV3, 5.0)); // sqrt(3^2 + 4^2)
    std::cout << "✓ Vector norm passed" << std::endl;
}

void testExceptionHandling() {
    std::cout << "\n=== Testing Exception Handling ===" << std::endl;
    
    Matrix A({{1, 2}, {3, 4}});           // 2×2 matrix
    Matrix B({{1, 2, 3}, {4, 5, 6}});     // 2×3 matrix  
    Matrix C({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}); // 3×3 matrix
    
    // Test dimension mismatch in multiplication (2×2 * 3×3 should fail)
    try {
        Matrix D = A * C;  // 2×2 * 3×3 - should fail since 2 ≠ 3
        assert(false);
    } catch (const std::invalid_argument&) {
        std::cout << "✓ Matrix multiplication dimension check passed" << std::endl;
    }
    
    // Test out of bounds access
    try {
        std::vector<double> col = A.getColumn(5);
        assert(false);
    } catch (const std::invalid_argument&) {
        std::cout << "✓ Out of bounds column access check passed" << std::endl;
    }
    
    // Test non-square matrix operations
    try {
        double det = B.determinant();
        assert(false);
    } catch (const std::invalid_argument&) {
        std::cout << "✓ Non-square determinant check passed" << std::endl;
    }
}

int main() {
    std::cout << std::fixed << std::setprecision(10);
    
    try {
        testConstructors();
        testBasicOperations();
        testRowColumnOperations();
        testMatrixOperations();
        testMatrixProperties();
        testDeterminantAndInverse();
        testDecompositions();
        testLinearSystems();
        testVectorOperations();
        testExceptionHandling();
        
        std::cout << "\n🎉 ALL TESTS PASSED! 🎉" << std::endl;
        std::cout << "Your Matrix class implementation is working correctly!" << std::endl;
        
    } catch (const std::exception& e) {
        std::cerr << "\n❌ Test failed with error: " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "\n❌ Test failed with unknown error!" << std::endl;
        return 1;
    }
    
    return 0;
}