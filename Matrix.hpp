#pragma once
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <tuple>
#include <numeric>
#include <limits>
#include <sstream>
#include <complex>

class Matrix {
    private:
        size_t rows;
        size_t cols;
        std::vector<double> A;

    public:

        // CONSTRUCTOR
        Matrix(const size_t rows, const size_t cols);
        Matrix(const size_t rows, const size_t cols, double val);
        Matrix(const std::vector<std::vector<double>>& input);
        static Matrix identity(size_t n);

        // BASIC OPERATIONS
        double& operator()(size_t row, size_t col);
        double operator()(size_t row, size_t col) const;
        size_t nRows() const {return rows;}
        size_t nCols() const {return cols;}
        std::tuple<size_t, size_t> shape() const;

        // OPERATIONS ON COLUMNS AND ROWS
        static void check_block(size_t rows, size_t cols, size_t r0, size_t c0, size_t r, size_t c, const char* who);
        std::vector<double> getColumn(size_t c, size_t start, size_t end) const;
        std::vector<double> getColumn(size_t c, size_t start = 0) const;
        void setColumn(const std::vector<double>& b, size_t k);
        void swapColumns(size_t i, size_t j);
        std::vector<double> getRow(size_t r, size_t start, size_t end) const;
        std::vector<double>getRow(size_t r, size_t start = 0) const;
        void setRow(const std::vector<double>& b, size_t k);
        void swapRows(size_t i, size_t j);

        // MATRIX OPERATIONS AND OPERATORS
        Matrix T() const;
        double trace() const;
        Matrix subMatrix(const size_t s_r, const size_t e_r, const size_t s_c, const size_t e_c) const;
        void set_subMatrix(const size_t s_r, const size_t s_c, const Matrix& M);
        Matrix operator*(const Matrix& other) const;
        void operator*=(const Matrix& other);
        std::vector<double> operator*(const std::vector<double>& b) const;
        Matrix operator*(double d) const;
        Matrix operator+(const Matrix& other) const;
        void operator+=(const Matrix& other);
        Matrix operator-(const Matrix& other) const;
        void operator-=(const Matrix& other);
        bool operator==(const Matrix& other) const;
        friend std::ostream& operator<<(std::ostream& os, const Matrix& M);
        double norm_F() const;    //Forbenius norm (squt(sum(pairwise product)))
        double determinant() const;
        Matrix inverse() const;

        // Decompositions

        std::pair<Matrix, Matrix> QR_ghram() const;
        std::pair<Matrix, Matrix> QR() const;
        std::tuple<Matrix, Matrix, std::vector<int>, int> LU() const;
        std::tuple<Matrix, Matrix, Matrix, std::vector<int>> LDV() const;
        Matrix cholesky() const;

        // Solving Linear Systems
        
        std::vector<double> back_sub(const std::vector<double>& b) const;
        std::vector<double> for_sub(const std::vector<double>& b) const;

        // OTHER FUNCTIONS

        bool isSymmetric() const;
        bool isDiagonal() const;
        bool isUpperTriangular() const;
        bool isLowerTriangular() const;
        double conditionNumber() const;

        //EIGENVALUES

        std::tuple<std::vector<std::complex<double>>, int> eigenValues(int Itr = 10000, double epsilon = 1e-10) const;
        double spectralRadius() const;
        //bool isStable(int maxItr = 10000, double tolerence = 1e-10) const;
};

std::ostream& operator<<(std::ostream& os, const Matrix& M);
std::ostream& operator<<(std::ostream& os, const std::vector<double>& v);
std::vector<double> operator+(const std::vector<double>& v1, const std::vector<double>& v2);
std::vector<double> operator-(const std::vector<double>& v1, const std::vector<double>& v2);
std::vector<double> operator*(const std::vector<double>& v1, double d);
double dot(const std::vector<double>& v1, const std::vector<double>& v2);
double norm(const std::vector<double>& v);
