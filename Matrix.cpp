#include "Matrix.hpp"

// CONSTRUCTOR

Matrix::Matrix(const size_t row, const size_t col) : rows(row), cols(col), A(row*col, 0.0) {}
Matrix::Matrix(const size_t row, const size_t col, double val) : rows(row), cols(col), A(row*col, val) {}
Matrix::Matrix(const std::vector<std::vector<double>>& input) {
    if (input.empty() || input[0].empty())
        throw std::invalid_argument("Input matrix cannot be empty.");

    rows = input.size();
    cols = input[0].size();
    A.reserve(rows * cols);

    for (const auto& row : input) {
        if (row.size() != cols)  // ensure rectangular
            throw std::invalid_argument("All rows must have the same size.");
        A.insert(A.end(), row.begin(), row.end());
    }
}

Matrix Matrix::identity(size_t n) {
    Matrix I(n, n);

    for (size_t i {}; i < n; i++)
    {
        I(i, i) = 1.0;
    }

    return I;
}


// BASIC OPERATIONS
void Matrix::check_block(size_t rows, size_t cols, size_t r0, size_t c0, size_t r, size_t c, const char* who) {
    if (r == 0 || c == 0) {
        if (r0 > rows || c0 > cols)
            throw std::out_of_range(std::string(who) + ": origin past matrix");
        return;
    }
    if (r0 >= rows || c0 >= cols)
        throw std::out_of_range(std::string(who) + ": origin out of range");
    if (r > rows - r0 || c > cols - c0) {
        std::ostringstream oss;
        oss << who << ": block (" << r << "x" << c << ") at origin ("
            << r0 << "," << c0 << ") exceeds parent (" << rows << "x" << cols << ")";
        throw std::out_of_range(oss.str());
    }
}

double& Matrix::operator()(size_t row, size_t col) {
    return A[row*nCols() + col];
}

double Matrix::operator()(size_t row, size_t col) const {
    return A[row*nCols() + col];
}

std::tuple<size_t, size_t> Matrix::shape() const {
    return std::make_tuple(nRows(), nCols());
}

// OPERATIONS ON COLUMNS AND ROWS

std::vector<double> Matrix::getColumn(size_t k, size_t start, size_t end) const {
    if (k >= nCols()) throw std::out_of_range("Colums index out of range");
    if (end >= nRows()) throw std::out_of_range("End index out of range");
    if (start > end) throw std::invalid_argument("Start must be <= end");
    
    std::vector<double> v(end - start + 1);

    for (size_t i {start}; i <= end; i++)
    {
        v[i-start] = (*this)(i, k);
    }
    return v;
}

std::vector<double> Matrix::getColumn(size_t k, size_t start) const {
    return getColumn(k, start, nRows()-1);
}

void Matrix::setColumn(const std::vector<double>& b, size_t k) {
    if (k >= nCols())
    {
        throw std::invalid_argument("getColumns: invalid index.");
    }

    if (b.size() != nRows())
    {
        throw std::invalid_argument("getColumn: different column size.");
    }

    const size_t n = b.size();

    for (size_t i {}; i < n; i++)
    {
        (*this)(i,k) = b[i];
    }
}

void Matrix::swapColumns(size_t i, size_t j) {
    if (i >= nCols() || j >= nCols()) {
        throw std::out_of_range("swapColumns: Column index out of bounds");
    }

    const size_t n = nRows();

    for (size_t k {}; k < n; k++)
    {
        std::swap((*this)(k, i), (*this)(k, j));
    }
}

std::vector<double> Matrix::getRow(size_t r, size_t start, size_t end) const {
    if (r >= rows) throw std::out_of_range("getRow: Row index out of range");
    if (end >= nCols()) throw std::out_of_range("getRow: End index out of range");
    if (start > end) throw std::invalid_argument("getRow: Start must be <= end");

    std::vector<double> row(end - start + 1);

    for (size_t i {start}; i <= end; i++)
    {
        row[i-start] = (*this)(r, i);
    }

    return row;
}

std::vector<double> Matrix::getRow(size_t r, size_t start) const {
    return getRow(r, start, nCols()-1);
}

void Matrix::setRow(const std::vector<double>& b, size_t k) {
    if (k >= nRows()) {
        throw std::out_of_range("Invalid Index.");
    }

    if (b.size() != nCols()) {
        throw std::invalid_argument("different row size.");
    }

    const size_t n = nCols();

    for (size_t i {}; i < n; i++)
    {
        (*this)(k, i) = b[i];
    }
}

void Matrix::swapRows(size_t i, size_t j) {
        
    if (i >= nRows() || j >= nRows()) {
        throw std::out_of_range("Row index out of bounds in swapRows.");
    }

    const size_t m = nCols();

    for (size_t k {}; k < m; k++)
    {
        std::swap((*this)(i, k), (*this)(j, k));
    }
}


// MATRIX OPERATIONS

Matrix Matrix::T() const {
    const size_t r = nRows();
    const size_t c = nCols();

    Matrix t(c, r);

    for (size_t i {}; i < c; i++)
    {
        for (size_t j {}; j < r; j++)
        {
            t(i, j) = (*this)(j, i);
        }
    }

    return t;
}

double Matrix::trace() const {
    if (nRows() != nCols()) {
        throw std::invalid_argument("trace is only defined for square matrices,");
    }

    double tr {};

    for (size_t i {}; i < nRows(); i++)
    {
        tr += (*this)(i, i);
    }

    return tr;
}

Matrix Matrix::subMatrix(const size_t s_r, const size_t s_c, const size_t e_r, const size_t e_c) const {
    if (s_r > e_r || s_c > e_c)
        throw std::invalid_argument("subMatrix: start index greater than end index.");
    
    const size_t n = e_r - s_r + 1;
    const size_t m = e_c - s_c + 1;

    check_block(nRows(), nCols(), s_r, s_c, n, m, "subMatrix");

    Matrix Res(n, m);

    for (size_t i = s_r; i <= e_r; i++)
    {
        for (size_t j = s_c; j <= e_c; j++)
        {
            Res(i - s_r, j - s_c) = (*this)(i, j);
        }
    }

    return Res;
}

void Matrix::set_subMatrix(const Matrix& M, const size_t i, const size_t j) {
    if ((M.nRows() > this->nRows() - i) || (M.nCols() > this->nCols() - j)) {
        throw std::out_of_range(
            "set_subMatrix: submatrix " + std::to_string(M.nRows()) + "x" + std::to_string(M.nCols()) +
            " does not fit at (" + std::to_string(i) + "," + std::to_string(j) + 
            ") in matrix of size " + std::to_string(this->nRows()) + "x" + std::to_string(this->nCols())
        );
    }

    for (size_t r {}; r < M.nRows(); r++)
    {
        for (size_t c {}; c < M.nCols(); c++)
        {
            (*this)(r + i, c + j) = M(r, c);
        }
    }
}

Matrix Matrix::operator*(const Matrix& other) const {
    size_t r1 = nRows();
    size_t c1 = nCols();

    size_t r2 = other.nRows();
    size_t c2 = other.nCols();

    if (c1 != r2)
    {
        throw std::invalid_argument("Matrix dimensions incompatible for multiplication.");
    }

    Matrix m(r1, c2);

    for (size_t i {}; i < r1; i++)
    {
        for (size_t j {}; j < c2; j++)
        {
            for (size_t k {}; k < c1; k++)
            {
                m(i, j) += (*this)(i, k)*other(k, j);
            }
        }
    }

    return m;
}

std::vector<double> Matrix::operator*(const std::vector<double>& b) const {
    size_t n = b.size();
    size_t r = nRows();

    if (n != nCols())
    {
        throw std::invalid_argument("Matrix, Vector dimensions incompatible for multiplication.");
    }

    std::vector<double> res(r);

    for (size_t i {}; i < r; i++)
    {
        for (size_t j {}; j < n; j++)
        {
            res[i] += (*this)(i, j)*b[j];
        }
    }

    return res;
}

Matrix Matrix::operator*(double d) const {
    Matrix m(*this);

    const size_t r = nRows();
    const size_t c = nCols();

    for (size_t i {}; i < r; i++)
    {
        for (size_t j {}; j < c; j++)
        {
            m(i, j) *= d;
        }
    }

    return m;
}

Matrix Matrix::operator+(const Matrix& other) const {
    size_t r1 = nRows();
    size_t c1 = nCols();

    size_t r2 = other.nRows();
    size_t c2 = other.nCols();

    if ((r1 != r2) || (c1 != c2))
    {
        throw std::invalid_argument("Matrix dimensions incompatible for addition.");
    }

    Matrix m(r1, c1);

    for (size_t i {}; i < r1; i++)
    {
        for (size_t j {}; j < c1; j++)
        {
            m(i, j) = (*this)(i, j) + other(i, j);
        }
    }

    return m;
}

Matrix Matrix::operator-(const Matrix& other) const {
    size_t r1 = nRows();
    size_t c1 = nCols();

    size_t r2 = other.nRows();
    size_t c2 = other.nCols();

    if ((r1 != r2) || (c1 != c2))
    {
        throw std::invalid_argument("Matrix dimensions incompatible for subtraction.");
    }

    Matrix m(r1, c1);

    for (size_t i {}; i < r1; i++)
    {
        for (size_t j {}; j < c1; j++)
        {
            m(i, j) = (*this)(i, j) - other(i, j);
        }
    }

    return m;
}

bool Matrix::operator==(const Matrix& other) const {
    if (this->nCols() != other.nCols() || this->nRows() != other.nRows()) return false;

    const size_t n = this->nRows();
    const size_t m = this->nCols();

    for (size_t i {}; i < n; i++)
    {
        for (size_t j {}; j < m; j++)
        {
            if (fabs((*this)(i, j) - other(i, j)) > 1e-9) return false;
        }
    }

    return true;
}

std::ostream& operator<<(std::ostream& os, const Matrix& M) {
    for (size_t i = 0; i < M.nRows(); i++) {
        for (size_t j = 0; j < M.nCols(); j++) {
            os << M(i, j) << " ";
        }
        os << "\n";
    }
    return os;
}


double Matrix::norm_F() const {   //Forbeinis Norm
    const size_t n = nRows();
    const size_t m = nCols();

    double sum {};

    for (size_t i {}; i < n; i++)
    {
        for (size_t j {}; j < m; j++)
        {
            sum += (*this)(i, j)*(*this)(i, j);
        }
    }

    return std::sqrt(sum);
}

double Matrix::determinant() const {
    if (this->nRows() != this->nCols())
    {
        throw std::invalid_argument("Determinant only defined for square matrices.");
    }

    if (nCols() == 0) return 1.0;     //empty matrix determinant convention.
    if (nCols() == 1) return (*this)(0, 0);
    if (nCols() == 2) return ((*this)(0, 0)*(*this)(1, 1) - (*this)(0, 1)*(*this)(1, 0));

    try {
        auto [L, U, P, swaps] = this->LU();

        // PA = LU
        // A = P^(-1)*L*U => det(A) = det(P^(-1))*det(L)*det(U)
        // det(P^(-1)) = (-1)^(number of swaps)
        // det(L) = 1.0
        // det(U) = product(diag(U))

        double det_U = 1.0;
        for (size_t i {}; i < nRows(); i++)
        {
            det_U *= U(i, i);
        }

        return (swaps % 2 == 0 ? 1 : -1)*det_U;

    } catch(std::runtime_error&) {

        return 0.0;
    }
}

Matrix Matrix::inverse() const {
    if (nRows() != nCols())
    {
        throw std::invalid_argument("Inverse only defined for square Matrices.");
    }

    const size_t n = nRows();

    double det = this->determinant();
    if (fabs(det) < 1e-12)
    {
        throw std::invalid_argument("Singular Matrix.");
    }

    try {

        auto [L, U, P, swaps] = this->LU();

        Matrix inv(n, n);

        for (size_t col {}; col < n; col++)
        {
            std::vector<double> e(n, 0.0);
            e[col] = 1.0;
            
            std::vector<double> b(n);
            for (size_t i {}; i < n; i++)
            {
                b[i] = e[P[i]];
            }

            std::vector<double> y = L.for_sub(b);
            std::vector<double> x = U.back_sub(y);

            inv.setColumn(x, col);
        }

        return inv;
    } catch (const std::runtime_error& e) {
        throw std::runtime_error("Failed to compute inverse: " + std::string(e.what()));
    }
}


// DECOMPOSITIONS

std::pair<Matrix, Matrix> Matrix::QR_ghram() const {
    
    const size_t n = nRows();
    const size_t m = nCols();

    Matrix Q(n, m);
    Matrix R(m, m);

    for (size_t j {}; j < m; j++)
    {
        std::vector<double> aj = getColumn(j);

        for (size_t i {}; i < j; i++)
        {
            std::vector<double> qi = Q.getColumn(i);
            double inner = dot(aj, qi);
            R(i, j) = inner;
            aj = aj-(qi*inner);
        }

        double norm_aj = norm(aj);
        R(j, j) = norm_aj;

        if (norm_aj > 1e-14) {
            aj = aj*(1.0/norm_aj);
            Q.setColumn(aj, j);
        }

        else {
            Q.setColumn(std::vector<double>(n, 0.0), j);
        }
    }

    return {Q, R};
}

std::pair<Matrix, Matrix> Matrix::QR() const {
    Matrix R = *this;
    
    const size_t n = R.nRows();
    const size_t m = R.nCols();

    size_t count = std::min(n, m);

    Matrix Q = Matrix::identity(n);

    for (size_t i {}; i < count; i++)
    {
        std::vector<double> u = R.getColumn(i, i);

        int alpha = u[0] < 0 ? -1 : 1;
        double n_u = norm(u);
        
        std::vector<double> v = u;
        v[0] += alpha*n_u;
        double n_v = norm(v);

        v = v*(1/n_v);
        
        Matrix w(n-i, 1);
        w.setColumn(v, 0);
        Matrix w_T(1, n-i);
        w_T.setRow(v, 0);

        Matrix Hsmall = Matrix::identity(n-i) - w*w_T*2.0;
        Matrix H = Matrix::identity(n);
        H.set_subMatrix(Hsmall, i, i);

        Q = Q*H;
        R = H*R;
    }

    if (n >= m)
    {
        return {Q.subMatrix(0, 0, n-1, m-1), R.subMatrix(0, 0, m-1, m-1)};
    }

    else return {Q, R};
}

std::tuple<Matrix, Matrix, std::vector<int>, int> Matrix::LU() const {
    if (nCols() != nRows()) 
    {
        throw std::invalid_argument("Not a square Matrix.");
    }

    const size_t n = nCols();

    Matrix L(n, n);
    Matrix U = *this;
    std::vector<int> P(n);
    iota(P.begin(), P.end(), 0);

    for (size_t i {}; i < n; i++)
    {
        L(i, i) = 1.0;
    }

    int swaps {};
    for (size_t i {}; i < n; i++)
    {
        size_t mInd = i;
        for (size_t j {i+1}; j < n; j++)
        {
            mInd = (fabs(U(mInd, i)) < fabs(U(j, i)) ? j : mInd);
        }

        if (mInd != i)
        {
            swaps++;
            U.swapRows(i, mInd);
            std::swap(P[i], P[mInd]);
            
            for (size_t k {}; k < i; k++)
            {
                std::swap(L(i, k), L(mInd, k));
            }
        }

        if (fabs(U(i, i)) < 1e-12)
        {
            throw std::runtime_error("zero-pivot.\n");
        }

        for (size_t j {i+1}; j < n; j++)
        {
            L(j, i) = U(j, i)/U(i, i);

            for (size_t k {i}; k < n; k++)
            {
                U(j, k) -= L(j, i)*U(i, k);
            }
        }
    }

    return std::make_tuple(L, U, P, swaps);
}

std::tuple<Matrix, Matrix, Matrix, std::vector<int>> Matrix::LDV() const {
    
    Matrix M = *this;
    auto [L, U, P, swaps] = M.LU();

    const size_t n = U.nRows();

    Matrix D(n, n);
    Matrix D_inv(n, n);

    for (size_t i {}; i < n; i++)
    {
        D(i, i) = U(i, i);
        D_inv(i, i) = 1/U(i, i);
    }

    Matrix V = D_inv*U;
    
    return std::make_tuple(L, D, V, P);
}

Matrix Matrix::cholesky() const {
    if (nCols() != nRows())
    {
        throw std::invalid_argument("non-square Matrix.");
    }

    Matrix M = *this;

    if (!M.isSymmetric()) 
    {
        throw std::invalid_argument("The matrix is not symmetric,");
    }

    const size_t n = nRows();

    Matrix L(n, n);

    for (size_t i {}; i < n; i++)
    {
        double sum {};

        for (size_t k {}; k < i; k++)
        {
            sum += L(i, k)*L(i, k);
        }

        double val = M(i, i) - sum;

        if (val <= 0)
        {
            throw std::invalid_argument("Matrix is not positive definite.");
        }

        L(i, i) = std::sqrt(val);

        for (size_t j {i+1}; j < n; j++)
        {
            sum = 0.0;
            for (size_t k {}; k < i; k++)
            {
                sum += L(j, k)*L(i, k);
            }

            L(j, i) = (M(j, i) - sum)/L(i, i);
        }
    }

    return L;
}


// SOLVING LINEAR SYSTEMS

std::vector<double> Matrix::back_sub(const std::vector<double>& b) const {
    const size_t n = b.size();

    if (n != nRows())
    {
        throw std::invalid_argument("invalid: length of input and output dont match.");
    }

    if (std::fabs((*this)(n-1, n-1)) < 1e-12) {
            throw std::runtime_error("Zero pivot encountered in back substitution.");
    }

    std::vector<double> x(n);
    x[n-1] = b[n-1]/(*this)(n-1, n-1);

    for (int i = n-2; i >= 0; i--)
    {
        if (std::fabs((*this)(i, i)) < 1e-12) {
            throw std::runtime_error("Zero pivot encountered in back substitution.");
        }

        x[i] = b[i];

        for (size_t j = i+1; j < n; j++)
        {
            x[i] -= (*this)(i, j)*x[j];
        }

        x[i] = x[i]/(*this)(i, i);
    }

    return x;
}

std::vector<double> Matrix::for_sub(const std::vector<double>& b) const {
    const size_t n = b.size();

    if (n != nRows())
    {
        throw std::invalid_argument("invalid, length of input and output dont match.");
    }

    if (std::fabs((*this)(0, 0)) < 1e-12) {
            throw std::runtime_error("Zero pivot encountered in forward substitution.");
    }

    std::vector<double> x(n);
    x[0] = b[0]/(*this)(0, 0);

    for (size_t i {1}; i < n; i++)
    {
        if (std::fabs((*this)(i, i)) < 1e-12) {
            throw std::runtime_error("Zero pivot encountered in forward substitution.");
        }

        x[i] = b[i];

        for (size_t j {}; j < i; j++)
        {
            x[i] -= (*this)(i, j)*x[j];
        }

        x[i] = x[i]/(*this)(i, i);
    }

    return x;
}

// OTHER FUNCTIONS

bool Matrix::isSymmetric() const {
    if (this->nCols() != this->nRows())
    {
        throw std::invalid_argument("Not a square Matrix.");
    }

    const size_t n = this->nCols();

    for (size_t i {}; i < n; i++)
    {
        for (size_t j {}; j < n; j++)
        {
            if (fabs((*this)(i, j) - (*this)(j, i)) > 1e-9) return false;
        }
    }

    return true;
}

bool Matrix::isDiagonal() const {
    if (nCols() != nRows()) return false;

    const size_t n = nCols();

    for (size_t i {}; i < n; i++)
    {
        for (size_t j {}; j < n; j++)
        {
            if ((i != j) && fabs((*this)(i, j)) > 1e-12) return false;
        }
    }

    return true;
}

bool Matrix::isUpperTriangular() const {
    if (nCols() != nRows()) return false;

    const size_t n = nCols();

    for (size_t i {1}; i < n; i++)
    {
        for (size_t j {}; j < i; j++)
        {
            if (fabs((*this)(i, j)) > 1e-12) return false;
        }
    }

    return true;
}

bool Matrix::isLowerTriangular() const {
    if (nCols() != nRows()) return false;

    const size_t n = nCols();

    for (size_t i {}; i < n; i++)
    {
        for (size_t j {i+1}; j < n; j++)
        {
            if (fabs((*this)(i, j)) > 1e-12) return false;
        }
    }

    return true;
}

double Matrix::conditionNumber() const {
    if (nRows() != nCols()) {
        throw std::invalid_argument("Condition number only defined for square matrices.");
    }
    
    try {
        Matrix inv = this->inverse();
        return this->norm_F() * inv.norm_F();
    } catch (const std::runtime_error&) {
        return std::numeric_limits<double>::infinity(); // Singular matrix
    }
}

//EIGENVALUE CALCULATION

std::tuple<std::vector<std::complex<double>>, int> Matrix::eigenValues(int Itr, double epsilon) const {
    size_t n = nRows();

    auto leftTriNorm = [&](Matrix& T) {

        double norm {};

        for (size_t i {1}; i < T.nRows(); i++)
        {
            for (size_t j {}; j < i; j++)
            {
                norm += T(i, j)*T(i, j);
            }
        }

        return std::sqrt(norm);
    };

    auto wilkinson_factor = [&](Matrix& T) -> double {
        size_t n = T.nRows();

        double a = T(n-2, n-2);
        double b = T(n-2, n-1);
        double c = T(n-1, n-2);
        double d = T(n-1, n-1);

        double Dis2 = ((a-d)*(a-d))/4.0 + b*c;

        if (Dis2 < 0 && std::abs(Dis2) < 1e-14) Dis2 = 0.0;

        if (Dis2 < 0) return d;

        double l1, l2;
        l1 = l2 = (a+d)/2;

        Dis2 = std::sqrt(Dis2);

        l1 += Dis2;
        l2 -= Dis2;

        double res = std::abs(l1 - d) > std::abs(l2 - d) ? l2 : l1;
        return 0.9*res;
    };

    Matrix A = (*this);
    Matrix I = Matrix::identity(n);
    double prevNorm = leftTriNorm(A);

    int iterations {};
    for (int i = 0; i < Itr; i++)
    {
        iterations++;
        double u = wilkinson_factor(A);

        auto [Q, R] = (A - I*u).QR();
        A = R*Q + I*u;

        double currNorm = leftTriNorm(A);

        if (currNorm < epsilon) break;
        if (iterations > 1 && std::abs(currNorm - prevNorm) / std::max(prevNorm, 1e-15) < epsilon) break;


        prevNorm = currNorm;
    }
    
    std::vector<std::complex<double>> eig(n);

    size_t i {};

    while (i < n)
    {
        if (i == n-1)
        {
            eig[i] = {A(i, i), 0.0};
            i++;
        }

        else if (std::abs(A(i+1, i)) < epsilon)
        {
            eig[i] = {A(i, i), 0.0};
            i++;
        }

        else
        {
            double a = A(i, i);
            double b = A(i, i+1);
            double c = A(i+1, i);
            double d = A(i+1, i+1);

            double r = (a+d)/2;
            double disc = (((a-d)*(a-d))/4 + b*c);

            if (disc < 0)
            {
                disc = std::sqrt(-disc);
                eig[i] = {r, disc};
                eig[i+1] = {r, -disc};
            }

            else
            {
                disc = std::sqrt(disc);
                eig[i] = {r + disc, 0.0};
                eig[i+1] = {r - disc, 0.0};
            }
            i += 2;
        }
    }

    return {eig, iterations};
}

double Matrix::spectralRadius() const {
    auto [eig, ite] = (*this).eigenValues();
    
    if (eig.empty()) return 0.0;
    
    double max_abs = 0.0;
    for (const auto& lambda : eig) {
        max_abs = std::max(max_abs, std::abs(lambda));
    }
    return max_abs;
}


//FUNCTIONS FOR VECTORS
std::ostream& operator<<(std::ostream& os, const std::vector<double>& v) {
    if (v.empty()) {
        return os << "[]";
    }

    os << "[";
    for (size_t i = 0; i < v.size() - 1; i++) {
        os << v[i] << ", ";
    }
    os << v.back() << "]";
    return os;
}

std::vector<double> operator+(const std::vector<double>& v1, const std::vector<double>& v2) {
    if (v1.size() != v2.size())
    {
        throw std::invalid_argument("different size");
    }

    const size_t n = v1.size();

    std::vector<double> res(n);

    for (size_t i {}; i < n; i++)
    {
        res[i] = v1[i] + v2[i];
    }

    return res;
}

std::vector<double> operator-(const std::vector<double>& v1, const std::vector<double>& v2) {
    if (v1.size() != v2.size())
    {
        throw std::invalid_argument("different size");
    }

    const size_t n = v1.size();

    std::vector<double> res(n);

    for (size_t i {}; i < n; i++)
    {
        res[i] = v1[i] - v2[i];
    }

    return res;
}

std::vector<double> operator*(const std::vector<double>& v1, double d) {
    const size_t n = v1.size();

    std::vector<double> res(n);

    for (size_t i {}; i < n; i++)
    {
        res[i] = d*v1[i];
    }

    return res;
}

double dot(const std::vector<double>& v1, const std::vector<double>& v2) {
    if (v1.size() != v2.size())
    {
        throw std::invalid_argument("Invalid: length of vectors is different.");
    }

    const size_t n = v1.size();

    double res {0.0};

    for (size_t i {}; i < n; i++)
    {
        res += v1[i]*v2[i];
    }

    return res;
}

double norm(const std::vector<double>& v)
{
    return std::sqrt(dot(v, v));
}

