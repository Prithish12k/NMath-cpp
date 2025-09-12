#include "../Matrix.hpp"

std::tuple<Matrix, Matrix, Matrix> upper_bidiagonal(Matrix& M) {
    const size_t n = M.nRows();
    const size_t m = M.nCols();

    size_t k = std::min(n,m);
    Matrix B = M;

    Matrix Q = Matrix::identity(n);
    Matrix P = Matrix::identity(m);

    for (size_t i {}; i < k; i++)
    {
        //Left householder
        std::vector<double> u_l = B.getColumn(i, i);
        double sign = (u_l[0] >= 0)? 1.0 : -1.0;
        double n_u_l = norm(u_l);
        u_l[0] += sign*n_u_l;
        n_u_l = norm(u_l);

        u_l = u_l*(1/n_u_l);

        Matrix w_l(n-i, 1);
        w_l.setColumn(u_l, 0);
        Matrix w_l_T(1, n-i);
        w_l_T.setRow(u_l, 0);

        Matrix Hsmall_l = Matrix::identity(n-i) - w_l*w_l_T*2.0;
        Matrix H_l = Matrix::identity(n);
        H_l.set_subMatrix(Hsmall_l, i, i);

        Q = Q*H_l;
        B = H_l*B;


        //Right Householder
        if (i == k-1) continue;
        std::vector<double> u_r = B.getRow(i, i+1);
        sign = (u_r[0] < 0) ? -1.0 : 1.0;
        double n_u_r = norm(u_r);
        u_r[0] += sign*n_u_r;
        n_u_r = norm(u_r);

        u_r = u_r*(1/n_u_r);

        Matrix w_r(m-i-1, 1);
        w_r.setColumn(u_r, 0);
        Matrix w_r_T(1, m-i-1);
        w_r_T.setRow(u_r, 0);

        Matrix Hsmall_r = Matrix::identity(m-i-1) - w_r*w_r_T*2.0;
        Matrix H_r = Matrix::identity(m);
        H_r.set_subMatrix(Hsmall_r, i+1, i+1);

        P = P*H_r;
        B = B*H_r;
    }

    for (size_t i {}; i < n; i++)
    {
        for (size_t j {}; j < n; j++)
        {
            if (std::fabs(Q(i, j)) < 1e-12) Q(i, j) = 0.0;
        }
    }

    for (size_t i {}; i < n; i++)
    {
        for (size_t j {}; j < m; j++)
        {
            if (std::fabs(B(i, j)) < 1e-12) B(i, j) = 0.0;
        }
    }

    for (size_t i {}; i < m; i++)
    {
        for (size_t j {}; j < m; j++)
        {
            if (std::fabs(P(i, j)) < 1e-12) P(i, j) = 0.0;
        }
    }
    return std::make_tuple(Q, B, P);
}

int main(void) {
    
    Matrix A({
        { 4, -2,  1,  0,  3},
        { 2,  5, -3,  1, -1},
        { 0,  2,  4, -2,  0},
        { 1, -1,  2,  3,  4},
        {-2,  0,  1, -3,  2}
    });

    std::cout << "A\n" << A;

    auto [Q, B, P] = upper_bidiagonal(A);
    Matrix P_T = P.T();

    std::cout << "Q_b\n" << Q;
    std::cout << "B\n" << B;
    std::cout << "P_b_T\n" << P_T;
    
    Matrix A_ = Q*B*P_T;

    for (size_t i {}; i < A_.nRows(); i++)
    {
        for (size_t j {}; j < A_.nCols(); j++)
        {
            if (std::fabs(A_(i, j)) < 1e-12) A_(i, j) = 0.0;
        }
    }

    std::cout << "\n\n" << "Q_b*B*P_b_T\n" << A_;
}