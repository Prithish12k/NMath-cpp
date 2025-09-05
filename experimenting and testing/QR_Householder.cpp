#include "Matrix.hpp"
#include <iostream>

int main(void) 
{
    Matrix A(3, 2);
    A(0,0) = 12;  A(0,1) = -51;
    A(1,0) =  6;  A(1,1) = 167;
    A(2,0) = -4;  A(2,1) =  24;

    auto [Q, R] = A.QR();
    auto [Q1, R1] = A.QR_ghram();

    std::cout << "A =\n" << A;
    std::cout << "Q =\n" << Q;
    std::cout << "Q1 =\n" << Q1;
    std::cout << "R =\n" << R;
    std::cout << "R1 =\n" << R1;
    std::cout << "Q*R =\n" << Q*R;
    std::cout << "Q1*R1 =\n" << Q1*R1;

}