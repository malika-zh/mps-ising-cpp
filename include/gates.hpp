#pragma once
#include <Eigen/Dense>
#include <complex>
#include <cmath>

namespace gates {

using Complex = std::complex<double>;

inline Eigen::Matrix2cd H() {
    Eigen::Matrix2cd m;
    double s = 1.0 / std::sqrt(2.0);
    m << s,  s,
         s, -s;
    return m;
}

inline Eigen::Matrix2cd RX(double theta) {
    Eigen::Matrix2cd m;
    double c = std::cos(theta / 2.0);
    double s = std::sin(theta / 2.0);
    m << c, Complex(0, -s),
         Complex(0, -s), c;
    return m;
}

inline Eigen::Matrix2cd RZ(double theta) {
    Eigen::Matrix2cd m;
    m << std::exp(Complex(0, -theta / 2.0)), 0,
         0, std::exp(Complex(0,  theta / 2.0));
    return m;
}

inline Eigen::Matrix4cd CNOT() {
    Eigen::Matrix4cd m = Eigen::Matrix4cd::Zero();
    m(0, 0) = 1.0;
    m(1, 1) = 1.0;
    m(2, 3) = 1.0;
    m(3, 2) = 1.0;
    return m;
}

// exp(-i * theta/2 * Z⊗Z)
inline Eigen::Matrix4cd RZZ(double theta) {
    Eigen::Matrix4cd m = Eigen::Matrix4cd::Zero();
    Complex em = std::exp(Complex(0, -theta / 2.0));
    Complex ep = std::exp(Complex(0,  theta / 2.0));
    m(0, 0) = em;
    m(1, 1) = ep;
    m(2, 2) = ep;
    m(3, 3) = em;
    return m;
}

} // namespace gates