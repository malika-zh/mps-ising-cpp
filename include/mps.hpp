#pragma once
#include <Eigen/Dense>
#include <complex>
#include <vector>
#include <array>

using Complex = std::complex<double>;
using Mat = Eigen::MatrixXcd;
using TensorSite = std::array<Mat, 2>; // [0] для |0>, [1] для |1>

class MPS {
public:
    MPS(int n_qubits, int max_bond_dim);

    // Инициализация в состоянии |00...0>
    void reset_zero();

    // Применение 1-кубитного гейта U (2x2) к кубиту q
    void apply_1q_gate(int q, const Eigen::Matrix2cd& U);

    // Применение 2-кубитного гейта G (4x4) к соседним кубитам (q, q+1) с SVD-обрезкой
    double apply_2q_gate(int q, const Eigen::Matrix4cd& G);

    // Энтропия запутанности фон Неймана по разрезу (0..bond | bond+1..N-1)
    double entanglement_entropy(int bond) const;

    // Расчёт <Z_q> для проверки физики
    double expectation_z(int q) const;

private:
    int n_;
    int chi_max_;
    std::vector<TensorSite> sites_;
    std::vector<Eigen::VectorXd> singular_values_; // спектр Шмидта на каждом разрезе
};