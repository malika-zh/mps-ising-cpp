#include "mps.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

MPS::MPS(int n_qubits, int max_bond_dim)
    : n_(n_qubits), chi_max_(max_bond_dim) {
    if (n_ < 2) throw std::invalid_argument("n_qubits must be >= 2");
    if (chi_max_ < 1) throw std::invalid_argument("max_bond_dim must be >= 1");
    reset_zero();
}

void MPS::reset_zero() {
    sites_.assign(n_, TensorSite{Mat::Zero(1, 1), Mat::Zero(1, 1)});
    for (int i = 0; i < n_; ++i) {
        sites_[i][0](0, 0) = Complex(1.0, 0.0);
    }
    singular_values_.assign(n_ - 1, Eigen::VectorXd::Ones(1));
}

void MPS::apply_1q_gate(int q, const Eigen::Matrix2cd& U) {
    Mat new0 = U(0, 0) * sites_[q][0] + U(0, 1) * sites_[q][1];
    Mat new1 = U(1, 0) * sites_[q][0] + U(1, 1) * sites_[q][1];
    sites_[q][0] = new0;
    sites_[q][1] = new1;
}

double MPS::apply_2q_gate(int q, const Eigen::Matrix4cd& G) {
    // Размеры: site[q] имеет (dl, dm), site[q+1] имеет (dm, dr)
    int dl = static_cast<int>(sites_[q][0].rows());
    int dr = static_cast<int>(sites_[q + 1][0].cols());

    // Собираем 2-кубитный тензор theta[(s1, dl), (s2, dr)] размером (2*dl) x (2*dr)
    Mat theta(2 * dl, 2 * dr);
    theta.setZero();

    for (int s1 = 0; s1 < 2; ++s1) {
        for (int s2 = 0; s2 < 2; ++s2) {
            Mat block = sites_[q][s1] * sites_[q + 1][s2];
            for (int r1 = 0; r1 < 2; ++r1) {
                for (int r2 = 0; r2 < 2; ++r2) {
                    int out_row = r1 * 2 + r2;
                    int in_col = s1 * 2 + s2;
                    Complex g = G(out_row, in_col);
                    if (std::abs(g) > 0.0) {
                        theta.block(r1 * dl, r2 * dr, dl, dr) += g * block;
                    }
                }
            }
        }
    }

    // SVD разложение
    Eigen::JacobiSVD<Mat> svd(theta, Eigen::ComputeThinU | Eigen::ComputeThinV);
    Eigen::VectorXd S = svd.singularValues();
    Mat U = svd.matrixU();
    Mat Vh = svd.matrixV().adjoint();

    int k = std::min(static_cast<int>(S.size()), chi_max_);

    // Считаем ошибку обрезки (норма отброшенных сингулярных чисел)
    double trunc_err_sq = 0.0;
    for (int i = k; i < S.size(); ++i) {
        trunc_err_sq += S(i) * S(i);
    }

    // Нормализуем оставшиеся сингулярные числа
    Eigen::VectorXd Sk = S.head(k);
    double norm = Sk.norm();
    if (norm > 0.0) Sk /= norm;
    singular_values_[q] = Sk;

    // Распределяем sqrt(S) симметрично (gamma-lambda представление для оценки энтропии)
    Eigen::VectorXd sqrtS = Sk.cwiseSqrt();
    Mat Uk = U.leftCols(k) * sqrtS.asDiagonal();
    Mat Vk = sqrtS.asDiagonal() * Vh.topRows(k);

    for (int s = 0; s < 2; ++s) {
        sites_[q][s] = Uk.block(s * dl, 0, dl, k);
        sites_[q + 1][s] = Vk.block(0, s * dr, k, dr);
    }

    return std::sqrt(trunc_err_sq);
}

double MPS::entanglement_entropy(int bond) const {
    const Eigen::VectorXd& S = singular_values_[bond];
    double ent = 0.0;
    for (int i = 0; i < S.size(); ++i) {
        double p = S(i) * S(i);
        if (p > 1e-15) {
            ent -= p * std::log(p);
        }
    }
    return ent;
}

double MPS::expectation_z(int q) const {
    // Прямой расчёт <psi|Z_q|psi> через transfer-матрицы
    Mat left = Mat::Identity(1, 1);
    for (int i = 0; i < n_; ++i) {
        Mat next = Mat::Zero(sites_[i][0].cols(), sites_[i][0].cols());
        for (int s = 0; s < 2; ++s) {
            double sign = (i == q && s == 1) ? -1.0 : 1.0;
            next += sign * (sites_[i][s].adjoint() * left * sites_[i][s]);
        }
        left = next;
    }
    return left(0, 0).real();
}