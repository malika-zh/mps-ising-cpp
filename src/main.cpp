#include "mps.hpp"
#include "gates.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <fstream>
#include <cmath>

void test_bell_state() {
    MPS mps(2, 4);
    mps.apply_1q_gate(0, gates::H());
    mps.apply_2q_gate(0, gates::CNOT());

    double S = mps.entanglement_entropy(0);
    double z0 = mps.expectation_z(0);
    std::cout << "[Bell State Test]\n";
    std::cout << "  Entanglement Entropy S = " << std::fixed << std::setprecision(6) << S
              << " (expected ln(2) = " << std::log(2.0) << ")\n";
    std::cout << "  <Z_0> = " << z0 << " (expected 0.000000)\n\n";
}

int main() {
    test_bell_state();

    // Симуляция 1D поперечной модели Изинга (Trotterized time evolution)
    std::ofstream csv("results/ising_benchmark.csv");
    csv << "n_qubits,chi_max,steps,runtime_ms,mid_entropy,max_trunc_err\n";

    const double J = 1.0;
    const double h = 1.0; // критическая точка
    const double dt = 0.1;
    const int steps = 15;
    const int chi_max = 16;

    std::cout << "[1D Transverse-Field Ising Benchmark (chi_max=" << chi_max << ")]\n";
    for (int n : {6, 8, 10, 12, 16, 20}) {
        MPS mps(n, chi_max);
        double max_err = 0.0;

        auto t0 = std::chrono::high_resolution_clock::now();
        for (int step = 0; step < steps; ++step) {
            for (int q = 0; q < n; ++q) {
                mps.apply_1q_gate(q, gates::RX(2.0 * h * dt));
            }
            // Чётные связи
            for (int q = 0; q < n - 1; q += 2) {
                double err = mps.apply_2q_gate(q, gates::RZZ(2.0 * J * dt));
                if (err > max_err) max_err = err;
            }
            // Нечётные связи
            for (int q = 1; q < n - 1; q += 2) {
                double err = mps.apply_2q_gate(q, gates::RZZ(2.0 * J * dt));
                if (err > max_err) max_err = err;
            }
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double mid_S = mps.entanglement_entropy(n / 2 - 1);

        csv << n << "," << chi_max << "," << steps << ","
            << ms << "," << mid_S << "," << max_err << "\n";

        std::cout << "  N=" << std::setw(2) << n
                  << " | time=" << std::fixed << std::setprecision(2) << std::setw(7) << ms << " ms"
                  << " | mid S=" << std::setprecision(4) << mid_S
                  << " | max_trunc_err=" << std::scientific << std::setprecision(2) << max_err << "\n";
    }

    csv.close();
    std::cout << "\nSaved results/ising_benchmark.csv\n";
    // Скан по chi_max для N=20 (сравнение точности сжатия)
    std::ofstream chi_csv("results/chi_scan.csv");
    chi_csv << "n_qubits,chi_max,steps,runtime_ms,mid_entropy,max_trunc_err\n";

    const int n_scan = 20;
    std::cout << "\n[Bond Dimension Scan (N=" << n_scan << ")]\n";
    for (int chi : {4, 8, 16, 32}) {
        MPS mps(n_scan, chi);
        double max_err = 0.0;

        auto t0 = std::chrono::high_resolution_clock::now();
        for (int step = 0; step < steps; ++step) {
            for (int q = 0; q < n_scan; ++q) {
                mps.apply_1q_gate(q, gates::RX(2.0 * h * dt));
            }
            for (int q = 0; q < n_scan - 1; q += 2) {
                double err = mps.apply_2q_gate(q, gates::RZZ(2.0 * J * dt));
                if (err > max_err) max_err = err;
            }
            for (int q = 1; q < n_scan - 1; q += 2) {
                double err = mps.apply_2q_gate(q, gates::RZZ(2.0 * J * dt));
                if (err > max_err) max_err = err;
            }
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double mid_S = mps.entanglement_entropy(n_scan / 2 - 1);

        chi_csv << n_scan << "," << chi << "," << steps << ","
                << ms << "," << mid_S << "," << max_err << "\n";

        std::cout << "  chi=" << std::setw(2) << chi
                  << " | time=" << std::fixed << std::setprecision(2) << std::setw(7) << ms << " ms"
                  << " | mid S=" << std::setprecision(4) << mid_S
                  << " | max_trunc_err=" << std::scientific << std::setprecision(2) << max_err << "\n";
    }
    chi_csv.close();
    return 0;
}