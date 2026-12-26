from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

csv_path = Path("results/ising_benchmark.csv")
out_dir = Path("results")
out_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(csv_path)

# График 1: время работы MPS vs эталонная экспонента 2^N (нормированная)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150)

n_vals = df["n_qubits"].to_numpy()
t_vals = df["runtime_ms"].to_numpy()

axes[0].plot(n_vals, t_vals, marker="o", linewidth=2, label="MPS (C++ / Eigen)")
# Условная шкала 2^N, привязанная к первой точке, чтобы показать масштаб
ref_exp = t_vals[0] * (2.0 ** (n_vals - n_vals[0]))
axes[0].plot(n_vals, ref_exp, linestyle="--", color="gray", label="Оценка ~2^N (вектор)")
axes[0].set_yscale("log")
axes[0].set_xlabel("Число кубитов N")
axes[0].set_ylabel("Время (мс, лог. шкала)")
axes[0].set_title("Масштабирование времени")
axes[0].grid(True, alpha=0.3)
axes[0].legend()

# График 2: энтропия в центре цепочки и макс. ошибка SVD
ax_s = axes[1]
ax_err = ax_s.twinx()

l1 = ax_s.plot(n_vals, df["mid_entropy"], marker="s", color="#1f77b4", label="Mid entropy S")
l2 = ax_err.plot(n_vals, df["max_trunc_err"], marker="^", color="#d62728", label="Max SVD trunc err")

ax_s.set_xlabel("Число кубитов N")
ax_s.set_ylabel("Энтропия запутанности S", color="#1f77b4")
ax_err.set_ylabel("Ошибка обрезки SVD", color="#d62728")
ax_s.set_title(f"Энтропия и ошибка (chi_max={int(df['chi_max'].iloc[0])})")
ax_s.grid(True, alpha=0.3)

lines = l1 + l2
labels = [line.get_label() for line in lines]
ax_s.legend(lines, labels, loc="upper left")

plt.tight_layout()
plt.savefig(out_dir / "benchmark_summary.png")
print("Saved results/benchmark_summary.png")

# График 3 (если есть скан по chi_max): ошибка и энтропия vs chi_max
chi_path = Path("results/chi_scan.csv")
if chi_path.exists():
    cdf = pd.read_csv(chi_path)
    fig, ax = plt.subplots(figsize=(6.5, 4.5), dpi=150)
    ax.plot(cdf["chi_max"], cdf["max_trunc_err"], marker="o", linewidth=2)
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xlabel("Размерность связи chi_max")
    ax.set_ylabel("Max SVD trunc err")
    ax.set_title(f"Точность сжатия vs chi (N={int(cdf['n_qubits'].iloc[0])})")
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_dir / "chi_convergence.png")
    print("Saved results/chi_convergence.png")