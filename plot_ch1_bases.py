import matplotlib.pyplot as plt
import numpy as np
from gfuncpy import Identity, arccos, cos

def chebyshev_eval_stable(k_max, x):
    """Stable Chebyshev T_k evaluation via recurrence."""   # Linear time but give you all T_k for k=0,...,k_max
    T = [np.ones_like(x), x]  # T_0, T_1                    # So on average still cheaper than naive cos(k*arccos(x)) for k=0,...,k_max
    for k in range(2, k_max + 1):                           # arccos and cos are 20+ times more expensive than simple arithmetic operations, so this is a big win for large k_max
        T.append(2 * x * T[-1] - T[-2])
    return T

def ch1_hierarchical_basis_level(level: int, theta):
    """
    Return list of (k, basis_gf) for the CH1 hierarchical bases at `level`.
    For i=1: tilde T_k = T_k for k in I^1.
    For i>1: tilde T_k = T_k - T_{2^i - k} for k in tilde I^i.
    """
    if level < 1:
        raise ValueError("level must be >= 1")

    if level == 1:
        # Level 1: I^1 = {0, 1, 2}
        return [(k, cos(k * theta)) for k in range(2**1 + 1)]

    n_i = 2**level + 1
    n_prev = 2 ** (level - 1) + 1
    return [(k, cos(k * theta) - cos((2**level - k) * theta)) for k in range(n_prev, n_i)]


def main(level):
    x = Identity([-1, 1], n=2000)
    theta = arccos(x)

    plt.figure(figsize=(9, 5))

    for k, basis_gf in ch1_hierarchical_basis_level(level, theta):
        basis_gf.plot(label=f"k={k}")

    plt.title(f"CH1 Hierarchical Bases (level {level})")
    plt.xlabel("x")
    plt.ylabel("tilde T_k(x)")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()

    out_path = f"ch1_hierarchical_bases_i{level}.png"
    plt.savefig(out_path, dpi=160)


if __name__ == "__main__":
    main(level=1)
    main(level=2)
    main(level=3)
