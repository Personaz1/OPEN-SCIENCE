"""Numerical cross-check of E01. Requires NumPy."""
import numpy as np


def main():
    rng = np.random.default_rng(42)
    max_error = 0.0
    for _ in range(10_000):
        a,b = rng.random(2)
        phi = rng.uniform(-2*np.pi,2*np.pi)
        v = np.exp(1j*np.array([0,0,0,phi]))/2
        damping = np.kron([[1,a],[a,1]], [[1,b],[b,1]])
        rho = np.outer(v,v.conj())*damping
        pt = rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
        actual = np.linalg.eigvalsh(pt)
        predicted = sorted(
            (1+s*a*b+z*np.sqrt(a*a+b*b+2*s*a*b*np.cos(phi)))/4
            for s in (-1,1) for z in (-1,1))
        max_error = max(max_error, max(abs(actual-predicted)))
    assert max_error < 1e-12
    print(f"10,000 samples; max absolute eigenvalue error {max_error:.17g}")


if __name__ == "__main__":
    main()
