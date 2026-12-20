"""Compara três passos de Euler implícito com uma montagem independente em NumPy."""

from importlib.metadata import version

from modelo import resolver
import numpy as np


def montar_matrizes(ne, h, c, difusao, dt):
    """Monta a massa consistente M e o operador B na ordem crescente dos nós."""
    m = h / 6 * np.array([[2, 1], [1, 2]])
    adv = np.array([[-1, 1], [-1, 1]]) / 2
    k = np.array([[1, -1], [-1, 1]]) / h
    b = m + dt * (c * adv + difusao * k)
    M = np.zeros((ne + 1, ne + 1))
    B = np.zeros_like(M)
    for i in range(ne):
        M[i:i+2, i:i+2] += m
        B[i:i+2, i:i+2] += b
    return M, B


def verificar():
    # Dados sintéticos, sem interpretação como parâmetros do rio.
    ne, c, difusao, dt = 8, 1.0, 0.1, 0.05
    M, B = montar_matrizes(ne, 1 / ne, c, difusao, dt)
    referencia = np.zeros(ne + 1)

    print(f"Firedrake {version('firedrake')}")
    entrada = [0.0, 1.0, 0.25, 0.0]
    solucao = resolver(ne, 1.0, c, difusao, dt, entrada)
    x, inicial = next(solucao)
    np.testing.assert_allclose(x, np.linspace(0, 1, ne + 1))
    np.testing.assert_array_equal(inicial, referencia)
    for passo, valor in enumerate(entrada[1:], start=1):
        _, obtido = next(solucao)
        livre = M[1:, :] @ referencia - B[1:, 0] * valor
        referencia[0] = valor
        referencia[1:] = np.linalg.solve(B[1:, 1:], livre)
        np.testing.assert_allclose(obtido, referencia, rtol=1e-10, atol=1e-12)
        print(f"Passo {passo} | erro máximo = {np.max(abs(obtido - referencia)):.3e}")
    print("OK — Firedrake e NumPy concordam nos três passos.")


if __name__ == "__main__":
    verificar()
