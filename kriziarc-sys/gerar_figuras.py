"""
Gera figuras para o artigo a partir das funções de car_t_fem_dolfinx.py
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpi4py import MPI
import ufl
from dolfinx import fem, mesh as malha

# Importa as funções do seu código principal
from car_t_fem_dolfinx import (
    resolver, avaliar_em_ponto,
    COMPRIMENTO, DIFUSIVIDADE, DECAIMENTO, FONTE
)


# Figura 1: Convergência (log-log) para P1 e P2

def figura_convergencia():
    graus = [1, 2]
    Ns = [8, 16, 32, 64, 128]
    hs = [1.0 / N for N in Ns]

    erros_L2 = {1: [], 2: []}
    erros_H1 = {1: [], 2: []}

    for grau in graus:
        for N in Ns:
            dominio = malha.create_unit_interval(MPI.COMM_WORLD, N)
            coef = fem.Constant(dominio, DIFUSIVIDADE)
            x = ufl.SpatialCoordinate(dominio)
            fonte = (DIFUSIVIDADE * np.pi**2 / 4 + DECAIMENTO) * ufl.sin(np.pi * x[0] / 2)

            sol, _, dominio = resolver(dominio, grau, coef, fonte, g0=0.0)

            W = fem.functionspace(dominio, ("Lagrange", grau + 3))
            u_W = fem.Function(W); u_W.interpolate(sol)
            uex_W = fem.Function(W); uex_W.interpolate(lambda x: np.sin(np.pi * x[0] / 2))
            e_W = fem.Function(W); e_W.x.array[:] = u_W.x.array - uex_W.x.array

            eL2 = np.sqrt(dominio.comm.allreduce(
                fem.assemble_scalar(fem.form(ufl.inner(e_W, e_W) * ufl.dx)), op=MPI.SUM))
            eH1 = np.sqrt(dominio.comm.allreduce(
                fem.assemble_scalar(fem.form(ufl.inner(ufl.grad(e_W), ufl.grad(e_W)) * ufl.dx)), op=MPI.SUM))

            erros_L2[grau].append(eL2)
            erros_H1[grau].append(eH1)

    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.loglog(hs, erros_L2[1], "o-", label=r"$L^2$ P1")
    ax.loglog(hs, erros_H1[1], "s--", label=r"$H^1$ P1")
    ax.loglog(hs, erros_L2[2], "^-", label=r"$L^2$ P2")
    ax.loglog(hs, erros_H1[2], "v--", label=r"$H^1$ P2")

    # Linhas de referência de inclinação 1, 2, 3
    h_ref = np.array(hs)
    ax.loglog(h_ref, 0.5 * h_ref, ":", color="gray", lw=1)
    ax.loglog(h_ref, 0.5 * h_ref**2, ":", color="gray", lw=1)
    ax.loglog(h_ref, 0.5 * h_ref**3, ":", color="gray", lw=1)
    ax.text(hs[2], 0.5 * hs[2]**3 * 1.5, r"$O(h^3)$", color="gray", fontsize=9)
    ax.text(hs[2], 0.5 * hs[2]**2 * 1.5, r"$O(h^2)$", color="gray", fontsize=9)
    ax.text(hs[2], 0.5 * hs[2] * 1.5, r"$O(h)$", color="gray", fontsize=9)

    ax.set_xlabel(r"$h$")
    ax.set_ylabel("Erro")
    ax.set_title("Convergência sob refinamento de malha")
    ax.legend()
    ax.grid(True, which="both", ls=":", alpha=0.5)
    fig.tight_layout()
    fig.savefig("fig_convergencia.png", dpi=150)
    plt.close(fig)
    print("Salvo: fig_convergencia.png")


# Figura 2: Perfil u(x) monoterapia vs radioterapia

def figura_perfil():
    N = 64
    grau = 2

    # Monoterapia
    dom_m = malha.create_unit_interval(MPI.COMM_WORLD, N)
    coef_m = fem.Constant(dom_m, DIFUSIVIDADE)
    fonte_m = fem.Constant(dom_m, 0.0)
    u_m, _, dom_m = resolver(dom_m, grau, coef_m, fonte_m)

    # Radioterapia
    dom_r = malha.create_unit_interval(MPI.COMM_WORLD, N)
    x_r = ufl.SpatialCoordinate(dom_r)
    coef_r = fem.Constant(dom_r, DIFUSIVIDADE) + \
             fem.Constant(dom_r, 0.5) * ufl.conditional(x_r[0] > 0.5, 1.0, 0.0)
    fonte_r = fem.Constant(dom_r, FONTE) * ufl.conditional(x_r[0] > 0.5, 1.0, 0.0)
    u_r, _, dom_r = resolver(dom_r, grau, coef_r, fonte_r)

    # Amostrar em pontos uniformes
    xs = np.linspace(0, COMPRIMENTO, 200)
    u_m_vals = [avaliar_em_ponto(u_m, [xi, 0.0, 0.0])[0] for xi in xs]
    u_r_vals = [avaliar_em_ponto(u_r, [xi, 0.0, 0.0])[0] for xi in xs]

    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.plot(xs, u_m_vals, "-", label="Monoterapia")
    ax.plot(xs, u_r_vals, "--", label="Radioterapia")
    ax.axvline(0.5, color="gray", ls=":", lw=1, label="Início da região irradiada")
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$u(x)$")
    ax.set_title("Perfil de concentração de células CAR-T")
    ax.legend()
    ax.grid(True, ls=":", alpha=0.5)
    fig.tight_layout()
    fig.savefig("fig_perfil.png", dpi=150)
    plt.close(fig)
    print("Salvo: fig_perfil.png")


# Execução

if __name__ == "__main__":
    figura_convergencia()
    figura_perfil()
