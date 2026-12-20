"""Advecção–difusão 1D com Galerkin P1 e Euler implícito, em unidades SI."""

import firedrake as fd
import numpy as np


def resolver(ne, comprimento, c, difusao, dt, entrada):
    """Produz (coordenadas, níveis) em ordem espacial, incluindo o instante zero."""
    
    if fd.COMM_WORLD.size != 1:
        raise RuntimeError("A extração dos perfis foi implementada para execução serial.")
    
    malha = fd.IntervalMesh(ne, comprimento)
    
    V = fd.FunctionSpace(malha, "CG", 1)
    u, v = fd.TrialFunction(V), fd.TestFunction(V)
    
    anterior, atual = fd.Function(V), fd.Function(V)
    pulso = fd.Constant(0.0)
    
    # Marcador 1: entrada. Na saída, Neumann homogênea é natural.
    contorno = fd.DirichletBC(V, pulso, 1)

    massa = u * v * fd.dx
    adveccao = u.dx(0) * v * fd.dx
    rigidez = u.dx(0) * v.dx(0) * fd.dx

    a = massa + dt * (c * adveccao + difusao * rigidez)
    rhs = anterior * v * fd.dx
    
    problema = fd.LinearVariationalProblem(a, rhs, atual, bcs=contorno,
                                        constant_jacobian=True)
    
    solver = fd.LinearVariationalSolver(
        problema, solver_parameters={"ksp_type": "preonly", "pc_type": "lu"}
    )
    
    coordenada = fd.Function(V).interpolate(fd.SpatialCoordinate(malha)[0])
    ordem = np.argsort(coordenada.dat.data_ro)
    x = coordenada.dat.data_ro[ordem]
    
    if entrada[0] != 0:
        raise ValueError("O pulso deve ser nulo no instante inicial.")
    
    yield x, anterior.dat.data_ro[ordem]
    
    for valor in entrada[1:]:
        # O lado direito ainda contém o valor de contorno do instante anterior.
        pulso.assign(float(valor))
        solver.solve()
        anterior.assign(atual)
        yield x, atual.dat.data_ro[ordem]