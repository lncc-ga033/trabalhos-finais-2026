"""
GA-033 Trabalho Final
Modelagem 1D de infiltração de células CAR-T associada à radioterapia via MEF
Implementação em FEniCSx (dolfinx 0.11)
"""
from mpi4py import MPI
import numpy as np
import ufl
from dolfinx import fem, mesh as malha
from dolfinx.fem.petsc import LinearProblem
from dolfinx.geometry import bb_tree, compute_collisions_points, compute_colliding_cells


# Parâmetros do modelo

COMPRIMENTO = 1.0      # L - tamanho do domínio
DIFUSIVIDADE = 0.1     # D0 - coeficiente de difusão das células CAR-T
DECAIMENTO = 0.5       # c - taxa de decaimento das células (exaustão)
FONTE = 1.0            # f - fonte de radiação (intensidade)
COND_DIRICHLET = 1.0   # g0 - concentração na borda


# Resolver o problema para uma malha já criada

def resolver(dominio, grau, coef_difusao, termo_fonte, c=DECAIMENTO, g0=COND_DIRICHLET):

    """Resolve a equação de difusão: -div(D grad u) + c u = f, com u(0)=g0 e Neumann natural em x=L.""" 
    espaco = fem.functionspace(dominio, ("Lagrange", grau))
    
    """ Criar o espaço de funções de EF de Lagrange de grau sobre a malha"""
    graus_esquerda = fem.locate_dofs_geometrical(
        espaco, lambda x: np.isclose(x[0], 0.0)
    )
    
    """Para impor a condição de Dirichlet -localiza nós que estão em x=0"""
    cond_contorno = fem.dirichletbc(g0, graus_esquerda, espaco)

    """ u define a função trial e v a função teste usadas na forma fraca"""
    u = ufl.TrialFunction(espaco)
    v = ufl.TestFunction(espaco)

    
    forma_bilinear = coef_difusao * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx \
                     + fem.Constant(dominio, c) * u * v * ufl.dx
    forma_linear = termo_fonte * v * ufl.dx

    problema = LinearProblem(
        forma_bilinear, forma_linear, bcs=[cond_contorno], 
        petsc_options_prefix="car_t_",
        petsc_options={"ksp_type": "preonly", "pc_type": "lu"} #lu - fatoração LU  para o problema 1D
    )
    solucao = problema.solve()
    return solucao, espaco, dominio


# Avaliar função em um ponto

def avaliar_em_ponto(funcao, ponto):
    malha_local = funcao.function_space.mesh
    arvore = bb_tree(malha_local, malha_local.topology.dim) #Otimizar a busca
    ponto_array = np.array([ponto], dtype=np.float64)
    celulas_candidatas = compute_collisions_points(arvore, ponto_array)
    celulas = compute_colliding_cells(malha_local, celulas_candidatas, ponto_array)
    if len(celulas.links(0)) > 0: #Verificar se o ponto existe na célula
        return funcao.eval(ponto_array, np.array([celulas.links(0)[0]], dtype=np.int32))
    return None


# 1. VERIFICAÇÃO DE CONVERGÊNCIA

def verificar_convergencia():
    print("=" * 60)
    print("VERIFICAÇÃO DE CONVERGÊNCIA")
    print("u_ex(x) = sin(pi*x/2)")
    print("=" * 60)

    for grau in [1, 2]: # Testar P1 e P2
        print(f"\n--- Elemento P{grau} ---")
        tamanhos_malha, erros_L2, erros_H1 = [], [], []

        for N in [8, 16, 32, 64, 128]: # Refina a malha
            h = 1.0 / N
            dominio = malha.create_unit_interval(MPI.COMM_WORLD, N) #Cria a malha para N elementos

            coef_difusao = fem.Constant(dominio, DIFUSIVIDADE)
            x = ufl.SpatialCoordinate(dominio)
            termo_fonte = (DIFUSIVIDADE * np.pi**2 / 4 + DECAIMENTO) * ufl.sin(np.pi * x[0] / 2) # Corresponde a solução exata

            solucao, espaco, dominio = resolver(dominio, grau, coef_difusao, termo_fonte, g0=0.0)

            #Para interpolar a solução numérica em grau mais alto - verificação de convergência sem superestimar a ordem de convergência 
            espaco_alto = fem.functionspace(dominio, ("Lagrange", grau + 3))
            u_alto = fem.Function(espaco_alto)
            u_alto.interpolate(solucao)

            u_ex_alto = fem.Function(espaco_alto) #Interpola a solução exata no mesmo grau alto
            u_ex_alto.interpolate(lambda x: np.sin(np.pi * x[0] / 2))

            erro_alto = fem.Function(espaco_alto)
            erro_alto.x.array[:] = u_alto.x.array - u_ex_alto.x.array # Calcula a diferença ponto a ponto entre as soluções numéricas e exatas

            forma_L2 = fem.form(ufl.inner(erro_alto, erro_alto) * ufl.dx)
            erro_L2 = np.sqrt(dominio.comm.allreduce(
                fem.assemble_scalar(forma_L2), op=MPI.SUM #Calcula a norma L² do erro
            ))

            forma_H1 = fem.form(ufl.inner(ufl.grad(erro_alto), ufl.grad(erro_alto)) * ufl.dx)
            erro_H1 = np.sqrt(dominio.comm.allreduce(
                fem.assemble_scalar(forma_H1), op=MPI.SUM # Calcula a norma H1 do erro
            ))

            tamanhos_malha.append(h)
            erros_L2.append(erro_L2)
            erros_H1.append(erro_H1)

            print(f"N={N:4d}, h={h:.4f}, L2_err={erro_L2:.4e}, H1_err={erro_H1:.4e}")

        print("Taxas de convergência:")
        for i in range(1, len(tamanhos_malha)):
            taxa_L2 = np.log(erros_L2[i] / erros_L2[i-1]) / np.log(tamanhos_malha[i] / tamanhos_malha[i-1])
            taxa_H1 = np.log(erros_H1[i] / erros_H1[i-1]) / np.log(tamanhos_malha[i] / tamanhos_malha[i-1])
            print(f"  h={tamanhos_malha[i]:.4f}: L2_rate={taxa_L2:.2f}, H1_rate={taxa_H1:.2f}")

        print(f"  (Teórico: P{grau} → L2 ~ {grau+1}, H1 ~ {grau})")


# 2. COMPARAÇÃO ENTRE MONOTERAPIA e a RADIOTERAPIA

def comparar_terapias():
    print("\n" + "=" * 60)
    print("COMPARAÇÃO: MONOTERAPIA vs RADIOTERAPIA")
    print("=" * 60)

    N = 64 # Escolhido uma malha com 64 elementos 
    grau = 2 # P2

    # --- Monoterapia ---
    dominio_mono = malha.create_unit_interval(MPI.COMM_WORLD, N)
    coef_mono = fem.Constant(dominio_mono, DIFUSIVIDADE)
    fonte_mono = fem.Constant(dominio_mono, 0.0)
    u_mono, espaco_mono, dominio_mono = resolver(dominio_mono, grau, coef_mono, fonte_mono)

    # --- Radioterapia ---
    dominio_rad = malha.create_unit_interval(MPI.COMM_WORLD, N)
    x_rad = ufl.SpatialCoordinate(dominio_rad)
    coef_rad = fem.Constant(dominio_rad, DIFUSIVIDADE) + \
               fem.Constant(dominio_rad, 0.5) * ufl.conditional(x_rad[0] > 0.5, 1.0, 0.0)
    fonte_rad = fem.Constant(dominio_rad, FONTE) * \
                ufl.conditional(x_rad[0] > 0.5, 1.0, 0.0)
    u_rad, espaco_rad, dominio_rad = resolver(dominio_rad, grau, coef_rad, fonte_rad)

    # --- Valores no núcleo tumoral (x = L) ---
    u_mono_L = avaliar_em_ponto(u_mono, [COMPRIMENTO, 0.0, 0.0])
    u_rad_L = avaliar_em_ponto(u_rad, [COMPRIMENTO, 0.0, 0.0])

    print(f"\nConcentração no núcleo tumoral (x = {COMPRIMENTO}):")
    print(f"  Monoterapia:    u(L) = {u_mono_L[0]:.6f}")
    print(f"  Radioterapia:   u(L) = {u_rad_L[0]:.6f}")
    ganho = (u_rad_L[0] - u_mono_L[0]) / max(abs(u_mono_L[0]), 1e-12) * 100
    print(f"  Ganho relativo: {ganho:.2f}%")

    # --- Fluxo q(x) = -D u'(x) via projeção L2 (em 1D, q é escalar) ---
    # Monoterapia
    espaco_fluxo_mono = fem.functionspace(dominio_mono, ("Lagrange", grau))
    v_fluxo_mono = ufl.TestFunction(espaco_fluxo_mono)
    q_trial_mono = ufl.TrialFunction(espaco_fluxo_mono)
    a_q_mono = q_trial_mono * v_fluxo_mono * ufl.dx
    L_q_mono = -coef_mono * ufl.grad(u_mono)[0] * v_fluxo_mono * ufl.dx
    prob_q_mono = LinearProblem(a_q_mono, L_q_mono, petsc_options_prefix="qmono_",
                                petsc_options={"ksp_type": "preonly", "pc_type": "lu"})
    q_mono = prob_q_mono.solve()

    # Radioterapia
    espaco_fluxo_rad = fem.functionspace(dominio_rad, ("Lagrange", grau))
    v_fluxo_rad = ufl.TestFunction(espaco_fluxo_rad)
    q_trial_rad = ufl.TrialFunction(espaco_fluxo_rad)
    a_q_rad = q_trial_rad * v_fluxo_rad * ufl.dx
    L_q_rad = -coef_rad * ufl.grad(u_rad)[0] * v_fluxo_rad * ufl.dx
    prob_q_rad = LinearProblem(a_q_rad, L_q_rad, petsc_options_prefix="qrad_",
                               petsc_options={"ksp_type": "preonly", "pc_type": "lu"})
    q_rad = prob_q_rad.solve()

    pontos = [0.25, 0.5, 0.75, 1.0] # Os pontos de avaliação do fluxo
    print("\nFluxo q(x) = -D u'(x):")
    print(f"{'x':>8} {'q_mono':>12} {'q_rad':>12}")
    for xp in pontos:
        qm = avaliar_em_ponto(q_mono, [xp, 0.0, 0.0])
        qr = avaliar_em_ponto(q_rad, [xp, 0.0, 0.0])
        if qm is not None and qr is not None:
            print(f"{xp:8.2f} {qm[0]:12.6f} {qr[0]:12.6f}")
        else:
            print(f"{xp:8.2f} {'N/A':>12} {'N/A':>12}")

    q_rad_L = avaliar_em_ponto(q_rad, [COMPRIMENTO, 0.0, 0.0]) # Avalia a condição de Neumann
    if q_rad_L is not None:
        print(f"\nVerificação Neumann em x=L: q_rad(L) = {q_rad_L[0]:.6e} (esperado ~0)")


# 3. EXECUÇÃO PRINCIPAL

if __name__ == "__main__":
    verificar_convergencia()
    comparar_terapias()
    print("\n" + "=" * 60)
    print("CONCLUÍDO. Dados acima prontos para o artigo.")
    print("=" * 60)
