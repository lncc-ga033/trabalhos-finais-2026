import json
import time
from pathlib import Path
import numpy as np
import scipy.sparse.linalg as sp_linalg
import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skfem import (MeshTet, Basis, ElementTetN0, ElementTetP0, ElementTetP1,
                   BilinearForm, LinearForm, Functional, DiscreteField,
                   asm, condense, solve)
from skfem.helpers import curl, dot, grad

PASTA_PROJETO = Path(__file__).resolve().parent


# 1. DADOS DO PROBLEMA (unidades do SI: metros, Hz, graus Celsius)
frequencia = 600e6
velocidade_da_luz = 299792458.0
numero_de_onda_vacuo = 2 * np.pi * frequencia / velocidade_da_luz        # k0

metade_do_lado = 0.08                       # D = (-0.08, 0.08)^3
raio_do_corpo = 0.05                        # corpo B: esfera na origem
centro_do_tumor = np.array([0.02, 0.02, 0.0])
raio_do_tumor = 0.015
posicao_da_antena = np.array([-0.064, 0.0, 0.0])      # x0 (fora do corpo)
direcao_da_antena = np.array([0.0, 0.0, 1.0])         # vetor p
largura_da_gaussiana = 0.008                          # "tamanho" da fonte pontual

temperatura_do_sangue = 37.0
temperatura_da_borda = 25.0
calor_especifico_do_sangue = 3617.0
temperatura_alvo_no_tumor = 43.0

# Propriedades de cada região: posição 0 = água, 1 = tecido saudável, 2 = tumor
permissividade_relativa = np.array([76.5, 17.0, 57.4])        # eps_r
condutividade_eletrica = np.array([1e-4, 0.14, 0.95])         # sigma
condutividade_termica = np.array([0.50, 0.22, 0.56])          # k
perfusao_do_sangue = np.array([0.0, 1.1, 1.8])                # w
coeficiente_de_perfusao = calor_especifico_do_sangue * perfusao_do_sangue    # c = cb * w

ordem_da_quadratura = 4


# 2. INTEGRAIS DAS FORMAS FRACAS
@BilinearForm
def forma_rotacional(E, W, w):
    """Integral de  rot(E) . rot(W)"""
    return dot(curl(E), curl(W))

@BilinearForm
def forma_massa_vetorial(E, W, w):
    """Integral de  coef * E . W"""
    return w.coef * dot(E, W)

@BilinearForm
def forma_difusao(theta, eta, w):
    """Integral de  k grad(theta) . grad(eta)"""
    return w.coef * dot(grad(theta), grad(eta))

@BilinearForm
def forma_massa_escalar(theta, eta, w):
    """Integral de  coef * theta * eta"""
    return w.coef * theta * eta

def gaussiana_da_antena(x):
    """Gaussiana normalizada (integral = 1) centrada na antena: aproxima a delta de Dirac."""
    distancia2 = ((x[0] - posicao_da_antena[0])**2 + (x[1] - posicao_da_antena[1])**2 +
                  (x[2] - posicao_da_antena[2])**2)
    return np.exp(-distancia2 / (2 * largura_da_gaussiana**2)) / ((2 * np.pi)**1.5 * largura_da_gaussiana**3)

@LinearForm
def fonte_da_antena_em_x(W, w):
    return gaussiana_da_antena(w.x) * W[0]

@LinearForm
def fonte_da_antena_em_y(W, w):
    return gaussiana_da_antena(w.x) * W[1]

@LinearForm
def fonte_da_antena_em_z(W, w):
    return gaussiana_da_antena(w.x) * W[2]

@LinearForm
def fonte_do_calor(eta, w):
    """Integral de  (1/2 sigma |E|^2 + c theta_sangue) * eta"""
    return (0.5 * w.sigma * w.E_ao_quadrado + w.c * temperatura_do_sangue) * eta



# 3. FUNÇÕES PRINCIPAIS
def criar_malha(n):
    """Cubo dividido em n x n x n cubinhos; cada cubinho vira 6 tetraedros."""
    pontos_1d = np.linspace(-metade_do_lado, metade_do_lado, n + 1)
    return MeshTet.init_tensor(pontos_1d, pontos_1d, pontos_1d)


def descobrir_regiao_de_cada_tetraedro(malha):
    """0 = água, 1 = tecido saudável, 2 = tumor (decidido pelo baricentro do tetraedro)."""
    baricentros = malha.p[:, malha.t].mean(axis=1)                      # (3, n_tetraedros)
    distancia_da_origem = np.linalg.norm(baricentros, axis=0)
    distancia_do_tumor = np.linalg.norm(baricentros - centro_do_tumor[:, None], axis=0)
    regiao = np.zeros(malha.t.shape[1], dtype=int)
    regiao[distancia_da_origem < raio_do_corpo] = 1
    regiao[distancia_do_tumor < raio_do_tumor] = 2
    return regiao


def resolver_maxwell(malha, regiao):
    """Forma fraca:  rot(E).rot(W) - k0^2 eps_r E.W  integrado = fonte . W integrado."""
    base_nedelec = Basis(malha, ElementTetN0(), intorder=ordem_da_quadratura)
    base_p0 = Basis(malha, ElementTetP0(), intorder=ordem_da_quadratura)   # 1 valor por tetraedro
    eps_por_tetraedro = base_p0.interpolate(permissividade_relativa[regiao])

    matriz_rotacional = asm(forma_rotacional, base_nedelec)
    matriz_massa = asm(forma_massa_vetorial, base_nedelec, coef=eps_por_tetraedro)
    matriz = (matriz_rotacional - numero_de_onda_vacuo**2 * matriz_massa).astype(complex)

    # lado direito: p = (px, py, pz) multiplica a gaussiana
    vetor_fonte = (direcao_da_antena[0] * asm(fonte_da_antena_em_x, base_nedelec) +
                   direcao_da_antena[1] * asm(fonte_da_antena_em_y, base_nedelec) +
                   direcao_da_antena[2] * asm(fonte_da_antena_em_z, base_nedelec)).astype(complex)

    # nu x E = 0 na borda (os graus de liberdade das arestas da borda valem zero)
    arestas_da_borda = base_nedelec.get_dofs().all()
    arestas_livres = base_nedelec.complement_dofs(arestas_da_borda)

    campo_eletrico = np.zeros(base_nedelec.N, dtype=complex)
    sistema = matriz[arestas_livres][:, arestas_livres].tocsc()
    campo_eletrico[arestas_livres] = sp_linalg.spsolve(sistema, vetor_fonte[arestas_livres])
    return campo_eletrico, base_nedelec


def resolver_calor(malha, regiao, base_nedelec, campo_eletrico, fator_da_fonte):
    """Forma fraca:  k grad(theta).grad(eta) + c theta eta  = (1/2 sigma |E|^2 + c theta_sangue) eta"""
    base_p1 = Basis(malha, ElementTetP1(), intorder=ordem_da_quadratura)
    base_p0 = Basis(malha, ElementTetP0(), intorder=ordem_da_quadratura)
    k_por_tetraedro = base_p0.interpolate(condutividade_termica[regiao])
    c_por_tetraedro = base_p0.interpolate(coeficiente_de_perfusao[regiao])
    sigma_por_tetraedro = base_p0.interpolate(condutividade_eletrica[regiao])

    # |E|^2 em cada ponto de integração de cada tetraedro
    E_parte_real = base_nedelec.interpolate(campo_eletrico.real).value      # (3, n_tetra, n_pontos)
    E_parte_imaginaria = base_nedelec.interpolate(campo_eletrico.imag).value
    E_ao_quadrado = fator_da_fonte * ((E_parte_real**2).sum(axis=0) + (E_parte_imaginaria**2).sum(axis=0))

    matriz = (asm(forma_difusao, base_p1, coef=k_por_tetraedro) +
              asm(forma_massa_escalar, base_p1, coef=c_por_tetraedro))
    vetor_fonte = asm(fonte_do_calor, base_p1, sigma=sigma_por_tetraedro, c=c_por_tetraedro,
                      E_ao_quadrado=DiscreteField(E_ao_quadrado))

    nos_da_borda = base_p1.get_dofs().all()
    valores_na_borda = np.full(base_p1.N, temperatura_da_borda)
    temperatura = solve(*condense(matriz, vetor_fonte, x=valores_na_borda, D=nos_da_borda))
    return temperatura, base_p1


def simular(n):
    """Maxwell -> calor -> ajuste da intensidade da antena -> estatísticas."""
    inicio = time.time()
    malha = criar_malha(n)
    regiao = descobrir_regiao_de_cada_tetraedro(malha)

    campo_eletrico, base_nedelec = resolver_maxwell(malha, regiao)
    temperatura_sem_antena, _ = resolver_calor(malha, regiao, base_nedelec, campo_eletrico, 0.0)
    temperatura_antena_1, base_p1 = resolver_calor(malha, regiao, base_nedelec, campo_eletrico, 1.0)

    # Ajuste da intensidade: E é linear na intensidade "a" da antena, e a fonte de calor é
    # proporcional a |E|^2. Como a equação do calor é linear,
    #     theta = theta_sem_antena + a^2 * (theta_antena_1 - theta_sem_antena).
    # Escolhemos a^2 para que a temperatura média no tumor seja 43 graus.
    def media_no_tumor(theta):
        return theta[malha.t].mean(axis=0)[regiao == 2].mean()
    a_ao_quadrado = ((temperatura_alvo_no_tumor - media_no_tumor(temperatura_sem_antena)) /
                     (media_no_tumor(temperatura_antena_1) - media_no_tumor(temperatura_sem_antena)))
    temperatura = temperatura_sem_antena + a_ao_quadrado * (temperatura_antena_1 - temperatura_sem_antena)

    # Estatísticas (todos os tetraedros têm o mesmo volume, então a média simples serve)
    temperatura_por_tetraedro = temperatura[malha.t].mean(axis=0)
    no_tumor = temperatura_por_tetraedro[regiao == 2]
    no_saudavel = temperatura_por_tetraedro[regiao == 1]
    resultados = {
        "n": n, "h_cm": 100 * 2 * metade_do_lado / n,
        "incognitas_E": int(base_nedelec.N), "incognitas_theta": int(base_p1.N),
        "media_tumor": no_tumor.mean(), "maximo_tumor": no_tumor.max(),
        "media_saudavel": no_saudavel.mean(), "maximo_saudavel": no_saudavel.max(),
        "razao_de_aquecimento": (no_tumor.mean() - temperatura_do_sangue) /
                                (no_saudavel.mean() - temperatura_do_sangue),
        "a_ao_quadrado": a_ao_quadrado, "tempo_s": time.time() - inicio,
    }
    return malha, regiao, campo_eletrico, base_nedelec, temperatura, base_p1, resultados


# 4. VERIFICAÇÃO COM SOLUÇÕES MANUFATURADAS (cubo unitário)
def verificar_maxwell(lista_de_n, k2=10.0):
    """E_exato = (sin(pi y) sin(pi z), 0, 0): rot rot E = 2 pi^2 E e nu x E = 0 na borda.
    Logo E resolve  rot rot E - k2 E = f  com  f = (2 pi^2 - k2) E_exato."""
    tamanhos, erros_l2, erros_rot = [], [], []
    for n in lista_de_n:
        pontos_1d = np.linspace(0, 1, n + 1)
        malha = MeshTet.init_tensor(pontos_1d, pontos_1d, pontos_1d)
        base = Basis(malha, ElementTetN0(), intorder=ordem_da_quadratura)

        @LinearForm
        def fonte(W, w):
            return (2 * np.pi**2 - k2) * np.sin(np.pi * w.x[1]) * np.sin(np.pi * w.x[2]) * W[0]

        @BilinearForm
        def forma(E, W, w):
            return dot(curl(E), curl(W)) - k2 * dot(E, W)

        arestas_livres = base.complement_dofs(base.get_dofs().all())
        matriz, vetor = asm(forma, base), asm(fonte, base)
        E_numerico = np.zeros(base.N)
        E_numerico[arestas_livres] = sp_linalg.spsolve(matriz[arestas_livres][:, arestas_livres].tocsc(),
                                                       vetor[arestas_livres])

        @Functional
        def erro_l2(w):
            exato = [np.sin(np.pi * w.x[1]) * np.sin(np.pi * w.x[2]), 0 * w.x[0], 0 * w.x[0]]
            return sum((w["Eh"].value[i] - exato[i])**2 for i in range(3))

        @Functional
        def erro_rotacional(w):
            rot_exato = [0 * w.x[0], np.pi * np.sin(np.pi * w.x[1]) * np.cos(np.pi * w.x[2]),
                         -np.pi * np.cos(np.pi * w.x[1]) * np.sin(np.pi * w.x[2])]
            rot_numerico = curl(w["Eh"])
            return sum((rot_numerico[i] - rot_exato[i])**2 for i in range(3))

        campo = base.interpolate(E_numerico)
        tamanhos.append(1.0 / n)
        erros_l2.append(np.sqrt(asm(erro_l2, base, Eh=campo)))
        erros_rot.append(np.sqrt(asm(erro_rotacional, base, Eh=campo)))
    return np.array(tamanhos), np.array(erros_l2), np.array(erros_rot)


def verificar_calor(lista_de_n):
    """theta_exato = sin(pi x) sin(pi y) sin(pi z), com k = c = 1:  -Δθ + θ = (3 pi^2 + 1) theta_exato."""
    tamanhos, erros_l2, erros_h1 = [], [], []
    for n in lista_de_n:
        pontos_1d = np.linspace(0, 1, n + 1)
        malha = MeshTet.init_tensor(pontos_1d, pontos_1d, pontos_1d)
        base = Basis(malha, ElementTetP1(), intorder=ordem_da_quadratura)

        def theta_exato(x):
            return np.sin(np.pi * x[0]) * np.sin(np.pi * x[1]) * np.sin(np.pi * x[2])

        @BilinearForm
        def forma(theta, eta, w):
            return dot(grad(theta), grad(eta)) + theta * eta

        @LinearForm
        def fonte(eta, w):
            return (3 * np.pi**2 + 1) * theta_exato(w.x) * eta

        theta_numerico = solve(*condense(asm(forma, base), asm(fonte, base), D=base.get_dofs().all()))

        @Functional
        def erro_l2(w):
            return (w["th"].value - theta_exato(w.x))**2

        @Functional
        def erro_h1(w):
            x = w.x
            grad_exato = [np.pi * np.cos(np.pi * x[0]) * np.sin(np.pi * x[1]) * np.sin(np.pi * x[2]),
                          np.pi * np.sin(np.pi * x[0]) * np.cos(np.pi * x[1]) * np.sin(np.pi * x[2]),
                          np.pi * np.sin(np.pi * x[0]) * np.sin(np.pi * x[1]) * np.cos(np.pi * x[2])]
            return sum((w["th"].grad[i] - grad_exato[i])**2 for i in range(3))

        campo = base.interpolate(theta_numerico)
        tamanhos.append(1.0 / n)
        erros_l2.append(np.sqrt(asm(erro_l2, base, th=campo)))
        erros_h1.append(np.sqrt(asm(erro_h1, base, th=campo)))
    return np.array(tamanhos), np.array(erros_l2), np.array(erros_h1)


def ordens_observadas(tamanhos, erros):
    return np.log(erros[:-1] / erros[1:]) / np.log(tamanhos[:-1] / tamanhos[1:])


# 5. FIGURAS
def valores_no_plano_z0(base_p1, valores_nos, quantidade=161):
    """Valores de um campo P1 numa grade do plano z = 0 (em blocos, para poupar memória)."""
    eixo = np.linspace(-metade_do_lado, metade_do_lado, quantidade) * 0.999
    grade_x, grade_y = np.meshgrid(eixo, eixo)
    pontos = np.vstack([grade_x.ravel(), grade_y.ravel(), np.zeros(grade_x.size)])
    interpolador = base_p1.interpolator(valores_nos)
    blocos = [interpolador(pontos[:, i:i + 1000]) for i in range(0, pontos.shape[1], 1000)]
    return grade_x, grade_y, np.concatenate(blocos).reshape(grade_x.shape)


def desenhar_corpo_tumor_antena(eixo, cor_corpo="w"):
    t = np.linspace(0, 2 * np.pi, 200)
    eixo.plot(100 * raio_do_corpo * np.cos(t), 100 * raio_do_corpo * np.sin(t), "-", color=cor_corpo, lw=1.2)
    eixo.plot(100 * (centro_do_tumor[0] + raio_do_tumor * np.cos(t)),
              100 * (centro_do_tumor[1] + raio_do_tumor * np.sin(t)), "c--", lw=1.2)
    eixo.plot(100 * posicao_da_antena[0], 100 * posicao_da_antena[1], "*", color="lime", mec="k", ms=11)
    eixo.set_aspect("equal"); eixo.set_xlabel("x [cm]"); eixo.set_ylabel("y [cm]")


if __name__ == "__main__":
    todos = {}

    print("[1] Verificação com soluções manufaturadas")
    ver_maxwell = verificar_maxwell([2, 4, 6, 8, 12])
    ver_calor = verificar_calor([2, 4, 8, 16, 32])
    ordem_l2_maxwell = ordens_observadas(ver_maxwell[0], ver_maxwell[1])
    ordem_rot_maxwell = ordens_observadas(ver_maxwell[0], ver_maxwell[2])
    ordem_l2_calor = ordens_observadas(ver_calor[0], ver_calor[1])
    ordem_h1_calor = ordens_observadas(ver_calor[0], ver_calor[2])
    print("  Maxwell: ordem L2", np.round(ordem_l2_maxwell, 2), " ordem rot", np.round(ordem_rot_maxwell, 2))
    print("  Calor:   ordem L2", np.round(ordem_l2_calor, 2), " ordem H1 ", np.round(ordem_h1_calor, 2))
    todos["verificacao_maxwell"] = {"h": ver_maxwell[0].tolist(), "erro_L2": ver_maxwell[1].tolist(),
                                    "erro_rot": ver_maxwell[2].tolist(),
                                    "ordem_L2": ordem_l2_maxwell.tolist(), "ordem_rot": ordem_rot_maxwell.tolist()}
    todos["verificacao_calor"] = {"h": ver_calor[0].tolist(), "erro_L2": ver_calor[1].tolist(),
                                  "erro_H1": ver_calor[2].tolist(),
                                  "ordem_L2": ordem_l2_calor.tolist(), "ordem_H1": ordem_h1_calor.tolist()}

    fig, eixos = plt.subplots(1, 2, figsize=(9, 3.5))
    h, e_l2, e_rot = ver_maxwell
    eixos[0].loglog(h, e_l2, "o-", label=r"erro de $E$ em $L^2$")
    eixos[0].loglog(h, e_rot, "s-", label=r"erro de $\mathrm{rot}\,E$ em $L^2$")
    eixos[0].loglog(h, e_l2[0] * h / h[0], "k:", label=r"$h$")
    eixos[0].set_title("Maxwell (Nédélec)", fontsize=10)
    h, e_l2, e_h1 = ver_calor
    eixos[1].loglog(h, e_l2, "o-", label=r"erro em $L^2$")
    eixos[1].loglog(h, e_h1, "s-", label=r"erro em $H^1$")
    eixos[1].loglog(h, e_l2[0] * (h / h[0])**2, "k:", label=r"$h^2$")
    eixos[1].loglog(h, e_h1[0] * h / h[0], "k--", label=r"$h$")
    eixos[1].set_title("Calor ($P_1$)", fontsize=10)
    for eixo in eixos:
        eixo.set_xlabel("$h$"); eixo.set_ylabel("erro"); eixo.legend(fontsize=8)
        eixo.grid(alpha=0.3, which="both")
        eixo.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.tight_layout()
    fig.savefig(PASTA_PROJETO / "convergencia.png", dpi=200)
    plt.close(fig)

    print("[2] Caso principal, n = 14")
    malha, regiao, campo_eletrico, base_nedelec, temperatura, base_p1, resumo = simular(14)
    print(" ", {k: round(float(v), 3) for k, v in resumo.items()})
    todos["caso_principal"] = resumo

    # Figura da geometria (corte em z = 0, desenhado com círculos)
    fig, eixo = plt.subplots(figsize=(4.3, 4))
    eixo.set_xlim(-8, 8); eixo.set_ylim(-8, 8)
    eixo.add_patch(plt.Rectangle((-8, -8), 16, 16, fc="#e8f1fa", ec="k"))
    eixo.add_patch(plt.Circle((0, 0), 100 * raio_do_corpo, fc="#f4d6b0", ec="k"))
    eixo.add_patch(plt.Circle(100 * centro_do_tumor[:2], 100 * raio_do_tumor, fc="#b03a2e", ec="k"))
    eixo.plot(100 * posicao_da_antena[0], 100 * posicao_da_antena[1], "*", color="lime", mec="k", ms=12)
    eixo.text(-7.6, 6.8, "água", fontsize=9); eixo.text(-3.8, -2.0, "tecido saudável", fontsize=9)
    eixo.text(0.7, 3.8, "tumor", fontsize=9); eixo.text(-7.7, 1.0, "antena", fontsize=9)
    eixo.set_aspect("equal"); eixo.set_xlabel("x [cm]"); eixo.set_ylabel("y [cm]")
    eixo.set_title("Corte do domínio em $z=0$", fontsize=10)
    fig.tight_layout()
    fig.savefig(PASTA_PROJETO / "geometria.png", dpi=200)
    plt.close(fig)

    # Figura |E| e temperatura em z = 0
    E_ao_quadrado = ((base_nedelec.interpolate(campo_eletrico.real).value**2).sum(axis=0) +
                     (base_nedelec.interpolate(campo_eletrico.imag).value**2).sum(axis=0))
    modulo_de_E_nos_vertices = np.sqrt(np.maximum(base_p1.project(DiscreteField(E_ao_quadrado)), 0))
    gx, gy, modulo_de_E = valores_no_plano_z0(base_p1, modulo_de_E_nos_vertices)
    _, _, temperatura_plano = valores_no_plano_z0(base_p1, temperatura)
    fig, eixos = plt.subplots(1, 2, figsize=(9.2, 4.2))
    im1 = eixos[0].pcolormesh(100 * gx, 100 * gy, modulo_de_E, cmap="viridis", shading="auto")
    eixos[0].set_title(r"Módulo do campo elétrico $|E|$ (unid. arbitrárias)", fontsize=9)
    im2 = eixos[1].pcolormesh(100 * gx, 100 * gy, temperatura_plano, cmap="inferno", shading="auto")
    eixos[1].set_title(r"Temperatura $\theta$ [°C]", fontsize=9)
    for eixo, imagem in zip(eixos, [im1, im2]):
        desenhar_corpo_tumor_antena(eixo); fig.colorbar(imagem, ax=eixo, shrink=0.8)
    fig.tight_layout()
    fig.savefig(PASTA_PROJETO / "campo_temperatura.png", dpi=200)
    plt.close(fig)

    print("[3] Estudo de malha")
    estudo = []
    for n in [8, 10, 12, 14, 16]:
        if n == 14:
            estudo.append(resumo); continue
        r = simular(n)[-1]
        estudo.append(r)
    for r in estudo:
        print(f"  n={r['n']:2d} h={r['h_cm']:.2f} cm  E:{r['incognitas_E']:6d}  máx tumor={r['maximo_tumor']:.2f} "
              f"média saudável={r['media_saudavel']:.2f} máx saudável={r['maximo_saudavel']:.2f} "
              f"razão={r['razao_de_aquecimento']:.2f}  ({r['tempo_s']:.1f} s)")
    todos["estudo_de_malha"] = estudo

    with open(PASTA_PROJETO / "resultados.json", "w") as arquivo:
        json.dump(todos, arquivo, indent=2, default=float)
    print("Pronto.")
