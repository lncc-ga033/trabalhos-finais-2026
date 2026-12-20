"""Executa o cenário idealizado e, opcionalmente, os estudos de refinamento."""

import argparse
import csv
import json
import sys
import tomllib
from pathlib import Path

import numpy as np



def inteiro_positivo(valor, nome):
    if valor < 1 or not np.isclose(valor, round(valor), rtol=0, atol=1e-8):
        raise ValueError(f"{nome} precisa ser um inteiro positivo.")
    return round(valor)


def simular(m, ne, dt, perfis_h):
    from modelo import resolver

    L, secao = 1000 * m["comprimento_km"], 1000 * m["secao_km"]
    c, D = m["celeridade_m_s"], m["difusao_m2_s"]
    duracao, amplitude = m["duracao_pulso_h"], m["amplitude_m"]
    ne = inteiro_positivo(ne, "Número de elementos")
    if not 0 < secao < L or min(dt, c, D, duracao, amplitude, m["limiar_m"]) <= 0:
        raise ValueError("A seção deve ser interna e os parâmetros devem ser positivos.")
    nt = inteiro_positivo(m["tempo_final_h"] * 3600 / dt, "Número de passos")
    if duracao > m["tempo_final_h"] or dt >= duracao * 3600:
        raise ValueError("É necessário resolver o pulso completo no tempo.")
    horas = np.arange(nt + 1) * dt / 3600
    entrada = np.where(horas < duracao, amplitude * np.sin(np.pi * horas / duracao)**2, 0.)
    indices = {int(np.argmin(abs(horas - t))) for t in perfis_h}
    serie = np.empty_like(horas)
    perfis = {}
    minimo = maximo = 0.0
    for n, (x, w) in enumerate(resolver(ne, L, c, D, dt, entrada)):
        if not np.isfinite(w).all():
            raise ArithmeticError(f"Solução não finita no passo {n}.")
        serie[n] = np.interp(secao, x, w)
        minimo, maximo = min(minimo, w.min()), max(maximo, w.max())
        if n in indices:
            perfis[horas[n]] = w.copy()

    pico = int(serie.argmax())
    atingiu = np.flatnonzero(serie >= m["limiar_m"])
    resumo = dict(elementos=ne, h_m=L/ne, passo_s=dt, peclet=c*L/(2*D*ne),
                  chegada_h=float(horas[atingiu[0]]) if atingiu.size else None,
                  pico_h=float(horas[pico]), pico_m=float(serie[pico]),
                  razao_pico=float(serie[pico]/amplitude),
                  minimo_global_m=float(minimo), maximo_global_m=float(maximo))
    return resumo, np.column_stack((horas, entrada, serie)), x / 1000, perfis


def salvar_perfis(caminho, x, perfis):
    np.savetxt(caminho, np.column_stack([x, *perfis.values()]),
               delimiter=",", comments="", header="x_km," + ",".join(f"w_{t:g}h_m" for t in perfis))


def executar(config, destino, estudo):
    m, d, exp = (config[k] for k in ("modelo", "discretizacao", "experimentos"))
    ne, dt = d["elementos"], d["passo_s"]
    if not exp["perfis_h"] or any(t < 0 or t > m["tempo_final_h"] for t in exp["perfis_h"]):
        raise ValueError("Escolha instantes de perfil dentro do intervalo simulado.")
    destino.mkdir(parents=True, exist_ok=True)
    casos = [("base", ne, dt, m)]
    if estudo:
        casos += [("espaco", n, dt, m) for n in exp["elementos"] if n != ne]
        casos += [("tempo", ne, p, m) for p in exp["passos_s"] if p != dt]
        maior = m["comprimento_km"] + exp["extensao_km"]
        n_maior = inteiro_positivo(ne * maior / m["comprimento_km"], "Malha estendida")
        if n_maior <= ne:
            raise ValueError("A extensão deve acrescentar elementos ao domínio.")
        casos.append(("saida", n_maior, dt, dict(m, comprimento_km=maior)))

        adv = config["adveccao"]
        if not 0 <= adv["perfil_h"] <= m["tempo_final_h"]:
            raise ValueError("O perfil de advecção deve estar dentro da simulação.")
        for n in adv["elementos"]:
            casos.append(("adveccao", n, dt, dict(m, difusao_m2_s=adv["difusao_m2_s"])))

    series = []
    comparacao = []
    linhas = []
    for tipo, n, p, modelo in casos:
        print(f"{tipo}: {n} elementos, passo de {p} s", flush=True)
        instantes = exp["perfis_h"] if tipo in ("base", "espaco") else []
        if tipo == "adveccao":
            instantes = [adv["perfil_h"]]
        resumo, dados, x, perfis = simular(modelo, n, p, instantes)
        linhas.append(dict(caso=tipo, comprimento_km=modelo["comprimento_km"],
                           difusao_m2_s=modelo["difusao_m2_s"], **resumo))
        if tipo in ("base", "espaco", "tempo"):
            series.append((linhas[-1], dados))
        if tipo == "adveccao":
            salvar_perfis(destino / f"adveccao_{n}_elementos.csv", x, perfis)
            comparacao.append((resumo, x, perfis))
        if tipo == "espaco":
            salvar_perfis(destino / f"perfis_{n}_elementos.csv", x, perfis)
        if tipo == "base":
            base = dados, x, perfis
            print(json.dumps(resumo, indent=2))
    dados, x, perfis = base
    np.savetxt(destino / "serie.csv", dados, delimiter=",", comments="",
               header="tempo_h,entrada_m,secao_m")
    salvar_perfis(destino / "perfis.csv", x, perfis)
    with (destino / "resumo.csv").open("w", newline="") as arquivo:
        tabela = csv.DictWriter(arquivo, fieldnames=linhas[0].keys())
        tabela.writeheader()
        tabela.writerows(linhas)
    (destino / "configuracao.json").write_text(json.dumps(config, indent=2) + "\n")
    if estudo:
        from convergencia import comparar
        comparar(series, destino)
    from figuras import graficos, grafico_adveccao
    if comparacao:
        grafico_adveccao(destino, comparacao, adv["difusao_m2_s"], adv["zoom_km"])
    graficos(destino, m, dados, x, perfis, linhas)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--estudo", action="store_true")
    parser.add_argument("--config", type=Path, default=Path("parametros.toml"))
    parser.add_argument("--saida", type=Path)
    args = parser.parse_args()
    # Evita que o PETSc interprete as opções da simulação como opções do solver.
    sys.argv = sys.argv[:1]
    pasta = args.saida or Path("resultados") / ("estudo" if args.estudo else "base")
    executar(tomllib.loads(args.config.read_text()), pasta, args.estudo)
    print(f"Resultados em {pasta}")
