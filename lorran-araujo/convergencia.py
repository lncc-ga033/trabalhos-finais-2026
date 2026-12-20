"""Diferenças entre séries na seção fixa, isolando uma discretização por vez."""

import csv

import numpy as np


def comparar(series, destino):
    registros = []
    for grupo, campo in (("tempo", "passo_s"), ("espaco", "h_m")):
        casos = sorted(((r[campo], dados) for r, dados in series
                        if r["caso"] in ("base", grupo)), key=lambda par: -par[0])
        if len(casos) < 2:
            continue
        # Os parâmetros padrão geram grades aninhadas. A interpolação também
        # permite comparar configurações alternativas nos mesmos instantes.
        tempos = casos[0][1][:, 0]
        niveis = [np.interp(tempos, dados[:, 0], dados[:, 2]) for _, dados in casos]
        np.savetxt(destino / f"series_{grupo}.csv", np.column_stack([tempos, *niveis]),
                   delimiter=",", comments="", header="tempo_h," + ",".join(
                       f"{campo}_{valor:g}" for valor, _ in casos))
        diferencas = [np.max(np.abs(a - b)) for a, b in zip(niveis, niveis[1:])]
        for i, (valor, _) in enumerate(casos[:-1]):
            ordem = None
            if i + 2 < len(casos):
                razao = valor / casos[i+1][0]
                if (razao > 1 and np.isclose(razao, casos[i+1][0] / casos[i+2][0])
                        and min(diferencas[i:i+2]) > 0):
                    ordem = np.log(diferencas[i] / diferencas[i+1]) / np.log(razao)
            registros.append(dict(estudo=grupo, resolucao=valor, referencia=casos[-1][0],
                                  erro_max_m=np.max(np.abs(niveis[i] - niveis[-1])),
                                  diferenca_sucessiva_m=diferencas[i], ordem=ordem))
    if registros:
        with (destino / "convergencia.csv").open("w", newline="") as arquivo:
            tabela = csv.DictWriter(arquivo, fieldnames=registros[0])
            tabela.writeheader()
            tabela.writerows(registros)
