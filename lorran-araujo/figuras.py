"""Figuras em formato vetorial e raster para o artigo."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AZUL, VERDE, LARANJA = "#17436b", "#017e80", "#c34e22"


def salvar(fig, pasta, nome):
    for formato in ("pdf", "png"):
        fig.savefig(pasta / f"{nome}.{formato}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def graficos(pasta, m, dados, x, perfis, linhas):
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "axes.axisbelow": True, "grid.alpha": .2,
                         "axes.titlelocation": "left", "axes.titleweight": "bold",
                         "font.size": 10, "legend.frameon": False, "pdf.fonttype": 42})
    secao = m["secao_km"]
    r = linhas[0]
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(8, 6.6), layout="constrained")
    ax.set_title("Propagação da onda ao longo do trecho idealizado")
    for i, (t, w) in enumerate(perfis.items()):
        ax.plot(x, w, lw=2, color=plt.cm.viridis(.08 + .78*i/max(1, len(perfis)-1)),
                label=f"{t:g} h")
    ax.axvline(secao, ymax=.83, color="#485766", ls="--", lw=1)
    ax.text(secao, .68, " São Francisco", transform=ax.get_xaxis_transform(), fontsize=9)
    ax.set(xlim=(0, x[-1]), xlabel="Distância a partir de Três Marias (km)", ylabel="Elevação (m)")
    ax.legend(ncol=min(5, len(perfis)), fontsize=9, loc="upper right")
    bx.set_title("Evolução do nível na entrada e na seção de observação")
    t, entrada, nivel = dados.T
    bx.plot(t, entrada, color=AZUL, lw=2, label="Três Marias")
    bx.plot(t, nivel, color=VERDE, lw=2.4, label=f"São Francisco ({secao:g} km)")
    bx.axhline(m["limiar_m"], color=LARANJA, lw=1, ls=":", label="Limiar de chegada")
    bx.plot(r["pico_h"], r["pico_m"], "o", color=VERDE)
    bx.annotate(f'Pico de {r["pico_m"]:.3f} m em {r["pico_h"]:.2f} h',
                (r["pico_h"], r["pico_m"]), xytext=(0, 10), textcoords="offset points",
                ha="center", fontsize=9)
    if r["chegada_h"] is not None:
        bx.axvline(r["chegada_h"], ymax=.48, color=LARANJA, ls="--", lw=1)
    bx.set(xlim=(0, t[-1]), xlabel="Tempo desde o início do pulso (h)", ylabel="Elevação (m)")
    bx.legend(loc="upper left", bbox_to_anchor=(.23, 1), fontsize=9)
    salvar(fig, pasta, "propagacao")

    if len(linhas) == 1:
        return
    fig, eixos = plt.subplots(2, 2, figsize=(8, 5.2), layout="constrained")
    for j, (tipo, campo, rotulo) in enumerate([("espaco", "h_m", "Tamanho do elemento (m)"),
                                              ("tempo", "passo_s", "Passo de tempo (s)")]):
        serie = sorted((l for l in linhas if l["caso"] in ("base", tipo)),
                       key=lambda l: -l[campo])
        nomes = [f"{l[campo]:g}" for l in serie]
        for i, (chave, unidade) in enumerate([("pico_m", "Pico (m)"), ("chegada_h", "Chegada (h)")]):
            ax = eixos[i, j]
            ax.plot(nomes, [l[chave] for l in serie], "o-", color=[AZUL, VERDE][j], lw=2)
            if len(nomes) > 5:
                ax.tick_params(axis="x", labelsize=8, rotation=30)
            ax.set_ylabel(unidade)
            ax.ticklabel_format(axis="y", useOffset=False)
            if i == 0:
                ax.set_title(["Refinamento espacial", "Refinamento temporal"][j])
            else:
                ax.set_xlabel(rotulo)
    salvar(fig, pasta, "refinamento")


def grafico_adveccao(pasta, comparacao, difusao, zoom=(0, 120)):
    """Compara as malhas em um instante comum e os mínimos de toda a simulação."""
    fig = plt.figure(figsize=(8, 6), layout="constrained")
    grade = fig.add_gridspec(2, 2, height_ratios=[1.25, 1])
    ax = fig.add_subplot(grade[0, :])
    detalhe = fig.add_subplot(grade[1, 0])
    bx = fig.add_subplot(grade[1, 1])
    detalhe.axhline(0, color="#52606b", lw=.8)
    ax.axvspan(*zoom, color=AZUL, alpha=.07)
    detalhe.set(title="Detalhe do trecho sombreado", xlabel="Distância (km)",
                ylabel="Elevação (mm)", xlim=zoom)
    rotulos, minimos, cores = [], [], []
    for i, (r, x, perfis) in enumerate(comparacao):
        t, w = next(iter(perfis.items()))
        cor = [LARANJA, AZUL, VERDE][i % 3]
        rotulo = f"h = {r['h_m']/1000:g} km, Pe = {r['peclet']:g}"
        ax.plot(x, w, color=cor, label=rotulo, lw=1.9,
                marker="o" if r["elementos"] <= 50 else None, ms=3)
        janela = (x >= zoom[0]) & (x <= zoom[1])
        detalhe.plot(x[janela], 1000*w[janela], color=cor, lw=1.6,
                     marker="o" if r["elementos"] <= 50 else None, ms=3)
        rotulos.append(f"{r['h_m']/1000:g} km")
        minimos.append(100 * r["minimo_global_m"])
        cores.append(cor)
    ax.axhline(0, color="#52606b", lw=.8)
    ax.set(title=f"Perfil em {t:g} h   |   D = {difusao:g} m²/s, Δt = {r['passo_s']:g} s",
           xlabel="Distância a partir de Três Marias (km)", ylabel="Elevação (m)")
    ax.legend(fontsize=9)
    barras = bx.barh(rotulos, minimos, color=cores, height=.5)
    bx.bar_label(barras, labels=[f"{v:.4g}" for v in minimos], padding=4)
    escala = max(abs(min(minimos)), 1e-8)
    bx.set_xlim(-1.45 * escala, .14 * escala)
    bx.set_title("Mínimo global (cm)")
    bx.invert_yaxis()
    salvar(fig, pasta, "adveccao")
