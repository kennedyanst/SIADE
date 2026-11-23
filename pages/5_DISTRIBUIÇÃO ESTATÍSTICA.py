import numpy as np
import pandas as pd
import streamlit as st
from scipy.stats import gaussian_kde

from analises import finitos
from interface import (
    CIANO,
    ajuda,
    configurar_pagina,
    dados,
    eixo,
    medida,
    metadados,
    nova_figura,
    resultado,
)


configurar_pagina("Distribuições")
estudo, nome, df = dados("Distribuições")
m = medida(estudo)
grupo = estudo["meta"]["grupo"]
selecionados = (
    st.multiselect("Grupos para comparar (até 12)", df[grupo].dropna().unique(), max_selections=12)
    if grupo is not None
    else []
)
k = st.slider("Classes do histograma", 1, 80, 12)
densidade = st.toggle("Mostrar densidade estimada")
ajuda(
    "O histograma usa limites comuns para os grupos. A curva KDE exige pelo menos dois valores distintos. Na escala de densidade, a área de cada histograma vale um."
)
series = [(str(g), finitos(df.loc[df[grupo] == g, m])) for g in selecionados] or [("Total", finitos(df[m]))]
series = [(g, x) for g, x in series if len(x)]
if not series:
    st.info("Nenhuma observação válida na seleção.")
    st.stop()
todos = np.concatenate([x.to_numpy() for _, x in series])
bordas = np.histogram_bin_edges(todos, bins=k if np.ptp(todos) else 1)
fig, ax = nova_figura(f"Distribuição de {m}", eixo(estudo, m), "Densidade" if densidade else "Observações")
linhas = []
for i, (g, x) in enumerate(series):
    cor = (CIANO, "#e4eeee", "#87baba", "#a4afb5")[i % 4]
    estilo = ("-", "--", ":", "-.")[i % 4]
    contagens, _ = np.histogram(x, bins=bordas)
    ax.hist(
        x,
        bins=bordas,
        histtype="step",
        density=densidade,
        color=cor,
        linestyle=estilo,
        linewidth=2,
        label=f"{g} (n={len(x)})",
    )
    if densidade and x.nunique() > 1:
        pontos = np.linspace(bordas[0], bordas[-1], 160)
        ax.plot(pontos, gaussian_kde(x)(pontos), color=cor, linestyle=estilo, alpha=0.7)
    linhas.extend(
        {"Grupo": g, "De": a, "Até": b, "Observações": int(v)}
        for a, b, v in zip(bordas, bordas[1:], contagens)
    )
ax.legend(facecolor="#172022", labelcolor="white", fontsize=8)
resultado(
    pd.DataFrame(linhas),
    metadados(estudo, nome, medida=m, grupos=selecionados, classes=len(bordas) - 1, KDE=densidade),
    "distribuicoes",
    fig,
)
