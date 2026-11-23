import numpy as np
import pandas as pd
import streamlit as st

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


configurar_pagina("Visualização")
estudo, nome, df = dados("Visualização")
m = medida(estudo)
grupo = estudo["meta"]["grupo"]
tipo = st.radio(
    "Gráfico",
    ["Barras por grupo", "Linha por observação", "Perfil entre medidas", "Dispersão"],
    horizontal=True,
)
selecionados = (
    st.multiselect("Filtrar grupos", df[grupo].dropna().unique(), max_selections=24)
    if grupo is not None
    else []
)
if selecionados:
    df = df[df[grupo].isin(selecionados)]
meta = metadados(estudo, nome, gráfico=tipo, medida=m, filtros=selecionados)
rotulo = eixo(estudo, m)
if grupo and tipo in ("Barras por grupo", "Perfil entre medidas") and df[grupo].nunique(dropna=False) > 24:
    st.info("Selecione até 24 grupos no filtro para desenhar uma figura legível.")
    st.stop()
if tipo == "Perfil entre medidas":
    medidas = st.multiselect(
        "Medidas na ordem do perfil", estudo["meta"]["medidas"], default=estudo["meta"]["medidas"][:4]
    )
    if not medidas:
        st.info("Selecione ao menos uma medida.")
        st.stop()
    if len({estudo["meta"]["unidades"].get(v) for v in medidas}) > 1:
        st.info("Escolha medidas com a mesma unidade para compartilhar um eixo.")
        st.stop()
    grupos = list(df.groupby(grupo, observed=True)) if grupo is not None else [("Total", df)]
    fig, ax = nova_figura(
        "Perfil das médias", "Medida", estudo["meta"]["unidades"].get(medidas[0]) or "Valor médio"
    )
    linhas = []
    for i, (g, bloco) in enumerate(grupos):
        medias = bloco[medidas].mean()
        ax.plot(
            range(len(medidas)),
            medias,
            color=(CIANO, "#fafafa", "#8bc3cc", "#c5bd9e")[i % 4],
            marker=("o", "s", "^", "D")[i % 4],
            linestyle=("-", "--", ":", "-.")[i % 4],
            label=str(g),
        )
        linhas.extend(
            {"Grupo": str(g), "Medida": v, "Média": medias[v], "N válido": bloco[v].count()}
            for v in medidas
        )
    ax.set_xticks(range(len(medidas)), medidas, rotation=30, ha="right")
    ax.legend(facecolor="#172022", labelcolor="white", fontsize=8)
    tabela = pd.DataFrame(linhas)
    meta["medidas em ordem"] = medidas
elif tipo == "Barras por grupo":
    estatistica = st.selectbox("Estatística", ["Média", "Mediana", "Variância"])
    agg = {"Média": "mean", "Mediana": "median", "Variância": "var"}[estatistica]
    grupos = (
        df.groupby(grupo, observed=True, dropna=False)[m]
        if grupo is not None
        else df.groupby(lambda _: "Total")[m]
    )
    tabela = (
        grupos.agg([agg, "count"])
        .rename(columns={agg: estatistica, "count": "N válido"})
        .rename_axis("Grupo")
        .reset_index()
    )
    unidade = estudo["meta"]["unidades"].get(m)
    eixo_x = f"{m} ({unidade}²)" if estatistica == "Variância" and unidade else rotulo
    fig, ax = nova_figura(f"{estatistica} de {m}", eixo_x, grupo or "Base")
    ax.barh(np.arange(len(tabela)), tabela[estatistica], color=CIANO)
    ax.set_yticks(range(len(tabela)), tabela["Grupo"].astype(str))
    meta["estatística"] = estatistica
elif tipo == "Dispersão":
    outras = [c for c in estudo["meta"]["medidas"] if c != m]
    if not outras:
        st.info("Inclua uma segunda medida numérica na conferência da base.")
        st.stop()
    horizontal = st.selectbox("Medida do eixo horizontal", outras)
    tabela = df[[horizontal, m]].dropna()
    fig, ax = nova_figura(f"{m} por {horizontal}", eixo(estudo, horizontal), rotulo)
    ax.scatter(tabela[horizontal], tabela[m], s=18, alpha=0.6, color=CIANO)
    meta["eixo horizontal"] = horizontal
else:
    ajuda(
        "A linha segue a ordem das linhas no arquivo. Use-a quando essa ordem tiver significado experimental ou temporal."
    )
    x = finitos(df[m])
    tabela = pd.DataFrame({"Linha na base": x.index + 1, m: x.values})
    fig, ax = nova_figura(f"{m} na ordem de origem", "Linha na base original", rotulo)
    ax.plot(tabela.iloc[:, 0], x, color=CIANO, marker="." if len(x) < 250 else None)
if tabela.empty:
    st.info("Nenhum dado válido para o gráfico com estes filtros.")
    st.stop()
resultado(tabela, meta, "visualizacao", fig)
