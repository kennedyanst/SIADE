import pandas as pd
import streamlit as st

from analises import descrever
from interface import ajuda, configurar_pagina, dados, eixo, medida, metadados, resultado


configurar_pagina("Posição e dispersão")
estudo, nome, df = dados("Posição e dispersão")
m = medida(estudo)
grupo = estudo["meta"]["grupo"]
filtros = {}
with st.expander("Filtrar observações"):
    for c in st.multiselect("Colunas de filtro", df.columns):
        valores = st.multiselect(f"Valores de {c}", df[c].dropna().unique())
        if valores:
            filtros[c] = valores
            df = df[df[c].isin(valores)]
if df.empty:
    st.info("Nenhuma linha corresponde aos filtros escolhidos.")
    st.stop()
agrupar = grupo is not None and st.toggle(f"Resumir por {grupo}", value=True)
if agrupar:
    if df[grupo].nunique(dropna=False) > 200:
        st.info("Use os filtros para resumir até 200 grupos por vez.")
        st.stop()
    linhas = [
        {"Grupo": str(g), **descrever(serie)}
        for g, serie in df.groupby(grupo, dropna=False, observed=True)[m]
    ]
else:
    linhas = [descrever(df[m])]
st.subheader(eixo(estudo, m))
st.caption(f"{len(df)} linhas após os filtros")
ajuda(
    "DP e variância usam o denominador n − 1. O CV usa DP/média × 100 e pressupõe escala de razão com zero significativo. Ele é omitido para médias nulas ou negativas."
)
resultado(
    pd.DataFrame(linhas),
    metadados(estudo, nome, medida=m, agrupamento=grupo if agrupar else None, filtros=filtros),
    "descritiva",
)
