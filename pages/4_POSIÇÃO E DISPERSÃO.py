import pandas as pd
import streamlit as st

from analises import descrever
from interface import ajuda, configurar_pagina, dados, eixo, medida, metadados, render_kpis, resultado


configurar_pagina(
    "Posição e dispersão",
    subtitulo="Estatísticas descritivas detalhadas com filtros multicritério por categoria",
)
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

res_global = descrever(df[m])
if res_global["Válidos"] > 0:
    render_kpis(
        [
            {"titulo": "Observações Válidas", "valor": f"{res_global['Válidos']:,}", "badge": "Filtrado" if filtros else "Completo", "sub": f"{res_global['Ausentes ou inválidos']} ausentes", "cor": "cyan"},
            {"titulo": "Média", "valor": f"{res_global['Média']:.4g}", "badge": f"DP = {res_global['DP amostral']:.3g}", "sub": eixo(estudo, m), "cor": "emerald"},
            {"titulo": "Mediana", "valor": f"{res_global['Mediana']:.4g}", "badge": f"Q1={res_global['Q1']:.3g} · Q3={res_global['Q3']:.3g}", "sub": f"Amplitude: {res_global['Amplitude']:.3g}", "cor": "violet"},
            {"titulo": "CV (%)", "valor": f"{res_global['CV (%)']:.2f}%" if pd.notna(res_global.get("CV (%)")) else "N/A", "badge": "Relativo", "sub": f"Variância: {res_global['Variância']:.3g}", "cor": "amber"},
        ]
    )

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
    linhas = [res_global]

ajuda(
    "DP e variância usam o denominador n − 1. O CV usa DP/média × 100 e pressupõe escala de razão positiva."
)
resultado(
    pd.DataFrame(linhas),
    metadados(estudo, nome, medida=m, agrupamento=grupo if agrupar else None, filtros=filtros),
    "descritiva",
)
