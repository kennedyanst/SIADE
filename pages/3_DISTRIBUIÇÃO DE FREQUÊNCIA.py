import math

import numpy as np
import pandas as pd
import streamlit as st

from analises import descrever, finitos, frequencias
from interface import (
    ajuda,
    configurar_pagina,
    cores_tema,
    dados,
    derivar,
    eixo,
    estilizar_legenda,
    medida,
    metadados,
    nova_figura,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Descritiva & Frequências",
    subtitulo="Medidas de posição, dispersão, classes de Sturges e polígono de frequência integrados",
)
estudo, nome, df = dados("Frequências")
grupo_col = estudo["meta"].get("grupo")

with st.container(border=True):
    c1, c2, c3 = st.columns([1.4, 1.1, 1.2])
    m = c1.selectbox("Medida numérica", estudo["meta"]["medidas"])
    x = finitos(df[m])
    maximo = min(200, max(1, len(x))) if x.nunique() > 1 else 1
    k_padrao = min(maximo, max(1, math.ceil(1 + math.log2(max(1, len(x))))))
    k = c2.number_input("Número de classes (Sturges)", 1, maximo, k_padrao)
    agrupar_por = c3.selectbox(
        "Agrupar medidas descritivas por",
        [grupo_col, None] if grupo_col else [None],
        format_func=lambda v: f"Coluna: {v}" if v else "Resumo global (sem grupo)",
    )

if x.empty:
    st.info("A medida selecionada não possui valores numéricos válidos nesta versão.")
    st.stop()

desc_global = descrever(df[m])
tab_freq = frequencias(x, k)
largura_h = float(tab_freq["Até"].iat[0] - tab_freq["De"].iat[0])

render_kpis(
    [
        {
            "titulo": "Média ± DP Amostral",
            "valor": f"{desc_global['Média']:.4g} ± {desc_global.get('DP amostral', 0):.3g}",
            "badge": f"n = {desc_global['Válidos']}",
            "sub": f"{desc_global['Ausentes ou inválidos']} ausentes",
            "cor": "cyan",
        },
        {
            "titulo": "Mediana (Q1 – Q3)",
            "valor": f"{desc_global['Mediana']:.4g}",
            "badge": f"IIQ = {desc_global['Q3'] - desc_global['Q1']:.3g}",
            "sub": f"Q1: {desc_global['Q1']:.3g} · Q3: {desc_global['Q3']:.3g}",
            "cor": "emerald",
        },
        {
            "titulo": "Amplitude & Largura (h)",
            "valor": f"{desc_global['Amplitude']:.4g}",
            "badge": f"k = {k} classes",
            "sub": f"Largura h = {largura_h:.4g}",
            "cor": "violet",
        },
        {
            "titulo": "Coef. de Variação (CV)",
            "valor": f"{desc_global['CV (%)']:.2f}%" if pd.notna(desc_global.get("CV (%)")) else "N/A",
            "badge": "Dispersão relativa",
            "sub": f"Mín {desc_global['Mínimo']:.3g} · Máx {desc_global['Máximo']:.3g}",
            "cor": "amber",
        },
    ]
)

aba_freq, aba_pos, aba_imp = st.tabs(
    [
        "◆ Classes de Sturges & Polígono de Frequência",
        "≡ Medidas de Posição e Dispersão (Global / por Grupo)",
        "+ Tratamento Rápido de Ausentes",
    ]
)

with aba_freq:
    ct = cores_tema()
    fig, ax1 = nova_figura(f"Distribuição por Classes — {eixo(estudo, m)}", eixo(estudo, m), "Frequência (fi)")
    centros = 0.5 * (tab_freq["De"].to_numpy() + tab_freq["Até"].to_numpy())
    larguras = np.maximum(tab_freq["Até"].to_numpy() - tab_freq["De"].to_numpy(), 1e-6)
    ax1.bar(centros, tab_freq["Frequência"], width=larguras * 0.9, color=ct["ciano"], alpha=0.42, edgecolor=ct["ciano"], label="Frequência (fi)")
    if len(centros) > 1:
        ax1.plot(centros, tab_freq["Frequência"], color=ct["contraste"], marker="o", linewidth=1.8, label="Polígono (fi)")
        ax2 = ax1.twinx()
        ax2.plot(centros, tab_freq["Acumulada (%)"], color=ct["coral"], marker="s", linestyle="--", linewidth=1.6, label="Acumulada (%)")
        ax2.set_ylabel("Acumulada (%)", color=ct["coral"], fontsize=9)
        ax2.tick_params(colors=ct["coral"], labelsize=8)
        for sp in ax2.spines.values():
            sp.set_visible(False)
    estilizar_legenda(ax1, fontsize=8.5, loc="upper left")
    resultado(
        tab_freq,
        metadados(estudo, nome, medida=m, classes=k, válidos=len(x), amplitude=float(x.max() - x.min())),
        "frequencias",
        fig,
    )

with aba_pos:
    if agrupar_por:
        linhas_desc = [
            {"Grupo": str(g), **descrever(serie)}
            for g, serie in df.groupby(agrupar_por, dropna=False, observed=True)[m]
        ]
    else:
        linhas_desc = [descrever(df[m])]
    resultado(
        pd.DataFrame(linhas_desc),
        metadados(estudo, nome, medida=m, agrupamento=agrupar_por),
        "posicao_dispersao",
    )

with aba_imp:
    metodo_imp = st.selectbox("Método de substituição simples na coluna atual", ["Mediana", "Média", "Moda", "Zero"])
    ausentes = int(df[m].isna().sum())
    st.caption(
        f"{ausentes} valores ausentes em `{m}`. Para métodos avançados multivariados (KNN, ½ LOD, MinProb), utilize o módulo **6. QC, Ausentes & Normalização Ômica**."
    )
    if st.button("Criar versão tratada", type="primary", disabled=ausentes == 0):
        modos = x.mode()
        if (x.empty and metodo_imp != "Zero") or (metodo_imp == "Moda" and len(modos) != 1):
            st.warning("Escolha um método com valor de substituição único definido.")
        else:
            valor = {
                "Zero": 0.0,
                "Mediana": float(x.median()),
                "Média": float(x.mean()),
                "Moda": float(modos.iloc[0]) if len(modos) else 0.0,
            }[metodo_imp]
            nova = df.copy()
            nova[m] = nova[m].fillna(valor)
            derivar(
                estudo,
                nome,
                nova,
                f"{m} · {metodo_imp}",
                {"tratamento": metodo_imp, "coluna": m, "valor": valor, "substituições": ausentes},
            )
            st.rerun()

ajuda(
    "A regra de Sturges define k = ⌈1 + log₂(n)⌉ classes de largura uniforme. DP e variância usam denominador amostral (n − 1)."
)
