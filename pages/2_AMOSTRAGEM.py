import numpy as np
import pandas as pd
import streamlit as st
from scipy import stats

from analises import METODOS, sortear
from interface import (
    ajuda,
    configurar_pagina,
    cores_tema,
    dados,
    derivar,
    estilizar_legenda,
    metadados,
    nova_figura,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Amostragem",
    subtitulo="Sorteio reprodutível e comparação direta contra os parâmetros da população",
)
estudo, nome, df = dados("Amostragem")

# Barra horizontal compacta de parâmetros
with st.container(border=True):
    c1, c2, c3, c4 = st.columns([1.4, 1.3, 1.0, 0.9])
    metodo = c1.selectbox("Desenho amostral", METODOS)
    coluna = None
    limite = len(df)
    if metodo in ("Estratificada", "Por conglomerados"):
        opcoes = list(df.columns)
        padrao = estudo["meta"].get("grupo")
        coluna = c2.selectbox(
            "Estrato / Conglomerado",
            opcoes,
            index=opcoes.index(padrao) if padrao in opcoes else 0,
        )
        if metodo == "Por conglomerados":
            limite = max(1, int(df[coluna].nunique(dropna=True)))
    else:
        c2.text_input("Estrato / Conglomerado", value="Não aplicável", disabled=True)

    n = c3.number_input(
        "Conglomerados" if metodo == "Por conglomerados" else "Tamanho (n)",
        min_value=1,
        max_value=max(1, limite),
        value=min(10 if metodo != "Por conglomerados" else max(1, limite // 2), max(1, limite)),
    )
    semente = c4.number_input("Semente (Seed)", 0, 2**32 - 1, 42)

    b1, b2 = st.columns([1, 1])
    gerar_click = b1.button("Gerar amostra", type="primary", width="stretch")

explicacoes = {
    "Aleatória simples": "Sorteio de linhas sem reposição com igual probabilidade para todos os elementos.",
    "Sistemática": "Início aleatório uniforme e passo constante N/n na ordem original. Evite quando houver ciclos periódicos.",
    "Estratificada": "Alocação proporcional por maiores restos, preservando a representatividade de cada estrato.",
    "Por conglomerados": "Sorteia grupos naturais inteiros (ex.: lotes, clínicas) e inclui todas as observações dos grupos sorteados.",
}

params = {"método": metodo, "quantidade solicitada": n, "semente": semente, "coluna": coluna}
assinatura = (estudo["id"], nome, metodo, n, semente, coluna)

if gerar_click:
    try:
        st.session_state.sorteio = assinatura, sortear(df, metodo, n, semente, coluna)
    except ValueError as erro:
        st.warning(str(erro))

previa = st.session_state.get("sorteio")
with b2:
    usar_disabled = not (previa is not None and previa[0] == assinatura)
    if st.button("Usar esta amostra no pipeline", disabled=usar_disabled, width="stretch"):
        derivar(estudo, nome, previa[1], metodo, params)
        del st.session_state.sorteio
        st.rerun()

med_ref = estudo["meta"]["medidas"][0]
pop_s = estudo["bases"]["Original"]["df"][med_ref].dropna()
amost_s = previa[1][med_ref].dropna() if (previa is not None and previa[0] == assinatura) else df[med_ref].dropna()

erro_abs = float(amost_s.mean() - pop_s.mean()) if (len(amost_s) and len(pop_s)) else 0.0
render_kpis(
    [
        {
            "titulo": f"Média População ({med_ref})",
            "valor": f"{pop_s.mean():.4g}" if len(pop_s) else "—",
            "badge": "Referência",
            "sub": f"N = {len(pop_s):,}",
            "cor": "cyan",
        },
        {
            "titulo": "Média na Amostra / Versão",
            "valor": f"{amost_s.mean():.4g}" if len(amost_s) else "—",
            "badge": f"Δ = {erro_abs:+.3g}",
            "sub": f"n = {len(amost_s):,}",
            "cor": "emerald",
        },
        {
            "titulo": "DP População vs. Amostra",
            "valor": f"{pop_s.std():.3g} / {amost_s.std():.3g}" if len(amost_s) > 1 else "—",
            "badge": "Dispersão",
            "sub": f"Fração: {len(amost_s)/max(1,len(pop_s))*100:.1f}%",
            "cor": "violet",
        },
        {
            "titulo": "Versões no Estudo",
            "valor": f"{len(estudo['bases'])}",
            "badge": estudo["ativo"],
            "sub": metodo,
            "cor": "amber",
        },
    ]
)

aba_prev, aba_comp = st.tabs(
    [
        "≡ Amostra Sorteada / Prévia",
        "◆ Comparativo Gráfico: População vs. Versões Salvas",
    ]
)

with aba_prev:
    if previa is not None and previa[0] == assinatura:
        amostra = previa[1]
        st.caption(f"Prévia gerada com {len(amostra):,} linhas · Clique em **Usar esta amostra no pipeline** acima para ativá-la.")
        resultado(
            amostra,
            metadados(estudo, nome, **params, posições_de_origem=amostra.index.to_list()),
            "amostragem",
        )
    else:
        st.info("Clique em **Gerar amostra** acima para inspecionar uma nova prévia de sorteio, ou alterne para a aba de comparativo.")

with aba_comp:
    med_comp = st.selectbox("Variável para comparação entre versões", estudo["meta"]["medidas"], key="med_comp_amost")
    linhas_comp = []
    nomes_v, medias_v, erros_v = [], [], []
    for versao, item in estudo["bases"].items():
        x = item["df"][med_comp].dropna()
        if x.empty:
            continue
        ep = float(x.std() / np.sqrt(len(x))) if len(x) > 1 else 0.0
        ic95 = float(stats.t.ppf(0.975, len(x) - 1) * ep) if len(x) > 1 and versao != "Original" else 0.0
        nomes_v.append(versao)
        medias_v.append(float(x.mean()))
        erros_v.append(ic95)
        linhas_comp.append(
            {
                "Versão": versao,
                "N válido": len(x),
                "Média": round(float(x.mean()), 4),
                "Mediana": round(float(x.median()), 4),
                "DP": round(float(x.std()), 4) if len(x) > 1 else 0.0,
                "Variância": round(float(x.var()), 4) if len(x) > 1 else 0.0,
                "CV (%)": round(float(100 * x.std() / x.mean()), 2) if len(x) > 1 and x.mean() > 0 else np.nan,
            }
        )

    ct = cores_tema()
    fig, ax = nova_figura(f"Comparativo de Médias e IC 95% — {med_comp}", "Versão / Desenho", med_comp)
    cores_bar = [ct["ciano"] if v == "Original" else ct["paleta"][i % len(ct["paleta"])] for i, v in enumerate(nomes_v)]
    ax.bar(range(len(nomes_v)), medias_v, yerr=erros_v, capsize=5, color=cores_bar, alpha=0.85, ecolor=ct["contraste"], width=0.52)
    if medias_v:
        ax.axhline(medias_v[0], color=ct["esmeralda"], linestyle="--", linewidth=1.4, label=f"População Original ({medias_v[0]:.4g})")
        estilizar_legenda(ax, fontsize=8.5)
    ax.set_xticks(range(len(nomes_v)), nomes_v, rotation=20, ha="right")
    resultado(pd.DataFrame(linhas_comp), metadados(estudo, nome, comparação=med_comp), "comparativo_amostras", fig)

ajuda(explicacoes[metodo])
