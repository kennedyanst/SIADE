import pandas as pd
import streamlit as st

from analises import METODOS, sortear
from interface import ajuda, configurar_pagina, dados, derivar, link, metadados, resultado


configurar_pagina("Amostragem")
estudo, nome, df = dados("Amostragem")
st.write("Escolha o desenho e confira as linhas sorteadas antes de usar a amostra.")
metodo = st.radio("Desenho amostral", METODOS, horizontal=True)
explicacoes = {
    "Aleatória simples": "Sorteio de linhas sem reposição, com a mesma probabilidade para cada linha.",
    "Sistemática": "Um início aleatório e passo N/n selecionam posições na ordem original. Verifique se há periodicidade na lista.",
    "Estratificada": "Alocação proporcional por maiores restos. Estratos pequenos podem receber zero observações quando a amostra é pequena.",
    "Por conglomerados": "Sorteie unidades naturais, como escolas ou lotes. Todas as linhas dos conglomerados selecionados entram na amostra.",
}
ajuda(explicacoes[metodo])
coluna = None
limite = len(df)
if metodo in ("Estratificada", "Por conglomerados"):
    opcoes = list(df.columns)
    padrao = estudo["meta"]["grupo"]
    coluna = st.selectbox(
        "Identificador do estrato ou conglomerado",
        opcoes,
        index=opcoes.index(padrao) if padrao in opcoes else 0,
    )
    if metodo == "Por conglomerados":
        limite = df[coluna].nunique()
if not limite:
    st.info("Escolha uma coluna com identificadores válidos.")
    st.stop()
a, b = st.columns(2)
n = a.number_input(
    "Conglomerados a sortear" if metodo == "Por conglomerados" else "Linhas a sortear",
    1,
    limite,
    min(10, limite),
)
semente = b.number_input("Semente", 0, 2**32 - 1, 42)
params = {"método": metodo, "quantidade solicitada": n, "semente": semente, "coluna": coluna}
assinatura = (estudo["id"], nome, metodo, n, semente, coluna)
if st.button("Gerar amostra", type="primary"):
    try:
        st.session_state.sorteio = assinatura, sortear(df, metodo, n, semente, coluna)
    except ValueError as erro:
        st.warning(str(erro))
previa = st.session_state.get("sorteio")
if previa is not None and previa[0] == assinatura:
    amostra = previa[1]
    st.subheader(f"Prévia · {len(amostra)} linhas sorteadas")
    resultado(
        amostra, metadados(estudo, nome, **params, posições_de_origem=amostra.index.to_list()), "amostragem"
    )
    if st.button("Usar esta amostra", type="primary"):
        derivar(estudo, nome, amostra, metodo, params)
        del st.session_state.sorteio
        st.rerun()
if len(estudo["bases"]) > 1:
    st.caption("A versão selecionada acompanha você nos próximos módulos.")
    with st.container(horizontal=True):
        link("Posição e dispersão", "Analisar a amostra →")
        link("Visualização", "Ver gráficos →")
    with st.expander("Comparar versões"):
        medida = st.selectbox("Medida para comparação", estudo["meta"]["medidas"])
        linhas = []
        for versao, item in estudo["bases"].items():
            x = item["df"][medida].dropna()
            linhas.append(
                {
                    "Versão": versao,
                    "N válido": len(x),
                    "Média": x.mean(),
                    "Mediana": x.median(),
                    "DP": x.std(),
                    "Variância": x.var(),
                    "CV (%)": 100 * x.std() / x.mean() if x.mean() > 0 else None,
                }
            )
        st.dataframe(pd.DataFrame(linhas), hide_index=True, width="stretch")
