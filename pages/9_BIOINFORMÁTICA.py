import numpy as np
import streamlit as st
from scipy.stats import binom

from bioinformatica import ajustar, simular
from interface import CIANO, ajuda, configurar_pagina, dados, metadados, nova_figura, resultado

configurar_pagina("Bioinformática")
st.write(
    "Examine uma família de testes de um experimento de expressão gênica ou de outro ensaio de alto rendimento."
)
modo = st.radio("Origem dos valores de p", ["Simulação didática", "Base importada"], horizontal=True)
if modo == "Simulação didática":
    cenario = st.selectbox("Cenário", ["Nula global", "Mistura com sinais", "Valores discretos"])
    a, b = st.columns(2)
    n = a.slider("Número de hipóteses", 100, 10000, 1000, step=100)
    seed = b.number_input("Semente", 0, 2**32 - 1, 42)
    tabela = simular(cenario, n, seed)
    coluna, identificador = "p bruto", "Hipótese"
    meta = {"origem": "Simulação", "cenário": cenario, "semente": seed}
else:
    estudo, nome, tabela = dados("Bioinformática")
    st.caption(
        "Use a tabela completa de resultados de um contraste, com um teste por linha. Filtrar apenas genes significativos distorce o diagnóstico e o ajuste."
    )
    coluna = st.selectbox("Coluna de p bruto", estudo["meta"]["medidas"])
    ids = [None, *[c for c in tabela if c != coluna]]
    identificador = st.selectbox(
        "Identificador do teste", ids, format_func=lambda x: x or "Número da linha"
    )
    meta = metadados(estudo, nome, coluna_p=coluna, identificador=identificador)
metodos = {
    "Benjamini–Hochberg (FDR)": "fdr_bh",
    "Benjamini–Yekutieli (FDR)": "fdr_by",
    "Holm (erro familiar)": "holm",
}
a, b = st.columns(2)
metodo = a.selectbox("Correção para múltiplos testes", metodos)
alfa = b.selectbox("Limiar", [0.01, 0.05, 0.1], index=1)
try:
    res = ajustar(tabela, coluna, alfa, metodos[metodo])
except ValueError as erro:
    st.warning(str(erro))
    st.stop()
res.insert(0, "Teste", tabela[identificador].to_numpy() if identificador else tabela.index.to_numpy() + 1)
st.write(
    f"{len(res)} testes · {(res['p bruto'] <= alfa).sum()} com p bruto ≤ {alfa:g} · {res['Selecionada'].sum()} após ajuste"
)
k = st.slider("Classes do histograma", 5, 50, 20)
fig, ax = nova_figura("Distribuição dos valores de p brutos", "Valor de p", "Número de testes")
ax.hist(res["p bruto"], bins=np.linspace(0, 1, k + 1), color=CIANO, edgecolor="#122426")
ax.axhline(len(res) / k, color="white", linestyle="--", label="Esperado sob a nula")
if st.checkbox("Mostrar faixa de referência por classe"):
    inferior, superior = binom.interval(0.95, len(res), 1 / k)
    ax.axhspan(inferior, superior, color="white", alpha=0.12, label="95% por classe")
    st.caption(
        "A faixa binomial é pontual e pressupõe testes independentes e valores de p uniformes. Ao observar todas as classes, uma ou mais podem sair da faixa por acaso. A correlação entre genes também pode alterar a dispersão."
    )
ax.legend(facecolor="#172022", labelcolor="white")
st.caption(
    "A linha tracejada marca a contagem esperada por classe sob a nula global com valores de p contínuos e calibrados."
)
ajuda(
    "Um excesso à esquerda pode refletir sinais reais ou problemas de calibração. Picos também podem surgir em testes discretos. O formato sozinho não identifica a causa. A FDR é a proporção esperada de falsos achados entre as rejeições, considerando zero quando não há rejeições. BH pressupõe independência ou certas formas de dependência positiva; BY admite dependência arbitrária. Holm controla a probabilidade de pelo menos uma rejeição falsa na família."
)
resultado(
    res, {**meta, "método": metodo, "alfa": alfa, "classes": k, "testes": len(res)}, "bioinformatica", fig
)
st.markdown(
    "[Breheny, Stromberg e Lambert (2018) · p-Value Histograms: Inference and Diagnostics](https://doi.org/10.3390/ht7030023)"
)
