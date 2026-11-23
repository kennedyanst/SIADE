from hashlib import sha256
import networkx as nx
import numpy as np
import streamlit as st

from fasta import composicao, registros_fasta
from interface import aviso_dados, CIANO, ajuda, configurar_pagina, nova_figura, resultado


configurar_pagina("Genômica")
st.write("Explore a composição e a vizinhança de aminoácidos de um registro por vez.")
aviso_dados()
st.caption("Até 1 MiB e 500 registros. A leitura descritiva usa a primeira base e o código padrão.")
arquivo = st.file_uploader("Arquivo de nucleotídeos FASTA", type=["fasta", "fna", "fa"], max_upload_size=1)
ajuda(
    "Leitura descritiva a partir da primeira base de cada registro, com o código padrão. A contagem inclui trincas completas. Paradas e trincas ambíguas interrompem a adjacência. O quadro de leitura precisa ser adequado à pergunta do estudo."
)
if arquivo is None:
    st.session_state.pop("leitura_fasta", None)
    st.stop()
try:
    bruto = arquivo.getvalue()
    chave = sha256(bruto).hexdigest()
    cache = st.session_state.get("leitura_fasta")
    if cache is None or cache["chave"] != chave:
        cache = {"chave": chave, "registros": registros_fasta(bruto)}
        st.session_state["leitura_fasta"] = cache
    registros = cache["registros"]
except (UnicodeError, ValueError) as erro:
    st.warning(str(erro))
    st.stop()
i = st.selectbox(
    "Registro FASTA", range(len(registros)), format_func=lambda j: f"{j+1} · {registros[j][0]}"
)
titulo, seq = registros[i]
st.caption(
    f"{arquivo.name} · registro {i+1} de {len(registros)} · {len(seq)} nucleotídeos · {len(seq)%3} bases finais fora de uma trinca"
)
with st.expander("Sequência do registro"):
    st.caption("Prévia dos primeiros 2.000 nucleotídeos")
    st.code(seq[:2000], wrap_lines=True)
cab_publico = titulo if st.checkbox("Manter cabeçalho original no arquivo baixado") else f"registro-{i+1}"
st.download_button(
    "Baixar registro FASTA",
    f">{cab_publico}\n{seq}\n",
    f"registro-{i+1}.fasta",
    "text/plain",
    on_click="ignore",
)
if cache.get("indice") != i:
    cache["tabelas"] = composicao(seq)
    cache["indice"] = i
tab, viz = cache["tabelas"]
meta = {
    "arquivo": arquivo.name,
    "sha256": chave,
    "registro": i + 1,
    "cabeçalho": titulo,
    "nucleotídeos": len(seq),
    "código": "padrão",
    "início da leitura": 1,
    "bases finais": len(seq) % 3,
}
if tab.empty:
    st.info("O registro tem menos de três bases.")
    st.stop()
modo = st.radio("Resultado", ["Composição", "Adjacência", "Correlação dos perfis"], horizontal=True)
if modo == "Composição":
    totais = tab.groupby("Aminoácido")["Quantidade"].sum().sort_values()
    fig, ax = nova_figura("Composição do registro", "Trincas", "")
    ax.barh(totais.index, totais.values, color=CIANO)
    resultado(tab, {**meta, "método": "Contagem por aminoácido e códon"}, "composicao", fig)
elif viz.empty:
    st.info("O registro não contém pares de aminoácidos adjacentes válidos.")
elif modo == "Adjacência":
    fig, ax = nova_figura("Vizinhanças observadas")
    ax.axis("off")
    grafo = nx.from_pandas_edgelist(
        viz, "Anterior", "Seguinte", edge_attr="Ocorrências", create_using=nx.DiGraph
    )
    pos = nx.spring_layout(grafo, seed=42, weight="Ocorrências")
    nx.draw_networkx(
        grafo,
        pos,
        ax=ax,
        labels={n: n.split(" (")[0] for n in grafo},
        node_size=530,
        node_color="#275356",
        edge_color="#688b8c",
        font_color="white",
        font_size=7,
        arrowsize=8,
    )
    resultado(viz, {**meta, "método": "Adjacência dirigida entre resíduos consecutivos"}, "adjacencia", fig)
else:
    matriz = viz.pivot(index="Anterior", columns="Seguinte", values="Ocorrências").fillna(0)
    nomes = sorted(set(matriz.index) | set(matriz.columns))
    matriz = matriz.reindex(index=nomes, columns=nomes, fill_value=0)
    corr = matriz.T.corr()
    if len(nomes) < 2 or not np.isfinite(corr.to_numpy()[np.triu_indices(len(nomes), 1)]).any():
        st.info("Os perfis precisam de variação para calcular correlações entre resíduos diferentes.")
        st.stop()
    fig, ax = nova_figura("Correlação dos perfis de vizinhança")
    img = ax.imshow(corr, vmin=-1, vmax=1, cmap="BrBG")
    curtos = [n.split(" (")[0] for n in nomes]
    ax.set_xticks(range(len(nomes)), curtos, rotation=90, fontsize=7)
    ax.set_yticks(range(len(nomes)), curtos, fontsize=7)
    fig.colorbar(img, ax=ax).ax.tick_params(labelcolor="white")
    st.caption(
        "Pearson entre os perfis de sucessores observados. Células vazias indicam perfis sem variância."
    )
    tabela = corr.rename_axis("Aminoácido").reset_index()
    resultado(tabela, {**meta, "método": "Pearson entre perfis de sucessores"}, "perfis", fig)
