from hashlib import sha256
import networkx as nx
import numpy as np
import streamlit as st

from fasta import (
    FASTA_MB,
    MAX_REGISTROS,
    composicao,
    conteudo_gc,
    digestao_triptica,
    encontrar_maior_orf,
    exemplo_fasta_apoe,
    propriedades_proteina,
    registros_fasta,
)
from interface import (
    ajuda,
    aviso_dados,
    configurar_pagina,
    cores_tema,
    nova_figura,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Sequências FASTA, ORFs & Digestão Peptídica",
    subtitulo="Análise de nucleotídeos, busca de ORFs (AUG → STOP), vizinhança de resíduos e digestão tríptica p/ MS",
    eixo_tag="EIXO 2 · BIOINFORMÁTICA ÔMICA",
)

c_up, c_demo = st.columns([1.5, 1.0], gap="medium")
with c_up.container(border=True):
    st.caption(f"Suporte até {FASTA_MB} MiB e {MAX_REGISTROS:,} registros por arquivo FASTA / multi-FASTA.")
    arquivo = st.file_uploader(
        "Arquivo de nucleotídeos FASTA",
        type=["fasta", "fna", "fa"],
        max_upload_size=FASTA_MB,
    )
with c_demo.container(border=True):
    st.caption("Exemplo didático integrado (CDS humana do gene APOE):")
    if st.button("Carregar exemplo FASTA (Gene APOE — Homo sapiens)", width="stretch", type="primary"):
        st.session_state["fasta_demo_bytes"] = exemplo_fasta_apoe()
        st.session_state["fasta_demo_nome"] = "apoe_cds_homo_sapiens.fasta"

bruto = None
nome_arq = ""
if arquivo is not None:
    bruto = arquivo.getvalue()
    nome_arq = arquivo.name
elif "fasta_demo_bytes" in st.session_state:
    bruto = st.session_state["fasta_demo_bytes"]
    nome_arq = st.session_state["fasta_demo_nome"]

if bruto is None:
    aviso_dados()
    st.info("Envie um arquivo FASTA acima ou clique em **Carregar exemplo FASTA (Gene APOE)**.")
    st.stop()

try:
    chave = sha256(bruto).hexdigest()
    cache = st.session_state.get("leitura_fasta")
    if cache is None or cache["chave"] != chave:
        cache = {"chave": chave, "registros": registros_fasta(bruto)}
        st.session_state["leitura_fasta"] = cache
    registros = cache["registros"]
except (UnicodeError, ValueError) as erro:
    st.warning(str(erro))
    st.stop()

with st.container(border=True):
    c1, c2, c3 = st.columns([1.8, 1.3, 1.0])
    i = c1.selectbox(
        "Registro FASTA",
        range(len(registros)),
        format_func=lambda j: f"{j+1} · {registros[j][0][:75]} ({len(registros[j][1])} nt)",
    )
    quadro = c2.selectbox(
        "Quadro de tradução",
        ["Leitura direta — Fase +1", "Maior ORF (AUG → STOP)", "Leitura direta — Fase +2", "Leitura direta — Fase +3"],
    )
    cliv_perdidas = c3.selectbox("Tripsina (clivagens perdidas)", [0, 1, 2], index=1)

titulo, seq = registros[i]
gc = conteudo_gc(seq)
orf_info = encontrar_maior_orf(seq)

if quadro == "Maior ORF (AUG → STOP)":
    seq_analise = orf_info["seq_nt"]
    fase_ini = 1
    aa_letras = orf_info["aa_letras"]
    sub_orf = f"Fase +{orf_info['fase']} ({orf_info['inicio']}..{orf_info['fim']})"
else:
    fase_ini = int(quadro[-1])
    seq_analise = seq
    tab_tmp, _ = composicao(seq, inicio_fase=fase_ini)
    aa_letras = orf_info["aa_letras"]
    sub_orf = f"Início na base {fase_ini}"

props = propriedades_proteina(aa_letras)
peptideos_df = digestao_triptica(aa_letras, clivagens_perdidas=int(cliv_perdidas))
tab, viz = composicao(seq_analise, inicio_fase=fase_ini)

render_kpis(
    [
        {"titulo": "Tamanho & Conteúdo GC", "valor": f"{len(seq):,} nt", "badge": f"GC = {gc:.1f}%", "sub": f"Registro {i+1} de {len(registros)}", "cor": "cyan"},
        {"titulo": "Maior ORF Traduzida", "valor": f"{props['tamanho_aa']} aa", "badge": f"{props['massa_kda']:.2f} kDa", "sub": sub_orf, "cor": "emerald"},
        {"titulo": "Peptídeos Trípticos (MS)", "valor": f"{len(peptideos_df)}", "badge": "600–4000 Da", "sub": f"Até {cliv_perdidas} cliv. perdida(s)", "cor": "violet"},
        {"titulo": "Hidropatia (GRAVY)", "valor": f"{props['gravy']:+.3f}", "badge": "Hidrofílica" if props["gravy"] < 0 else "Hidrofóbica", "sub": "Escala Kyte-Doolittle", "cor": "amber"},
    ]
)

with st.expander("Visualizar sequência de nucleotídeos e exportar FASTA individual"):
    st.code(seq[:3000], wrap_lines=True)
    cab_publico = titulo if st.checkbox("Manter cabeçalho original no download") else f"registro-{i+1}"
    st.download_button(
        "Baixar registro FASTA",
        f">{cab_publico}\n{seq}\n",
        f"registro-{i+1}.fasta",
        "text/plain",
        on_click="ignore",
    )

meta = {
    "arquivo": nome_arq,
    "sha256": chave,
    "registro": i + 1,
    "cabeçalho": titulo,
    "nucleotídeos": len(seq),
    "gc_pct": round(gc, 2),
    "quadro": quadro,
}

if tab.empty:
    st.info("O registro selecionado possui menos de três bases.")
    st.stop()

modo = st.radio(
    "Resultado",
    ["Composição", "Adjacência", "Correlação dos perfis", "Digestão Tríptica (Proteômica MS)"],
    horizontal=True,
)

ct = cores_tema()

if modo == "Composição":
    totais = tab.groupby("Aminoácido")["Quantidade"].sum().sort_values()
    fig, ax = nova_figura("Composição de Aminoácidos", "Trincas observadas", "")
    ax.barh(totais.index, totais.values, color=ct["ciano"], alpha=0.85)
    resultado(tab, {**meta, "método": "Contagem por aminoácido e códon sinônimo"}, "composicao", fig)

elif modo == "Digestão Tríptica (Proteômica MS)":
    if peptideos_df.empty:
        st.info("Nenhum peptídeo tríptico encontrado na janela de massa de 600 a 4.000 Da.")
    else:
        fig_p, ax_p = nova_figura("Distribuição de Massas dos Peptídeos Trípticos [M+H]+", "Massa [M+H]+ (Da)", "Peptídeos")
        ax_p.hist(peptideos_df["Massa [M+H]+ (Da)"], bins=15, color=ct["ciano"], alpha=0.75, edgecolor=ct["borda_barra"])
        resultado(peptideos_df, {**meta, "método": "Digestão in silico com Tripsina"}, "peptideos_ms", fig_p)

elif viz.empty:
    st.info("O registro não contém pares de aminoácidos adjacentes válidos.")

elif modo == "Adjacência":
    fig, ax = nova_figura("Rede Dirigida de Vizinhanças Dipeptídicas")
    ax.axis("off")
    grafo = nx.from_pandas_edgelist(viz, "Anterior", "Seguinte", edge_attr="Ocorrências", create_using=nx.DiGraph)
    pos = nx.spring_layout(grafo, seed=42, weight="Ocorrências")
    pesos = [grafo[u][v]["Ocorrências"] for u, v in grafo.edges()]
    max_p = max(pesos) if pesos else 1
    larguras = [0.8 + 2.6 * (p / max_p) for p in pesos]
    cor_no = "#e0f2fe" if ct["claro"] else "#16324a"
    cor_fonte_no = "#0f172a" if ct["claro"] else "white"
    nx.draw_networkx(
        grafo,
        pos,
        ax=ax,
        labels={n: n.split(" (")[0] for n in grafo},
        node_size=620,
        node_color=cor_no,
        edgecolors=ct["ciano"],
        edge_color=ct["ciano"],
        width=larguras,
        alpha=0.9,
        font_color=cor_fonte_no,
        font_size=7.5,
        arrowsize=9,
    )
    resultado(viz, {**meta, "método": "Adjacência dirigida entre resíduos consecutivos"}, "adjacencia", fig)

else:
    matriz = viz.pivot(index="Anterior", columns="Seguinte", values="Ocorrências").fillna(0)
    nomes_aa = sorted(set(matriz.index) | set(matriz.columns))
    matriz = matriz.reindex(index=nomes_aa, columns=nomes_aa, fill_value=0)
    corr = matriz.T.corr()
    if len(nomes_aa) < 2 or not np.isfinite(corr.to_numpy()[np.triu_indices(len(nomes_aa), 1)]).any():
        st.info("Os perfis precisam de variação para calcular correlações entre resíduos distintos.")
        st.stop()
    fig, ax = nova_figura("Correlação dos Perfis de Sucessores (Pearson)")
    img = ax.imshow(corr, vmin=-1, vmax=1, cmap="coolwarm")
    curtos = [n.split(" (")[0] for n in nomes_aa]
    ax.set_xticks(range(len(nomes_aa)), curtos, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(nomes_aa)), curtos, fontsize=8)
    fig.colorbar(img, ax=ax).ax.tick_params(labelcolor=ct["tick"])
    tabela = corr.rename_axis("Aminoácido").reset_index()
    resultado(tabela, {**meta, "método": "Pearson entre perfis de sucessores"}, "perfis", fig)

ajuda(
    "A busca de ORF localiza a maior janela aberta iniciada por AUG e encerrada em UAA/UAG/UGA nas três fases (+1, +2, +3). A digestão tríptica cliva após Lisina (K) e Arginina (R) quando não seguidas por Prolina (P), simulando peptídeos observáveis em LC-MS/MS."
)
