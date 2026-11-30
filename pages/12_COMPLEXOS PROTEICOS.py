import networkx as nx
import streamlit as st

from complexos import (
    anotar_complexos_e_novidade,
    construir_rede_coabundancia,
    detectar_comunidades,
    exportar_fasta_cluster,
    gerar_html_rede_interativa,
    ler_ppi_arquivo,
    pares_ppi_padrao,
    ppi_referencia_humana,
)
from fasta import registros_fasta
from interface import (
    ajuda,
    banner_cientifico,
    configurar_pagina,
    cores_tema,
    dados,
    metadados,
    nova_figura,
    render_kpis,
    resultado,
    tema_claro_ativo,
)


configurar_pagina(
    "Redes de Co-Abundância & Complexos Proteicos",
    subtitulo="Descoberta de novos complexos multiproteicos via Bicor, Louvain/MCL, Overlay STRING/BioGRID e Novelty Score",
    eixo_tag="EIXO 2 · BIOINFORMÁTICA ÔMICA",
)
estudo, nome, df = dados("Complexos_Proteicos")
medidas = [m for m in estudo["meta"]["medidas"] if m in df.columns]
grupo_col = estudo["meta"].get("grupo")

if len(medidas) < 3 or len(df) < 4:
    st.info(
        "Este módulo requer ao menos 4 amostras e 3 variáveis numéricas (proteínas). Na página **1. Base**, clique em **Carregar Coorte Neutrófilos & Complexos Proteicos (+FASTA)** ou envie sua matriz proteômica."
    )
    st.stop()

# Barra horizontal de parâmetros da Rede e Clusterização
with st.container(border=True):
    c1, c2, c3, c4 = st.columns([1.35, 1.55, 1.15, 1.0])
    metodo_corr = c1.selectbox(
        "Métrica de Correlação",
        ["Biweight Midcorrelation (Bicor)", "Spearman", "Pearson"],
    )
    opcoes_escopo = ["Resíduos intra-grupo (Remove efeito médio de condição)", "Global (Todas as amostras)"]
    if grupo_col and df[grupo_col].nunique(dropna=True) >= 1:
        opcoes_escopo.insert(1, "Apenas na condição selecionada")
    escopo = c2.selectbox("Escopo biológico da co-abundância", opcoes_escopo)
    metodo_clust = c3.selectbox("Detecção de Complexos", ["Louvain", "MCL (Markov Cluster)"])
    fdr_max = c4.selectbox("FDR máximo (BH)", [0.01, 0.05, 0.10], index=1)

    s1, s2, s3 = st.columns([1.4, 1.2, 1.2])
    r_min = s1.slider("Correlação mínima |r|", 0.40, 0.95, 0.65, step=0.05)
    condicao_alvo = None
    if escopo == "Apenas na condição selecionada" and grupo_col:
        condicao_alvo = s2.selectbox("Condição celular avaliada", list(df[grupo_col].dropna().unique()))
    else:
        tam_min = s2.number_input("Subunidades mínimas por complexo", 2, 15, 3)
    if escopo == "Apenas na condição selecionada":
        tam_min = 3

    if metodo_clust == "Louvain":
        param_clust = s3.slider("Resolução Louvain (γ)", 0.5, 2.5, 1.1, step=0.1)
        infl_mcl = 2.0
    else:
        infl_mcl = s3.slider("Inflação MCL (r)", 1.4, 4.0, 2.0, step=0.2)
        param_clust = 1.1

# Base de referência PPI (STRING / BioGRID) e FASTA opcional
with st.expander("🔗 Base de Interações Físicas Conhecidas (STRING / BioGRID) & FASTA de Referência", expanded=False):
    p1, p2, p3 = st.columns([1.4, 1.4, 1.0])
    arq_ppi = p1.file_uploader(
        "Enviar tabela PPI (.tsv / .csv: Protein_A, Protein_B, Score)",
        type=["tsv", "csv", "txt"],
        key="up_ppi_custom",
    )
    score_ppi = p2.slider("Score mínimo de confiança PPI", 0.15, 0.95, 0.40, step=0.05)
    arq_fasta_local = p2.file_uploader(
        "Anexar/atualizar FASTA de referência (.fasta)",
        type=["fasta", "fa", "fna"],
        key="up_fasta_complexos",
    )
    if arq_fasta_local is not None:
        try:
            st.session_state["fasta_referencia"] = registros_fasta(arq_fasta_local.getvalue())
            st.session_state["fasta_ref_nome"] = arq_fasta_local.name
            st.success(f"FASTA `{arq_fasta_local.name}` carregado ({len(st.session_state['fasta_referencia'])} sequências).")
        except ValueError as e_f:
            st.warning(str(e_f))
    with p3:
        st.caption("Modelo PPI humano integrado (Neutrófilos, Inflamassoma, Proteassoma e CKD):")
        st.download_button(
            "Baixar modelo PPI (.tsv)",
            ppi_referencia_humana().to_csv(sep="\t", index=False).encode("utf-8"),
            "string_biogrid_referencia.tsv",
            "text/tab-separated-values",
            on_click="ignore",
        )

try:
    pares_ppi = (
        ler_ppi_arquivo(arq_ppi.getvalue(), score_min=score_ppi)
        if arq_ppi is not None
        else pares_ppi_padrao(score_min=score_ppi)
    )
    G, df_arestas_raw, info_rede = construir_rede_coabundancia(
        df,
        medidas,
        metodo_corr=metodo_corr,
        escopo=escopo,
        col_grupo=grupo_col,
        condicao_alvo=condicao_alvo,
        r_minimo=float(r_min),
        fdr_maximo=float(fdr_max),
    )
except ValueError as erro:
    st.warning(str(erro))
    st.stop()

if info_rede["aviso_poucas_amostras"]:
    banner_cientifico(
        f"Atenção: apenas {info_rede['n_amostras_usadas']} amostras na seleção; correlações em amostras muito pequenas (n < 8) exigem cautela.",
        alerta=True,
    )

if G.number_of_edges() == 0:
    st.info("Nenhum par de proteínas atingiu os limiares atuais de |r| e FDR. Reduza ligeiramente o controle de |r| mínimo acima.")
    st.stop()

comunidades = detectar_comunidades(
    G,
    metodo=metodo_clust,
    resolucao=float(param_clust),
    inflacao_mcl=float(infl_mcl),
    tamanho_minimo=int(tam_min),
)
df_clusters, df_arestas = anotar_complexos_e_novidade(G, comunidades, pares_ppi)

n_conhecidas_tot = int((df_arestas["Status PPI"].str.startswith("Conhecida")).sum()) if not df_arestas.empty else 0
n_novas_tot = len(df_arestas) - n_conhecidas_tot
melhor_score = f"{df_clusters['Novelty Score'].iat[0]:.1f}" if not df_clusters.empty else "0.0"
melhor_cid = df_clusters["Cluster"].iat[0] if not df_clusters.empty else "—"

render_kpis(
    [
        {
            "titulo": "Rede de Co-Abundância",
            "valor": f"{G.number_of_nodes()} nós · {G.number_of_edges()} elos",
            "badge": f"FDR ≤ {fdr_max:g}",
            "sub": f"|r| ≥ {r_min:.2f} ({metodo_corr.split()[0]})",
            "cor": "cyan",
        },
        {
            "titulo": "Complexos Detectados",
            "valor": f"{len(df_clusters)}",
            "badge": metodo_clust.split()[0],
            "sub": f"Mínimo {tam_min} subunidades",
            "cor": "emerald",
        },
        {
            "titulo": "Overlay STRING / BioGRID",
            "valor": f"{n_novas_tot} novas",
            "badge": f"{n_conhecidas_tot} conhecidas",
            "sub": "Tracejadas vs. Sólidas",
            "cor": "violet",
        },
        {
            "titulo": "Maior Novelty Score",
            "valor": melhor_score,
            "badge": f"Top: {melhor_cid}",
            "sub": "Coesão × Ineditismo PPI",
            "cor": "amber",
        },
    ]
)

aba_rede, aba_clusters, aba_pares = st.tabs(
    [
        "❖ Mapa Interativo da Rede (Sólidas = Conhecidas · Tracejadas = Candidatas)",
        "≡ Candidatos a Novos Complexos & Exportação FASTA",
        "⇄ Pares Co-Abundantes & Overlay PPI",
    ]
)

with aba_rede:
    html_rede = gerar_html_rede_interativa(G, comunidades, tema_claro=tema_claro_ativo(), altura_px=520)
    st.iframe(html_rede, height=535)

    # Figura estática complementar para exportação em 300 DPI (Artigo / Dissertação)
    ct = cores_tema()
    fig_net, ax_net = nova_figura("Rede de Co-Abundância e Complexos Candidatos", figsize=(9.6, 5.2))
    ax_net.axis("off")
    nos_sub = sorted(G.nodes(), key=lambda n: G.degree(n), reverse=True)[:90]
    H_sub = G.subgraph(nos_sub)
    pos_s = nx.spring_layout(H_sub, weight="peso_abs", seed=42)

    mapa_cor_no = {}
    for idx_c, memb in enumerate(comunidades):
        for m_p in memb:
            mapa_cor_no[m_p] = ct["paleta"][idx_c % len(ct["paleta"])]

    arestas_conh = [(u, v) for u, v, d in H_sub.edges(data=True) if d.get("conhecida")]
    arestas_nov = [(u, v) for u, v, d in H_sub.edges(data=True) if not d.get("conhecida")]

    if arestas_conh:
        nx.draw_networkx_edges(H_sub, pos_s, edgelist=arestas_conh, ax=ax_net, style="solid", width=1.6, edge_color=ct["neutro"], alpha=0.75)
    if arestas_nov:
        nx.draw_networkx_edges(H_sub, pos_s, edgelist=arestas_nov, ax=ax_net, style="dashed", width=1.8, edge_color=ct["ciano"], alpha=0.90)
    nx.draw_networkx_nodes(
        H_sub,
        pos_s,
        ax=ax_net,
        node_size=[min(550, 180 + H_sub.degree(n) * 35) for n in H_sub.nodes()],
        node_color=[mapa_cor_no.get(n, ct["neutro"]) for n in H_sub.nodes()],
        edgecolors=ct["contraste"],
        linewidths=0.9,
    )
    nx.draw_networkx_labels(H_sub, pos_s, ax=ax_net, font_size=7.5, font_color=ct["texto"], font_weight="bold")

with aba_clusters:
    if df_clusters.empty:
        st.info("Nenhuma comunidade atingiu o número mínimo de subunidades configurado.")
    else:
        resultado(
            df_clusters,
            metadados(
                estudo,
                nome,
                correlação=metodo_corr,
                escopo=escopo,
                clusterização=metodo_clust,
                r_min=r_min,
                fdr=fdr_max,
            ),
            "complexos_candidatos",
            fig_net,
        )

        st.subheader("Exportar Sequências FASTA de um Complexo Candidato (ex.: p/ AlphaFold-Multimer)")
        escolha_c = st.selectbox(
            "Selecione o Cluster para inspecionar e exportar",
            df_clusters["Cluster"].tolist(),
            format_func=lambda cid: (
                f"{cid} — {df_clusters.loc[df_clusters['Cluster']==cid, 'Compartimento Funcional'].iat[0]} "
                f"| {df_clusters.loc[df_clusters['Cluster']==cid, 'Classificação'].iat[0]} "
                f"(Score: {df_clusters.loc[df_clusters['Cluster']==cid, 'Novelty Score'].iat[0]})"
            ),
        )
        linha_c = df_clusters.loc[df_clusters["Cluster"] == escolha_c].iloc[0]
        membros_c = [p.strip() for p in linha_c["Proteínas Constituintes"].split(",")]
        st.caption(
            f"**Compartimento Predominante:** {linha_c['Compartimento Funcional']} · "
            f"**Subunidades ({len(membros_c)}):** {', '.join(membros_c)}"
        )

        regs_ref = st.session_state.get("fasta_referencia")
        if regs_ref:
            fasta_txt = exportar_fasta_cluster(membros_c, regs_ref)
            if fasta_txt.strip():
                st.download_button(
                    f"Baixar FASTA do Complexo {escolha_c} ({fasta_txt.count('>')} sequências)",
                    fasta_txt.encode("utf-8"),
                    f"complexo_{escolha_c}.fasta",
                    "text/plain",
                    type="primary",
                    on_click="ignore",
                )
            else:
                st.info("Nenhuma das proteínas deste cluster foi localizada nos cabeçalhos do FASTA de referência anexado.")
        else:
            st.caption("Anexe um arquivo `.fasta` de referência no painel superior (ou carregue a Coorte Neutrófilos na página 1) para habilitar o download das sequências deste cluster.")

with aba_pares:
    resultado(
        df_arestas,
        metadados(estudo, nome, correlação=metodo_corr, pares=len(df_arestas)),
        "arestas_coabundancia",
    )

ajuda(
    "A Biweight Midcorrelation (Bicor) reduz a sensibilidade a outliers de espectrometria. Calcular a rede sobre os resíduos intra-grupo evita falsas correlações induzidas apenas pela diferença média entre condições. Arestas tracejadas destacam associações experimentais fortes ausentes na base PPI de referência (candidatas a novas interações ou subunidades recrutadas)."
)
