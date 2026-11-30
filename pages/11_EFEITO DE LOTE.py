import numpy as np
import pandas as pd
import streamlit as st
from matplotlib.figure import Figure

from interface import (
    ajuda,
    banner_cientifico,
    configurar_pagina,
    cores_tema,
    dados,
    derivar,
    estilizar_eixo,
    estilizar_legenda,
    metadados,
    nova_grade_figuras,
    render_kpis,
    resultado,
)
from omica import avaliar_efeito_lote, corrigir_efeito_lote


configurar_pagina(
    "Diagnóstico & Correção de Efeito de Lote",
    subtitulo="Baseado em BatchServer (2021), Nat. Commun. (2025) e Gonidaki et al. (2026)",
    eixo_tag="EIXO 2 · BIOINFORMÁTICA ÔMICA",
)
estudo, nome, df = dados("Batch_Effect")
medidas = [m for m in estudo["meta"]["medidas"] if m in df.columns]

if len(medidas) < 2 or len(df) < 4:
    st.info("Este módulo exige pelo menos 4 amostras e 2 variáveis numéricas (proteínas/genes).")
    st.stop()

colunas_cat = [c for c in df.columns if c not in medidas and df[c].nunique(dropna=True) >= 2]
if not colunas_cat:
    st.info(
        "A base precisa de uma coluna identificando os lotes técnicos (ex.: `Batch_MS`). Carregue a **Coorte Proteômica CKD** na página 1 ou mapeie uma coluna de lote."
    )
    st.stop()

lote_padrao = estudo["meta"].get("lote")
grupo_padrao = estudo["meta"].get("grupo")

with st.container(border=True):
    c1, c2, c3 = st.columns([1.2, 1.3, 1.4])
    col_lote = c1.selectbox(
        "Coluna de Lote Técnico (Batch)",
        colunas_cat,
        index=colunas_cat.index(lote_padrao) if lote_padrao in colunas_cat else 0,
    )
    op_cov = [None, *[c for c in colunas_cat if c != col_lote]]
    col_grupo = c2.selectbox(
        "Covariável Biológica a Proteger",
        op_cov,
        index=op_cov.index(grupo_padrao) if grupo_padrao in op_cov else 0,
        format_func=lambda v: v or "Nenhuma covariável biológica",
    )
    metodo_corr = c3.selectbox(
        "Algoritmo de Correção em Nível de Proteína",
        [
            "ComBat (+Covariável Biológica)",
            "ComBat Sem Covariável",
            "Centragem por Mediana do Lote",
            "Ratio por Lote",
        ],
    )

try:
    diag_antes = avaliar_efeito_lote(df, medidas, col_lote, col_grupo)
    df_corr = corrigir_efeito_lote(df, medidas, col_lote, col_grupo, metodo=metodo_corr)
    diag_depois = avaliar_efeito_lote(df_corr, medidas, col_lote, col_grupo)
except ValueError as erro:
    st.warning(str(erro))
    st.stop()

p_desb = diag_antes["p_desbalanceamento"]
render_kpis(
    [
        {
            "titulo": "Variância por Lote (PVCA)",
            "valor": f"{diag_antes['pvca_lote_pct']:.1f}% → {diag_depois['pvca_lote_pct']:.1f}%",
            "badge": "Removido" if diag_depois["pvca_lote_pct"] < 5.0 else "Reduzido",
            "sub": f"Coluna: {col_lote}",
            "cor": "emerald",
        },
        {
            "titulo": "Sinal Biológico (PVCA)",
            "valor": f"{diag_antes['pvca_bio_pct']:.1f}% → {diag_depois['pvca_bio_pct']:.1f}%" if col_grupo else "N/A",
            "badge": "Protegido" if diag_depois["pvca_bio_pct"] >= diag_antes["pvca_bio_pct"] * 0.85 else "Atenuado!",
            "sub": f"Grupo: {col_grupo or 'Não informado'}",
            "cor": "emerald" if diag_depois["pvca_bio_pct"] >= diag_antes["pvca_bio_pct"] * 0.85 else "coral",
        },
        {
            "titulo": "Equilíbrio Lote × Grupo",
            "valor": f"p = {p_desb:.3g}" if p_desb is not None else "—",
            "badge": "Desbalanceado" if diag_antes["desbalanceado"] else "Balanceado",
            "sub": "Teste χ² de contingência",
            "cor": "amber" if diag_antes["desbalanceado"] else "cyan",
        },
        {
            "titulo": "Dispersão entre Lotes",
            "valor": f"{diag_antes['indice_lote']:.2f} → {diag_depois['indice_lote']:.2f}",
            "badge": "Ideal ≈ 0",
            "sub": "Distância relativa centróides",
            "cor": "violet",
        },
    ]
)

if metodo_corr == "ComBat Sem Covariável" and diag_antes["desbalanceado"] and col_grupo:
    banner_cientifico(
        f"Alerta Crítico (Gonidaki et al., 2026): Há desbalanceamento entre '{col_lote}' e '{col_grupo}'. O ComBat sem covariável pode remover >90% dos biomarcadores reais! Mude para 'ComBat (+Covariável Biológica)'.",
        alerta=True,
    )
elif metodo_corr == "ComBat (+Covariável Biológica)" and col_grupo:
    banner_cientifico(
        f"Proteção de Sinal Biológico Ativa: A condição '{col_grupo}' foi incorporada à matriz de desenho do ComBat Empirical Bayes, preservando diferenças biológicas reais."
    )

if st.button("Salvar matriz corrigida de lote no pipeline", type="primary", width="stretch"):
    rotulo_curto = "ComBat(+Grupo)" if "Covariável" in metodo_corr and "Sem" not in metodo_corr else metodo_corr.split()[0]
    derivar(
        estudo,
        nome,
        df_corr,
        rotulo_curto,
        {"módulo": "Correção de Lote", "método": metodo_corr, "lote": col_lote, "covariável": col_grupo},
    )
    st.rerun()

# Gráficos PCA Antes vs Depois
ct = cores_tema()
fig, (ax1, ax2) = nova_grade_figuras(1, 2, figsize=(11.8, 4.8))

lotes_unicos = list(df[col_lote].dropna().astype(str).unique())
grupos_unicos = list(df[col_grupo].dropna().astype(str).unique()) if col_grupo else [None]
marcadores = ("o", "^", "s", "D", "P", "X")

pc_ant, var_ant = diag_antes["pca_df"], diag_antes["var_explicada"]
pc_dep, var_dep = diag_depois["pca_df"], diag_depois["var_explicada"]

# Subamostragem exclusivamente visual para manter fluidez em matrizes de 100k+ linhas (cálculo SVD/ComBat usa 100% dos dados)
if len(df) > 3_500:
    pos_vis = np.linspace(0, len(df) - 1, 3_500, dtype=int)
    df_vis = df.iloc[pos_vis]
    pc_ant_vis = pc_ant.iloc[pos_vis]
    pc_dep_vis = pc_dep.iloc[pos_vis]
else:
    df_vis, pc_ant_vis, pc_dep_vis = df, pc_ant, pc_dep

for i_b, b_val in enumerate(lotes_unicos):
    cor = ct["paleta"][i_b % len(ct["paleta"])]
    mask_b = df_vis[col_lote].astype(str) == b_val
    ax1.scatter(pc_ant_vis.loc[mask_b, "PC1"], pc_ant_vis.loc[mask_b, "PC2"], color=cor, s=30, alpha=0.82, label=b_val)

estilizar_eixo(ax1, f"PCA Antes — Segregado por {col_lote}", f"PC1 ({var_ant[0]:.1f}% var.)", f"PC2 ({var_ant[1]:.1f}% var.)", ct)
estilizar_legenda(ax1, fontsize=8, loc="upper right")

for i_g, g_val in enumerate(grupos_unicos):
    mk = marcadores[i_g % len(marcadores)]
    for i_b, b_val in enumerate(lotes_unicos):
        cor = ct["paleta"][i_b % len(ct["paleta"])]
        mask = (df_vis[col_lote].astype(str) == b_val) & (
            (df_vis[col_grupo].astype(str) == g_val) if g_val is not None else True
        )
        lbl = f"{g_val} ({mk})" if (g_val is not None and i_b == 0) else (b_val if g_val is None else None)
        ax2.scatter(
            pc_dep_vis.loc[mask, "PC1"],
            pc_dep_vis.loc[mask, "PC2"],
            color=cor,
            marker=mk,
            s=34,
            alpha=0.85,
            edgecolors=ct["contraste"] if i_g % 2 == 1 else "none",
            linewidths=0.6,
            label=lbl,
        )

estilizar_eixo(ax2, f"PCA Após {metodo_corr}", f"PC1 ({var_dep[0]:.1f}% var.)", f"PC2 ({var_dep[1]:.1f}% var.)", ct)
estilizar_legenda(ax2, fontsize=8, loc="upper right")

tab_pca = pd.concat(
    [
        df[[c for c in (estudo["meta"].get("identificador"), col_grupo, col_lote) if c and c in df]].reset_index(drop=True),
        pc_ant[["PC1", "PC2"]].rename(columns={"PC1": "PC1_Antes", "PC2": "PC2_Antes"}).reset_index(drop=True),
        pc_dep[["PC1", "PC2"]].rename(columns={"PC1": "PC1_Corrigido", "PC2": "PC2_Corrigido"}).reset_index(drop=True),
    ],
    axis=1,
)

ajuda(
    "O ComBat Empirical Bayes (Johnson et al., 2007) estima parâmetros aditivos (γ) e multiplicativos (δ) de cada lote combinando informação entre todas as proteínas. Conforme demonstrado em Nature Communications (2025) e Gonidaki et al. (2026), corrigir no nível de proteína preservando a covariável clínica evita perda de sinal biológico."
)
resultado(
    tab_pca.round(4),
    metadados(estudo, nome, método=metodo_corr, lote=col_lote, covariável=col_grupo),
    "batch_effect_pca",
    fig,
)
