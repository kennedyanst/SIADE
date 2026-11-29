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
from omica import diagnosticar_ausentes, imputar_omica, normalizar_omica


configurar_pagina(
    "QC, Ausentes & Normalização Ômica",
    subtitulo="Pré-processamento quantitativo baseado em Välikangas et al. (2018), Wang et al. (2025) e Gonidaki et al. (2026)",
    eixo_tag="EIXO 2 · BIOINFORMÁTICA ÔMICA",
)
estudo, nome, df = dados("QC_Omica")
medidas = [m for m in estudo["meta"]["medidas"] if m in df.columns]

if len(medidas) < 2:
    st.info(
        "Este módulo analisa matrizes multivariadas (ex.: proteínas, peptídeos ou metabólitos). Carregue a **Coorte Proteômica CKD** na página 1 ou uma planilha com ao menos 2 variáveis numéricas."
    )
    st.stop()

diag_antes = diagnosticar_ausentes(df, medidas)

with st.container(border=True):
    c1, c2, c3, c4 = st.columns([1.1, 1.3, 1.3, 0.9])
    max_na = c1.slider("Máx. ausentes por variável (%)", 5, 100, 40, step=5)
    aplicar_log2 = c2.checkbox(
        "Transformar em Log₂ antes de normalizar",
        value=not diag_antes["escala_log2"],
        help="Desmarcado automaticamente quando as intensidades já estão em escala Log₂ (~10 a 35).",
    )
    metodo_norm = c2.selectbox(
        "Método de Normalização",
        [
            "VSN (Estabilização de Variância)",
            "Mediana Global",
            "Quantil",
            "Loess Local (M-A)",
            "Nenhuma",
        ],
    )
    metodo_imp = c3.selectbox(
        "Imputação de Valores Ausentes",
        [
            "KNN",
            "Gaussiana (MinProb / Perseus)",
            "1/2 LOD",
            "Mediana",
            "Nenhuma (manter NA)",
        ],
    )
    k_viz = c4.number_input("Vizinhos k (KNN)", 2, 20, 5, disabled=(metodo_imp != "KNN"))

# Pré-cálculo da prévia transformada
try:
    if metodo_imp == "Nenhuma (manter NA)":
        pct_na_col = df[medidas].isna().mean() * 100.0
        medidas_ret = [m for m in medidas if pct_na_col[m] <= max_na and df[m].notna().any()]
        if len(medidas_ret) < 2:
            raise ValueError("Menos de 2 variáveis atendem ao filtro de completude selecionado.")
        cols_meta = [c for c in df.columns if c not in medidas]
        df_imp = pd.concat([df[cols_meta], df[medidas_ret]], axis=1)
        res_imp = {"variaveis_retidas": len(medidas_ret), "variaveis_removidas": len(medidas) - len(medidas_ret), "valores_imputados": 0}
    else:
        df_imp, medidas_ret, res_imp = imputar_omica(
            df, medidas, metodo=metodo_imp, k=int(k_viz), max_ausentes_pct=float(max_na)
        )
    df_proc = normalizar_omica(df_imp, medidas_ret, metodo=metodo_norm, aplicar_log2=aplicar_log2)
    diag_depois = diagnosticar_ausentes(df_proc, medidas_ret)
except ValueError as erro:
    st.warning(str(erro))
    st.stop()

reducao_cv = diag_depois["cv_mediano"] - diag_antes["cv_mediano"]
render_kpis(
    [
        {
            "titulo": "Variáveis Retidas pós-QC",
            "valor": f"{len(medidas_ret)} / {len(medidas)}",
            "badge": f"-{res_imp['variaveis_removidas']} filtradas",
            "sub": f"Critério ≤ {max_na}% ausentes",
            "cor": "emerald",
        },
        {
            "titulo": "Padrão de Ausência Detectado",
            "valor": f"{diag_antes['pct_ausentes']:.1f}% → {diag_depois['pct_ausentes']:.1f}%",
            "badge": "MNAR / LOD" if "MNAR" in diag_antes["padrao"] else "MAR / Completo",
            "sub": f"r(Int, NA) = {diag_antes['corr_intensidade_na']:+.2f}",
            "cor": "cyan" if diag_antes["pct_ausentes"] == 0 else "amber",
        },
        {
            "titulo": "CV Técnico Mediano",
            "valor": f"{diag_antes['cv_mediano']:.1f}% → {diag_depois['cv_mediano']:.1f}%",
            "badge": f"{reducao_cv:+.1f} p.p.",
            "sub": metodo_norm.split()[0],
            "cor": "emerald" if reducao_cv <= 0 else "violet",
        },
        {
            "titulo": "Células Imputadas",
            "valor": f"{res_imp['valores_imputados']:,}",
            "badge": metodo_imp.split()[0],
            "sub": "Pronto p/ salvar versão",
            "cor": "violet",
        },
    ]
)

if "MNAR" in diag_antes["padrao"]:
    banner_cientifico(
        "Correlação negativa significativa entre intensidade média e taxa de ausência: indício de censura abaixo do limite de detecção (MNAR). Métodos como 'Gaussiana (MinProb)', '1/2 LOD' ou 'KNN' pós-normalização são recomendados."
    )

if st.button("Salvar matriz pré-processada como nova versão no pipeline", type="primary", width="stretch"):
    rotulo_v = f"{'Log2+' if aplicar_log2 else ''}{metodo_norm.split()[0]}+{metodo_imp.split()[0]}"
    derivar(
        estudo,
        nome,
        df_proc,
        rotulo_v,
        {
            "módulo": "QC Ômico",
            "normalização": metodo_norm,
            "log2": aplicar_log2,
            "imputação": metodo_imp,
            "max_ausentes_pct": max_na,
            "variáveis_retidas": len(medidas_ret),
        },
    )
    estudo["meta"]["medidas"] = medidas_ret
    st.rerun()

ct = cores_tema()
n_amostras_plot = min(16, len(df))
X_ant = df[medidas_ret].iloc[:n_amostras_plot].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
X_dep = df_proc[medidas_ret].iloc[:n_amostras_plot].to_numpy(dtype=float)

fig, (ax1, ax2, ax3) = nova_grade_figuras(1, 3, figsize=(12.0, 4.6))

dados_b1 = [X_ant[i][np.isfinite(X_ant[i])] for i in range(n_amostras_plot)]
dados_b2 = [X_dep[i][np.isfinite(X_dep[i])] for i in range(n_amostras_plot)]

bp1 = ax1.boxplot(dados_b1, patch_artist=True, widths=0.55, showfliers=False)
for p in bp1["boxes"]:
    p.set_facecolor(ct["coral"])
    p.set_alpha(0.45)
    p.set_edgecolor(ct["coral"])
for m_l in bp1["medians"]:
    m_l.set_color(ct["contraste"])
for w_l in bp1["whiskers"] + bp1["caps"]:
    w_l.set_color(ct["tick"])
estilizar_eixo(ax1, f"Antes (1..{n_amostras_plot} amostras)", "Amostras", "Intensidade", ct)

bp2 = ax2.boxplot(dados_b2, patch_artist=True, widths=0.55, showfliers=False)
for p in bp2["boxes"]:
    p.set_facecolor(ct["esmeralda"])
    p.set_alpha(0.45)
    p.set_edgecolor(ct["esmeralda"])
for m_l in bp2["medians"]:
    m_l.set_color(ct["contraste"])
for w_l in bp2["whiskers"] + bp2["caps"]:
    w_l.set_color(ct["tick"])
ax2.axhline(float(np.nanmedian(X_dep)), color=ct["ciano"], linestyle="--", linewidth=1.1)
estilizar_eixo(ax2, f"Após {metodo_norm.split()[0]}", "Amostras", "", ct)

mat_orig = df[medidas_ret].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
mat_final = df_proc[medidas_ret].to_numpy(dtype=float)
mask_imp = np.isnan(mat_orig) & np.isfinite(mat_final)
obs_vals = mat_final[~mask_imp & np.isfinite(mat_final)]
imp_vals = mat_final[mask_imp]

if obs_vals.size:
    ax3.hist(obs_vals, bins=25, color=ct["ciano"], alpha=0.40, edgecolor=ct["ciano"], label=f"Observados ({obs_vals.size:,})")
if imp_vals.size:
    ax3.hist(imp_vals, bins=18, color=ct["ambar"], alpha=0.75, label=f"Imputados ({imp_vals.size:,})")
estilizar_eixo(ax3, "Valores Observados vs. Imputados", "Intensidade pós-processamento", "", ct)
estilizar_legenda(ax3, fontsize=7.5)

ajuda(
    "Välikangas et al. (2018) demonstram que a normalização VSN e regressões locais reduzem eficazmente a variação técnica em proteômica label-free. Gonidaki et al. (2026) e Wang et al. (2025) avaliam KNN, 1/2 LOD e Gaussiana deslocada (MinProb) conforme a proporção de valores ausentes por limite de detecção (MNAR)."
)
resultado(
    diag_antes["tabela_proteinas"].round(3),
    metadados(estudo, nome, normalização=metodo_norm, imputação=metodo_imp, max_ausentes=max_na),
    "qc_omico",
    fig,
)
