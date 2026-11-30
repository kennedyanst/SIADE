import altair as alt
import numpy as np
import pandas as pd
import streamlit as st
from scipy.stats import binom

from bioinformatica import ajustar, diagnosticar_histograma_p, simular
from complexos import deconvoluir_faixa_p
from interface import (
    ajuda,
    banner_cientifico,
    configurar_pagina,
    cores_tema,
    dados,
    estilizar_eixo,
    estilizar_legenda,
    link,
    metadados,
    nova_figura,
    nova_grade_figuras,
    render_kpis,
    resultado,
)
from omica import abundancia_diferencial, envelope_permutacao_p


configurar_pagina(
    "Abundância Diferencial & Diagnóstico de p-Valores",
    subtitulo="Volcano Plot, Higher Criticism de Tukey, linha de Bonferroni (99,75%), permutação e deconvolução de lombadas",
    eixo_tag="EIXO 2 · BIOINFORMÁTICA ÔMICA",
)

estudo_sessao = st.session_state.get("estudo")
tem_matriz_omica = bool(
    estudo_sessao
    and estudo_sessao["meta"].get("grupo")
    and len(estudo_sessao["meta"].get("medidas", [])) >= 2
)

opcoes_modo = ["Simulação didática", "Base importada (coluna de p)", "Abundância Diferencial da Matriz (Volcano + FDR)"]
modo_padrao = 2 if tem_matriz_omica and len(estudo_sessao["meta"]["medidas"]) >= 5 else 0

modo = st.radio(
    "Origem da família de testes",
    opcoes_modo,
    index=modo_padrao,
    horizontal=True,
)

metodos = {
    "Benjamini–Hochberg (FDR)": "fdr_bh",
    "Benjamini–Yekutieli (FDR)": "fdr_by",
    "Holm (erro familiar)": "holm",
}

if modo == "Abundância Diferencial da Matriz (Volcano + FDR)":
    estudo, nome, df = dados("DEA_Bioinfo")
    grupo_col = estudo["meta"].get("grupo")
    medidas = [m for m in estudo["meta"]["medidas"] if m in df.columns]
    if not grupo_col or df[grupo_col].nunique(dropna=True) < 2 or len(medidas) < 2:
        st.info("Para Abundância Diferencial, carregue uma matriz com coluna de Grupo (≥ 2 categorias) e ao menos 2 variáveis numéricas.")
        st.stop()

    grupos_disp = list(df[grupo_col].dropna().unique())
    nomes_ref_basal = ("controle", "quiescente", "repouso", "basal", "quiescent_maduro", "quiescente_maduro")
    ref_sug = next((g for g in grupos_disp if str(g).lower() in nomes_ref_basal), None)
    idx_ga = next((i for i, g in enumerate(grupos_disp) if g != ref_sug), 0) if ref_sug else 0

    with st.container(border=True):
        c1, c2, c3, c4, c5 = st.columns([1.0, 1.0, 1.4, 1.2, 0.8])
        ga = c1.selectbox("Grupo A (Caso / Estímulo)", grupos_disp, index=idx_ga)
        op_gb = [g for g in grupos_disp if g != ga]
        idx_gb = op_gb.index(ref_sug) if ref_sug in op_gb else 0
        gb = c2.selectbox("Grupo B (Referência / Basal)", op_gb, index=idx_gb)
        metodo_t = c3.selectbox(
            "Estatística por proteína/gene",
            [
                "Moderado (Empirical Bayes / Limma)",
                "Welch independente",
                "Wilcoxon / Mann-Whitney (Não-paramétrico)",
                "t de Student",
            ],
        )
        metodo = c4.selectbox("Correção múltipla", list(metodos.keys()))
        alfa = c5.selectbox("Limiar FDR / α", [0.01, 0.05, 0.10], index=1)

    candidatas_bloco = [
        c for c in df.columns
        if c not in medidas and c != grupo_col and c != estudo["meta"].get("identificador") and df[c].nunique(dropna=True) >= 3
    ]
    doador_meta = estudo["meta"].get("doador")
    op_bloco = [None, *candidatas_bloco]
    c_sl0, c_sl1, c_sl2 = st.columns([1.25, 1.55, 1.25], vertical_alignment="center")
    col_bloco = c_sl0.selectbox(
        "Pareamento por Doador / Sujeito",
        op_bloco,
        index=op_bloco.index(doador_meta) if doador_meta in op_bloco else 0,
        format_func=lambda v: f"Pareado por {v}" if v else "Independente (Não pareado)",
        help="Remove a variação basal inter-doador (ex.: tubos Quiescente, Primed e Ativado do mesmo voluntário).",
    )
    fc_limiar = c_sl1.slider("Limiar biológico |Log₂ Fold-Change|", 0.0, 2.5, 0.35 if col_bloco else 0.58, step=0.05)
    usar_perm = c_sl2.checkbox(
        "Envelope de permutação (preserva correlação)",
        value=False,
        help="Embaralha rótulos de amostras mantendo as colunas intactas (Breheny et al., 2018).",
    )

    try:
        res = abundancia_diferencial(
            df, medidas, grupo_col, ga, gb, metodo_t, metodos[metodo], alfa, fc_limiar, col_bloco=col_bloco
        )
    except ValueError as erro:
        st.warning(str(erro))
        st.stop()

    k_bins = 20
    diag_p = diagnosticar_histograma_p(res["p bruto"], k_classes=k_bins)
    hc = diag_p["hc"]
    bonf = diag_p["bonferroni"]
    n_up = int((res["Regulação"] == f"Aumentada em {ga}").sum())
    n_down = int((res["Regulação"] == f"Reduzida em {ga}").sum())

    render_kpis(
        [
            {"titulo": f"Diferenciais (FDR ≤ {alfa:g})", "valor": f"{n_up + n_down}", "badge": f"{n_up} Up · {n_down} Down", "sub": f"{len(res):,} testadas", "cor": "emerald" if (n_up + n_down) > 0 else "amber"},
            {"titulo": "Higher Criticism (Tukey)", "valor": f"HC = {hc['hc_stat']:.2f}", "badge": "Sinal Coletivo!" if hc["sinal_coletivo"] else "Compatível c/ H₀", "sub": f"1ª barra: {hc['observado_bin1']} (teto 95%={hc['teto_95_bin1']})", "cor": "emerald" if hc["sinal_coletivo"] else "cyan"},
            {"titulo": "Controle Bonferroni (99,75%)", "valor": f"Teto = {bonf['teto_bonferroni']}", "badge": f"{len(bonf['lombadas'])} lombada(s)" if bonf["tem_lombada"] else "Aprovado", "sub": "Classes 2..20 fora do zero", "cor": "amber" if bonf["tem_lombada"] else "emerald"},
            {"titulo": "Proporção Nula (π₀)", "valor": f"π₀ = {diag_p['pi0']:.2f}", "badge": diag_p["perfil"].split()[0], "sub": f"~{diag_p['sinal_estimado_pct']:.0f}% com sinal", "cor": "violet"},
        ]
    )

    if (n_up + n_down) == 0 and hc["sinal_coletivo"]:
        banner_cientifico(
            f"Resgate de Baixo Poder (Crítica Maior de Tukey): Nenhuma proteína isolada venceu o FDR, mas a 1ª barra tem {hc['observado_bin1']} proteínas (acima do teto do acaso de {hc['teto_95_bin1']}). Seu experimento funcionou! Resgate os complexos co-regulados abaixo.",
            alerta=False,
        )
    else:
        banner_cientifico(diag_p["interpretacao"], alerta=bonf["tem_lombada"])

    ct = cores_tema()
    fig, (ax_v, ax_h) = nova_grade_figuras(1, 2, figsize=(11.8, 4.8))

    m_up = res["Regulação"] == f"Aumentada em {ga}"
    m_down = res["Regulação"] == f"Reduzida em {ga}"
    m_ns = ~(m_up | m_down)

    ax_v.scatter(res.loc[m_ns, "Log2 FC"], res.loc[m_ns, "-Log10(p ajustado)"], color=ct["neutro"], s=18, alpha=0.55, label="Não significativa")
    ax_v.scatter(res.loc[m_down, "Log2 FC"], res.loc[m_down, "-Log10(p ajustado)"], color=ct["coral"], s=28, alpha=0.88, label=f"Reduzida ({n_down})")
    ax_v.scatter(res.loc[m_up, "Log2 FC"], res.loc[m_up, "-Log10(p ajustado)"], color=ct["esmeralda"], s=28, alpha=0.88, label=f"Aumentada ({n_up})")
    if fc_limiar > 0:
        ax_v.axvline(fc_limiar, color=ct["tick"], linestyle="--", linewidth=1.0)
        ax_v.axvline(-fc_limiar, color=ct["tick"], linestyle="--", linewidth=1.0)
    ax_v.axhline(-np.log10(alfa), color=ct["ciano"], linestyle="--", linewidth=1.1, label=f"FDR = {alfa:g}")

    top_hits = res[res["Selecionada"]].head(6)
    for _, row in top_hits.iterrows():
        ax_v.annotate(
            str(row["Teste"]),
            xy=(row["Log2 FC"], row["-Log10(p ajustado)"]),
            xytext=(4, 4),
            textcoords="offset points",
            color=ct["texto"],
            fontsize=8,
            fontweight="bold",
        )
    estilizar_eixo(ax_v, f"Volcano Plot — {ga} vs. {gb}", f"Log₂ Fold-Change ({ga} − {gb})", "-Log₁₀ (p ajustado)", ct)
    estilizar_legenda(ax_v, fontsize=7.8)

    bordas_h = np.linspace(0, 1, k_bins + 1)
    ax_h.hist(res["p bruto"], bins=bordas_h, color=ct["ciano"], alpha=0.75, edgecolor=ct["borda_barra"])
    esp = len(res) / k_bins
    ax_h.axhline(esp, color=ct["contraste"], linestyle="--", linewidth=1.4, label="Esperado sob H₀")
    ax_h.axhline(
        bonf["teto_bonferroni"],
        color=ct["coral"],
        linestyle="-.",
        linewidth=1.6,
        label=f"Teto Bonferroni ({bonf['confianca_pct']:.2f}%)",
    )
    inf_b, sup_b = binom.interval(0.95, len(res), 1 / k_bins)
    ax_h.axhspan(inf_b, sup_b, color=ct["contraste"], alpha=0.09, label="Faixa Binomial 95%")

    if usar_perm:
        env = envelope_permutacao_p(df, medidas, grupo_col, ga, gb, k_classes=k_bins)
        if not env["viavel"]:
            st.warning(env["motivo"])
        else:
            centros_b = 0.5 * (bordas_h[:-1] + bordas_h[1:])
            ax_h.plot(centros_b, env["teto_95"], color=ct["ambar"], linewidth=1.8, linestyle=":", label="Teto Permutação 97,5%")
            ax_h.axhline(env["teto_global_corrigido"], color=ct["violeta"], linewidth=1.3, linestyle="--", label="Teto Máx. Permutação")

    estilizar_eixo(ax_h, "Diagnóstico de p-Valores (Breheny et al., 2018)", "Valor de p bruto", "Proteínas / Genes", ct)
    estilizar_legenda(ax_h, fontsize=7.5)

    # Painel de Engenharia Reversa / Deconvolução de Lombadas e Faixas Sub-limiares
    with st.expander(
        "🔍 Engenharia Reversa de Lombadas & Resgate de Complexos na Faixa de p",
        expanded=bonf["tem_lombada"],
    ):
        st.caption(
            "Investiga se um acúmulo/lombada de p-valores vem de falha paramétrica ('pino quadrado no buraco redondo') ou de complexos multiproteicos agindo em bloco nos resíduos."
        )
        if bonf["tem_lombada"]:
            b0 = bonf["lombadas"][0]
            pad_ini, pad_fim = float(b0["de"]), float(b0["ate"])
        else:
            pad_ini, pad_fim = 0.00, 0.10

        d1, d2, d3 = st.columns([1.4, 1.0, 1.0])
        faixa_p = d1.slider("Faixa de p bruto auditada", 0.0, 1.0, (pad_ini, min(1.0, max(pad_ini + 0.05, pad_fim))), step=0.01)
        r_deconv = d2.slider("Correlação residual mínima |r|", 0.45, 0.90, 0.65, step=0.05)
        dec = deconvoluir_faixa_p(df, res, grupo_col, faixa_p[0], faixa_p[1], r_minimo=r_deconv)
        with d3:
            st.metric("Proteínas na faixa", dec["n_proteinas"])
            link("Complexos Proteicos", "Abrir 9. Redes & Complexos →")

        st.info(dec["causa_provavel"])
        if not dec["clusters"].empty:
            st.dataframe(dec["clusters"], hide_index=True, width="stretch")

    with st.expander("◈ Explorar Volcano Plot Interativo (Passe o mouse para inspecionar cada proteína)", expanded=False):
        chart = (
            alt.Chart(res)
            .mark_circle(size=65, opacity=0.85)
            .encode(
                x=alt.X("Log2 FC:Q", title=f"Log2 Fold-Change ({ga} vs {gb})"),
                y=alt.Y("-Log10(p ajustado):Q", title="-Log10(p ajustado)"),
                color=alt.Color(
                    "Regulação:N",
                    scale=alt.Scale(
                        domain=[f"Aumentada em {ga}", f"Reduzida em {ga}", "Não significativa"],
                        range=[ct["esmeralda"], ct["coral"], ct["neutro"]],
                    ),
                ),
                tooltip=["Teste", "Log2 FC", "Estatística t", "p bruto", "p ajustado", "Regulação"],
            )
            .interactive()
            .properties(height=380)
        )
        st.altair_chart(chart, width="stretch")

    meta = metadados(estudo, nome, contraste=f"{ga} vs {gb}", teste=metodo_t, método=metodo, alfa=alfa, testados=len(res))
    resultado(res, meta, "abundancia_diferencial", fig)

else:
    if modo == "Simulação didática":
        with st.container(border=True):
            c1, c2, c3 = st.columns(3)
            cenario = c1.selectbox(
                "Cenário simulado",
                ["Mistura com sinais", "Baixo poder (Quase lá)", "Lombada por correlação / modelo", "Nula global", "Valores discretos"],
            )
            n = c2.slider("Número de hipóteses", 100, 10000, 1000, step=100)
            seed = c3.number_input("Semente", 0, 2**32 - 1, 42)
        tabela = simular(cenario, n, seed)
        coluna, identificador = "p bruto", "Hipótese"
        meta = {"origem": "Simulação", "cenário": cenario, "semente": seed}
    else:
        estudo, nome, tabela = dados("Bioinformática")
        c1, c2 = st.columns(2)
        coluna = c1.selectbox("Coluna de p bruto", estudo["meta"]["medidas"])
        ids = [None, *[c for c in tabela if c != coluna]]
        identificador = c2.selectbox("Identificador do teste", ids, format_func=lambda x: x or "Número da linha")
        meta = metadados(estudo, nome, coluna_p=coluna, identificador=identificador)

    a, b, c = st.columns(3)
    metodo = a.selectbox("Correção para múltiplos testes", list(metodos.keys()))
    alfa = b.selectbox("Limiar", [0.01, 0.05, 0.10], index=1)
    k = c.slider("Classes do histograma", 5, 50, 20)

    try:
        res = ajustar(tabela, coluna, alfa, metodos[metodo])
    except ValueError as erro:
        st.warning(str(erro))
        st.stop()

    res.insert(0, "Teste", tabela[identificador].to_numpy() if identificador else tabela.index.to_numpy() + 1)
    diag_p = diagnosticar_histograma_p(res["p bruto"], k_classes=k)
    hc = diag_p["hc"]
    bonf = diag_p["bonferroni"]
    n_adj = int(res["Selecionada"].sum())

    render_kpis(
        [
            {"titulo": f"Selecionadas ({metodo.split()[0]})", "valor": f"{n_adj:,}", "badge": f"α = {alfa:g}", "sub": f"de {len(res):,} testes", "cor": "emerald" if n_adj > 0 else "amber"},
            {"titulo": "Higher Criticism (Tukey)", "valor": f"HC = {hc['hc_stat']:.2f}", "badge": "Sinal Coletivo" if hc["sinal_coletivo"] else "Sem excesso", "sub": f"1ª barra: {hc['observado_bin1']} (teto {hc['teto_95_bin1']})", "cor": "emerald" if hc["sinal_coletivo"] else "cyan"},
            {"titulo": f"Bonferroni ({bonf['confianca_pct']:.2f}%)", "valor": f"Teto = {bonf['teto_bonferroni']}", "badge": f"{len(bonf['lombadas'])} lombada(s)" if bonf["tem_lombada"] else "Regular", "sub": "Classes fora da 1ª barra", "cor": "amber" if bonf["tem_lombada"] else "emerald"},
            {"titulo": "Proporção Nula (π₀)", "valor": f"{diag_p['pi0']:.2f}", "badge": diag_p["perfil"].split()[0], "sub": f"~{diag_p['sinal_estimado_pct']:.0f}% sinais estimados", "cor": "violet"},
        ]
    )
    banner_cientifico(diag_p["interpretacao"], alerta=bonf["tem_lombada"])

    ct = cores_tema()
    fig, ax = nova_figura("Distribuição dos Valores de p Brutos", "Valor de p", "Número de testes")
    ax.hist(res["p bruto"], bins=np.linspace(0, 1, k + 1), color=ct["ciano"], alpha=0.78, edgecolor=ct["borda_barra"])
    ax.axhline(len(res) / k, color=ct["contraste"], linestyle="--", label="Esperado sob a nula")
    ax.axhline(bonf["teto_bonferroni"], color=ct["coral"], linestyle="-.", linewidth=1.6, label=f"Teto Bonferroni ({bonf['confianca_pct']:.2f}%)")
    if st.checkbox("Mostrar faixa binomial pontual de 95% por classe", value=True):
        inferior, superior = binom.interval(0.95, len(res), 1 / k)
        ax.axhspan(inferior, superior, color=ct["contraste"], alpha=0.12, label="Faixa 95% por classe")
    estilizar_legenda(ax, fontsize=8.5)

    resultado(
        res,
        {**meta, "método": metodo, "alfa": alfa, "classes": k, "testes": len(res)},
        "bioinformatica",
        fig,
    )

ajuda(
    "A Crítica Maior (Higher Criticism de Tukey) detecta excesso coletivo na primeira barra mesmo quando nenhuma proteína vence o FDR isoladamente. Já a linha de Bonferroni (α/k) identifica lombadas anômalas causadas por escolha incorreta de distribuição paramétrica ou por blocos de proteínas fortemente correlacionadas."
)
st.markdown(
    "[Breheny, Stromberg & Lambert (2018) · p-Value Histograms: Inference and Diagnostics](https://doi.org/10.3390/ht7030023)"
)
