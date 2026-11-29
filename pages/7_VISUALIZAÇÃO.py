import numpy as np
import pandas as pd
import streamlit as st
from scipy import stats

from analises import finitos
from interface import (
    ajuda,
    configurar_pagina,
    cores_tema,
    dados,
    eixo,
    estilizar_legenda,
    metadados,
    nova_figura,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Visualização Exploratória",
    subtitulo="Barras agregadas por grupo, perfis multivariáveis, dispersão com regressão e séries ordenadas",
)
estudo, nome, df = dados("Visualização")
grupo = estudo["meta"].get("grupo")

with st.container(border=True):
    c1, c2, c3 = st.columns([1.3, 1.3, 1.4])
    tipo = c1.selectbox(
        "Tipo de gráfico",
        ["Barras por grupo", "Perfil entre medidas", "Dispersão", "Linha por observação"],
    )
    m = c2.selectbox("Medida principal", estudo["meta"]["medidas"])
    op_grupos = list(df[grupo].dropna().unique()) if grupo is not None else []
    selecionados = (
        c3.multiselect("Filtrar grupos (opcional, até 24)", op_grupos, max_selections=24)
        if grupo is not None
        else []
    )

if selecionados:
    df = df[df[grupo].isin(selecionados)]

meta = metadados(estudo, nome, gráfico=tipo, medida=m, filtros=selecionados)
rotulo = eixo(estudo, m)

if grupo and tipo in ("Barras por grupo", "Perfil entre medidas") and df[grupo].nunique(dropna=False) > 24:
    st.info("Selecione até 24 grupos no filtro acima para manter o gráfico legível.")
    st.stop()

if tipo == "Perfil entre medidas":
    medidas_sel = st.multiselect(
        "Medidas na ordem do perfil",
        estudo["meta"]["medidas"],
        default=estudo["meta"]["medidas"][: min(6, len(estudo["meta"]["medidas"]))],
    )
    if not medidas_sel:
        st.info("Selecione ao menos uma medida.")
        st.stop()

    ct = cores_tema()
    grupos_iter = list(df.groupby(grupo, observed=True)) if grupo is not None else [("Total", df)]
    fig, ax = nova_figura("Perfil das Médias ± Erro Padrão", "Medida", estudo["meta"]["unidades"].get(medidas_sel[0]) or "Valor médio")
    linhas = []
    xs = np.arange(len(medidas_sel))
    for i, (g, bloco) in enumerate(grupos_iter):
        cor = ct["paleta"][i % len(ct["paleta"])]
        medias = bloco[medidas_sel].mean()
        eps = bloco[medidas_sel].sem().fillna(0.0)
        ax.plot(xs, medias, color=cor, marker="o", linewidth=2.0, label=str(g))
        ax.fill_between(xs, medias - eps, medias + eps, color=cor, alpha=0.14)
        linhas.extend(
            {"Grupo": str(g), "Medida": v, "Média": float(medias[v]), "EP": float(eps[v]), "N válido": int(bloco[v].count())}
            for v in medidas_sel
        )
    ax.set_xticks(xs, medidas_sel, rotation=28, ha="right")
    estilizar_legenda(ax, fontsize=8)
    tabela = pd.DataFrame(linhas)
    meta["medidas em ordem"] = medidas_sel

elif tipo == "Barras por grupo":
    ct = cores_tema()
    estatistica = st.selectbox("Estatística agregada por grupo", ["Média", "Mediana", "Desvio Padrão", "Variância"])
    agg = {"Média": "mean", "Mediana": "median", "Desvio Padrão": "std", "Variância": "var"}[estatistica]
    grupos_gb = (
        df.groupby(grupo, observed=True, dropna=False)[m]
        if grupo is not None
        else df.groupby(lambda _: "Total")[m]
    )
    tabela = (
        grupos_gb.agg([agg, "count"])
        .rename(columns={agg: estatistica, "count": "N válido"})
        .rename_axis("Grupo")
        .reset_index()
    )
    unid = estudo["meta"]["unidades"].get(m)
    eixo_x = f"{m} ({unid}²)" if estatistica == "Variância" and unid else rotulo
    fig, ax = nova_figura(f"{estatistica} de {m} por Grupo", eixo_x, grupo or "Base")
    cores = [ct["paleta"][i % len(ct["paleta"])] for i in range(len(tabela))]
    bars = ax.barh(np.arange(len(tabela)), tabela[estatistica].fillna(0), color=cores, alpha=0.85)
    ax.set_yticks(range(len(tabela)), tabela["Grupo"].astype(str))
    for b in bars:
        w_val = b.get_width()
        ax.annotate(f" {w_val:.3g}", xy=(w_val, b.get_y() + b.get_height() / 2), va="center", color=ct["texto"], fontsize=8.5)
    meta["estatística"] = estatistica

elif tipo == "Dispersão":
    ct = cores_tema()
    outras = [c for c in estudo["meta"]["medidas"] if c != m]
    if not outras:
        st.info("A base precisa de pelo menos duas medidas numéricas para o gráfico de dispersão.")
        st.stop()
    horizontal = st.selectbox("Medida do eixo horizontal (X)", outras)
    cols_disp = [horizontal, m] + ([grupo] if grupo and grupo in df else [])
    tabela = df[cols_disp].dropna(subset=[horizontal, m])

    if len(tabela) >= 3:
        r_p, p_p = stats.pearsonr(tabela[horizontal], tabela[m])
        r_s, p_s = stats.spearmanr(tabela[horizontal], tabela[m])
        render_kpis(
            [
                {"titulo": "Correlação de Pearson (r)", "valor": f"{r_p:+.4f}", "badge": f"p = {p_p:.3g}", "sub": f"R² = {r_p**2:.3f}", "cor": "cyan"},
                {"titulo": "Correlação de Spearman (ρ)", "valor": f"{r_s:+.4f}", "badge": f"p = {p_s:.3g}", "sub": "Postos monotônicos", "cor": "emerald"},
                {"titulo": "Pares Válidos (n)", "valor": f"{len(tabela):,}", "badge": "Completo", "sub": f"{horizontal} × {m}", "cor": "violet"},
            ]
        )

    fig, ax = nova_figura(f"{m} em função de {horizontal}", eixo(estudo, horizontal), rotulo)
    tab_plot = tabela.sample(5000, random_state=42) if len(tabela) > 5000 else tabela
    if grupo and grupo in tab_plot and tab_plot[grupo].nunique() <= 8:
        for i, (g_val, sub_t) in enumerate(tab_plot.groupby(grupo, observed=True)):
            ax.scatter(sub_t[horizontal], sub_t[m], s=24, alpha=0.75, color=ct["paleta"][i % len(ct["paleta"])], label=str(g_val))
        estilizar_legenda(ax, fontsize=8)
    else:
        ax.scatter(tab_plot[horizontal], tab_plot[m], s=22, alpha=0.7, color=ct["ciano"])
    if len(tabela) >= 2 and tabela[horizontal].nunique() > 1:
        coef = np.polyfit(tabela[horizontal], tabela[m], 1)
        xs_line = np.linspace(tabela[horizontal].min(), tabela[horizontal].max(), 100)
        ax.plot(xs_line, np.polyval(coef, xs_line), color=ct["coral"], linestyle="--", linewidth=1.8, label="Tendência linear")
    meta["eixo horizontal"] = horizontal

else:
    ct = cores_tema()
    ajuda("Conecta as observações na ordem das linhas do arquivo — apropriado para séries temporais ou ordem de coleta.")
    x = finitos(df[m])
    tabela = pd.DataFrame({"Linha na base": x.index + 1, m: x.values})
    fig, ax = nova_figura(f"{m} na Ordem de Coleta", "Linha na base original", rotulo)
    ax.plot(tabela.iloc[:, 0], x, color=ct["ciano"], linewidth=1.6, marker="." if len(x) < 250 else None)

if tabela.empty:
    st.info("Nenhum dado válido disponível com os filtros atuais.")
    st.stop()
resultado(tabela, meta, "visualizacao", fig)
