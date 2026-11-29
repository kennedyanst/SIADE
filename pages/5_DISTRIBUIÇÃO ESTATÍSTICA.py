import numpy as np
import pandas as pd
import streamlit as st
from matplotlib.figure import Figure
from scipy import stats

from analises import finitos
from interface import (
    ajuda,
    configurar_pagina,
    cores_tema,
    dados,
    eixo,
    estilizar_eixo,
    estilizar_legenda,
    metadados,
    nova_grade_figuras,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Distribuições & Q-Q Plot",
    subtitulo="Sobreposição de densidades KDE multiclasse, aderência à Normal (Shapiro-Wilk) e gráfico Q-Q",
)
estudo, nome, df = dados("Distribuições")
grupo = estudo["meta"].get("grupo")

with st.container(border=True):
    c1, c2, c3, c4 = st.columns([1.3, 1.5, 0.9, 0.9])
    m = c1.selectbox("Medida numérica", estudo["meta"]["medidas"])
    op_grupos = list(df[grupo].dropna().unique()) if grupo is not None else []
    selecionados = (
        c2.multiselect(
            "Grupos comparados (até 8)",
            op_grupos,
            default=op_grupos[:4],
            max_selections=8,
        )
        if grupo is not None
        else []
    )
    k = c3.slider("Classes (bins)", 4, 60, 14)
    densidade = c4.toggle("Escala de Densidade + KDE", value=True)

series = [(str(g), finitos(df.loc[df[grupo] == g, m])) for g in selecionados] or [("Total", finitos(df[m]))]
series = [(g, x) for g, x in series if len(x)]
if not series:
    st.info("Nenhuma observação válida encontrada na seleção.")
    st.stop()

todos = np.concatenate([x.to_numpy() for _, x in series])

# Métricas de forma e normalidade global
assimetria = float(stats.skew(todos, bias=False)) if len(todos) >= 3 else np.nan
curtose = float(stats.kurtosis(todos, bias=False)) if len(todos) >= 4 else np.nan
if 3 <= len(todos) <= 5000 and np.unique(todos).size > 1:
    w_stat, p_sw = stats.shapiro(todos)
    val_sw = f"p = {p_sw:.4g}"
    badge_sw = "Normal (p ≥ 0,05)" if p_sw >= 0.05 else "Não normal"
    cor_sw = "emerald" if p_sw >= 0.05 else "amber"
    sub_sw = f"W = {w_stat:.4f}"
else:
    val_sw, badge_sw, cor_sw, sub_sw = "N/A", "Amostra > 5000", "cyan", f"n = {len(todos):,}"

grupos_levene = [x.to_numpy() for _, x in series if len(x) >= 2]
if len(grupos_levene) >= 2:
    f_lev, p_lev = stats.levene(*grupos_levene)
    val_lev = f"p = {p_lev:.4g}"
    badge_lev = "Homocedástico" if p_lev >= 0.05 else "Heterocedástico"
    cor_lev = "emerald" if p_lev >= 0.05 else "amber"
    sub_lev = f"Levene F = {f_lev:.3g}"
else:
    val_lev, badge_lev, cor_lev, sub_lev = "—", "1 grupo", "violet", "Selecione ≥ 2 grupos"

render_kpis(
    [
        {"titulo": "Teste de Shapiro-Wilk", "valor": val_sw, "badge": badge_sw, "sub": sub_sw, "cor": cor_sw},
        {"titulo": "Assimetria (Skewness)", "valor": f"{assimetria:+.3f}" if np.isfinite(assimetria) else "—", "badge": "Simétrica" if abs(assimetria) < 0.5 else "Assimétrica", "sub": "0 = simetria ideal", "cor": "cyan"},
        {"titulo": "Curtose (Excesso)", "valor": f"{curtose:+.3f}" if np.isfinite(curtose) else "—", "badge": "Mesocúrtica" if abs(curtose) < 1.0 else "Caudas pesadas", "sub": "0 = cauda Normal", "cor": "violet"},
        {"titulo": "Igualdade de Variâncias", "valor": val_lev, "badge": badge_lev, "sub": sub_lev, "cor": cor_lev},
    ]
)

ct = cores_tema()
bordas = np.histogram_bin_edges(todos, bins=k if np.ptp(todos) else 1)

fig, (ax1, ax2) = nova_grade_figuras(1, 2, figsize=(11.5, 4.6))

linhas = []
for i, (g, x) in enumerate(series):
    cor = ct["paleta"][i % len(ct["paleta"])]
    contagens, _ = np.histogram(x, bins=bordas)
    ax1.hist(
        x,
        bins=bordas,
        density=densidade,
        color=cor,
        alpha=0.22,
        edgecolor=cor,
        linewidth=1.5,
        label=f"{g} (n={len(x)})",
    )
    if densidade and x.nunique() > 1 and len(x) >= 2:
        pontos = np.linspace(bordas[0], bordas[-1], 180)
        x_kde = x.sample(5000, random_state=42) if len(x) > 5000 else x
        kde_vals = stats.gaussian_kde(x_kde)(pontos)
        ax1.plot(pontos, kde_vals, color=cor, linewidth=2.2)
    linhas.extend(
        {"Grupo": g, "De": float(a), "Até": float(b), "Observações": int(v)}
        for a, b, v in zip(bordas, bordas[1:], contagens)
    )

estilizar_eixo(ax1, f"Distribuição de {m}", eixo(estudo, m), "Densidade" if densidade else "Observações", ct)
estilizar_legenda(ax1, fontsize=8)

# Painel Direito: Q-Q Plot Normal (subamostrando pontos visuais acima de 4.000 p/ fluidez em 100k linhas)
if len(todos) >= 2 and np.unique(todos).size > 1:
    amostra_qq = np.random.default_rng(42).choice(todos, size=4000, replace=False) if len(todos) > 4000 else todos
    (osm, osr), (slope, intercept, r_val) = stats.probplot(amostra_qq, dist="norm")
    ax2.scatter(osm, osr, color=ct["ciano"], s=20, alpha=0.75, label="Quantis observados")
    ax2.plot(osm, slope * osm + intercept, color=ct["coral"], linewidth=2.0, label=f"Referência Normal (R²={r_val**2:.3f})")
    estilizar_legenda(ax2, fontsize=8)
estilizar_eixo(ax2, f"Gráfico Q-Q Normal — {m}", "Quantis Teóricos N(0,1)", "Quantis Amostrais", ct)

ajuda(
    "A curva KDE suaviza a densidade empírica com núcleo gaussiano. No gráfico Q-Q Normal, desvios acentuados nas extremidades indicam assimetria ou caudas pesadas, sugerindo transformação logarítmica ou testes não-paramétricos."
)
resultado(
    pd.DataFrame(linhas),
    metadados(estudo, nome, medida=m, grupos=selecionados, classes=len(bordas) - 1, KDE=densidade),
    "distribuicoes",
    fig,
)
