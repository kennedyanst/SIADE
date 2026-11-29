import numpy as np
import pandas as pd
import streamlit as st
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from statsmodels.stats.multitest import multipletests

from analises import comparar, finitos, ic_media, ic_por_desenho, pares_por_id
from interface import (
    ajuda,
    banner_cientifico,
    configurar_pagina,
    cores_tema,
    dados,
    eixo,
    metadados,
    nova_figura,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Inferência & Comparação de Grupos",
    subtitulo="Intervalos de confiança, contrastes de 2 grupos (Welch/Pareado/Mann-Whitney), ANOVA e Tukey HSD",
)
estudo, nome, df = dados("Inferência")
grupo = estudo["meta"].get("grupo")
ids = estudo["meta"].get("identificador")

# Barra horizontal compacta de parâmetros principais
with st.container(border=True):
    c1, c2, c3, c4 = st.columns([1.4, 1.3, 0.9, 1.1])
    analise = c1.selectbox(
        "Pergunta de pesquisa",
        ["Estimar a média", "Comparar dois grupos", "Comparar vários grupos"],
    )
    m = c2.selectbox("Medida numérica", estudo["meta"]["medidas"])
    confianca = c3.selectbox("Confiança (%)", [90, 95, 99], index=1)
    unidade = c4.text_input(
        "Unidade experimental (opcional)",
        value=ids or "Amostra independente",
    )

nivel = confianca / 100.0
alfa = 1.0 - nivel
rotulo = eixo(estudo, m)
historico = estudo["bases"][nome]["historico"]
complexo = any(h.get("método") in ("Por conglomerados", "Estratificada") for h in historico)

meta = metadados(
    estudo,
    nome,
    medida=m,
    unidade_experimental=unidade or "Amostra",
    confiança=confianca,
    pergunta=analise,
    identificador=ids,
)


def _checar_ids_repetidos(bloco):
    if ids and ids in bloco and (bloco[ids].isna().any() or bloco[ids].duplicated().any()):
        banner_cientifico(
            f"Atenção: há identificadores `{ids}` repetidos ou ausentes na seleção. Caso sejam medidas repetidas do mesmo indivíduo, prefira o teste t pareado.",
            alerta=True,
        )


try:
    if analise == "Estimar a média":
        c_sub1, c_sub2 = st.columns(2)
        opcoes_esc = [None, *df[grupo].dropna().unique()] if grupo is not None else [None]
        escolha = c_sub1.selectbox(
            "Recorte de grupo",
            opcoes_esc,
            format_func=lambda v: "Todas as observações" if v is None else str(v),
        )
        modos_pop = ["População mais ampla (IC t padrão)", "População finita de origem"]
        if complexo and len(historico) == 1 and escolha is None:
            modos_pop.insert(0, "Estimador ponderado pelo desenho amostral")
        populacao_alvo = c_sub2.selectbox("Escopo inferencial", modos_pop)

        valores = df[m] if escolha is None else df.loc[df[grupo] == escolha, m]
        _checar_ids_repetidos(df if escolha is None else df.loc[df[grupo] == escolha])

        if populacao_alvo.startswith("Estimador ponderado"):
            desenho = historico[0]
            populacao = estudo["bases"][desenho["origem"]]["df"]
            res = ic_por_desenho(populacao, df, m, desenho, nivel)
            metodo_ic = f"Desenho {desenho['método']} (população finita)"
        elif populacao_alvo.startswith("População finita"):
            original = estudo["bases"]["Original"]["df"]
            universo = original if escolha is None else original.loc[original[grupo] == escolha]
            N_pop = int(universo[m].count())
            validos = finitos(valores)
            n_obs = len(validos)
            if n_obs == 0:
                raise ValueError("Não há observações válidas para estimar a média.")
            if nome == "Original" or n_obs == N_pop:
                res = {"N": n_obs, "Média": float(validos.mean()), "IC inferior": float(validos.mean()), "IC superior": float(validos.mean())}
                metodo_ic = "Censo completo dos valores observados"
            else:
                res = ic_media(valores, nivel)
                fpc = np.sqrt(max(0.0, 1.0 - n_obs / max(1, N_pop)))
                margem = (res["IC superior"] - res["Média"]) * fpc
                res["IC inferior"], res["IC superior"] = res["Média"] - margem, res["Média"] + margem
                metodo_ic = "IC t com correção para população finita (FPC)"
        else:
            res = ic_media(valores, nivel)
            metodo_ic = "IC t bilateral de Student"

        amplitude_ic = res["IC superior"] - res["IC inferior"]
        render_kpis(
            [
                {"titulo": "Estimativa da Média", "valor": f"{res['Média']:.4g}", "badge": f"n = {res['N']}", "sub": rotulo, "cor": "cyan"},
                {"titulo": f"IC {confianca}% Inferior", "valor": f"{res['IC inferior']:.4g}", "badge": f"α = {alfa:.2f}", "sub": metodo_ic, "cor": "emerald"},
                {"titulo": f"IC {confianca}% Superior", "valor": f"{res['IC superior']:.4g}", "badge": f"Largura = {amplitude_ic:.3g}", "sub": f"Margem ±{amplitude_ic/2:.3g}", "cor": "emerald"},
                {"titulo": "Escopo", "valor": "Grupo" if escolha else "Global", "badge": str(escolha or "Todos"), "sub": nome, "cor": "violet"},
            ]
        )
        ajuda(
            "Para o IC t bilateral, a margem de erro é t_{α/2, n−1} × (s / √n). No modo de população finita, aplica-se o fator √(1 − n/N)."
        )
        resultado(pd.DataFrame([res]), {**meta, "método": metodo_ic, "grupo": escolha}, "ic_media")

    else:
        if grupo is None or df[grupo].nunique(dropna=True) < 2:
            st.info("Esta comparação requer uma coluna de grupo com 2 ou mais categorias mapeada na página Base.")
            st.stop()

        if complexo:
            banner_cientifico(
                "Nota metodológica: esta versão provém de amostragem estratificada/conglomerada; os testes t e ANOVA abaixo assumem observações independentes.",
                alerta=True,
            )

        grupos = list(df[grupo].dropna().unique())

        if analise == "Comparar dois grupos":
            c_m1, c_m2, c_m3 = st.columns([1.3, 1.0, 1.0])
            metodo = c_m1.selectbox(
                "Método estatístico",
                [
                    "Welch independente",
                    "t com variâncias iguais",
                    "t pareado",
                    "Z com desvios populacionais conhecidos",
                ],
            )
            ga = c_m2.selectbox("Grupo A", grupos, index=0)
            gb = c_m3.selectbox("Grupo B", [g for g in grupos if g != ga], index=0)

            va, vb = df.loc[df[grupo] == ga, m], df.loc[df[grupo] == gb, m]
            chave, sigmas = None, None
            if metodo == "t pareado":
                opcoes_id = [c for c in df.columns if c not in (grupo, m)]
                if not opcoes_id:
                    st.info("O teste pareado requer uma coluna identificadora do indivíduo/unidade nas duas condições.")
                    st.stop()
                chave = st.selectbox(
                    "Coluna identificadora dos pares",
                    opcoes_id,
                    index=opcoes_id.index(ids) if ids in opcoes_id else 0,
                )
                va, vb = pares_por_id(df, grupo, m, chave, ga, gb)
            else:
                _checar_ids_repetidos(df[df[grupo].isin([ga, gb])])

            if metodo.startswith("Z "):
                s1, s2 = st.columns(2)
                sigmas = (
                    s1.number_input("DP populacional conhecido de A", min_value=0.0, value=1.0),
                    s2.number_input("DP populacional conhecido de B", min_value=0.0, value=1.0),
                )

            res = comparar(va, vb, nivel, metodo, sigmas)
            fa, fb = finitos(va), finitos(vb)
            u_stat, p_mw = stats.mannwhitneyu(fa, fb, alternative="two-sided") if (len(fa) >= 2 and len(fb) >= 2) else (np.nan, np.nan)
            signif = res["p"] < alfa

            render_kpis(
                [
                    {"titulo": f"Diferença ({ga} − {gb})", "valor": f"{res['Diferença A − B']:+.4g}", "badge": f"IC {confianca}%", "sub": f"[{res['IC inferior']:.3g} ; {res['IC superior']:.3g}]", "cor": "cyan"},
                    {"titulo": f"Estatística ({metodo.split()[0]})", "valor": f"{res['Estatística']:.4g}", "badge": f"nA={res['N A']} · nB={res['N B']}", "sub": metodo, "cor": "violet"},
                    {"titulo": "Valor-p Paramétrico", "valor": f"{res['p']:.4g}", "badge": "Significativo" if signif else "Não significativo", "sub": f"Limiar α = {alfa:.2f}", "cor": "emerald" if signif else "amber"},
                    {"titulo": "Mann-Whitney U (Robusto)", "valor": f"p = {p_mw:.4g}" if np.isfinite(p_mw) else "—", "badge": "Não-paramétrico", "sub": f"U = {u_stat:.1f}" if np.isfinite(u_stat) else "", "cor": "cyan"},
                ]
            )

            if chave:
                pares_ok = pd.concat([va, vb], axis=1).dropna()
                fa, fb = finitos(pares_ok.iloc[:, 0]), finitos(pares_ok.iloc[:, 1])

            ct = cores_tema()
            fig, ax = nova_figura(f"Comparação: {ga} vs. {gb} — {m}", grupo, rotulo)
            bp = ax.boxplot(
                [fa, fb],
                labels=[str(ga), str(gb)],
                patch_artist=True,
                widths=0.42,
                showfliers=False,
            )
            for patch, cor in zip(bp["boxes"], (ct["ciano"], ct["coral"])):
                patch.set_facecolor(cor)
                patch.set_alpha(0.32)
                patch.set_edgecolor(cor)
                patch.set_linewidth(1.6)
            for med in bp["medians"]:
                med.set_color(ct["contraste"])
                med.set_linewidth(2)
            for w_l in bp["whiskers"] + bp["caps"]:
                w_l.set_color(ct["tick"])

            rng_j = np.random.default_rng(42)
            for pos_x, arr_g, cor in [(1, fa, ct["ciano"]), (2, fb, ct["coral"])]:
                if len(arr_g) <= 300:
                    jit = rng_j.uniform(-0.12, 0.12, size=len(arr_g))
                    ax.scatter(np.full(len(arr_g), pos_x) + jit, arr_g, color=cor, s=18, alpha=0.75)

            resultado(
                pd.DataFrame([res]),
                {**meta, "método": metodo, "A": ga, "B": gb, "ID": chave, "DP conhecidos": sigmas},
                "contraste_2grupos",
                fig,
            )

        else:  # Comparar vários grupos (ANOVA + Kruskal-Wallis + Tukey HSD)
            grupos_sel = st.multiselect(
                "Grupos incluídos na ANOVA (até 24)",
                grupos,
                default=grupos[: min(24, len(grupos))],
                max_selections=24,
            )
            if len(grupos_sel) < 2:
                raise ValueError("Selecione pelo menos 2 grupos para realizar a ANOVA.")

            _checar_ids_repetidos(df[df[grupo].isin(grupos_sel)])
            arrays = [finitos(df.loc[df[grupo] == g, m]) for g in grupos_sel]
            if min(map(len, arrays)) == 0 or all(x.nunique() <= 1 for x in arrays):
                raise ValueError("Cada grupo precisa de observações válidas e variação em ao menos um grupo.")

            teste_f = stats.f_oneway(*arrays)
            kw_stat, kw_p = stats.kruskal(*arrays)
            gl_entre = len(grupos_sel) - 1
            gl_dentro = sum(map(len, arrays)) - len(grupos_sel)
            eta_sq = (teste_f.statistic * gl_entre) / (teste_f.statistic * gl_entre + gl_dentro)
            signif_f = teste_f.pvalue < alfa

            render_kpis(
                [
                    {"titulo": "ANOVA Global (F)", "valor": f"F = {teste_f.statistic:.4g}", "badge": f"gl=({gl_entre}, {gl_dentro})", "sub": f"{len(grupos_sel)} grupos", "cor": "cyan"},
                    {"titulo": "Valor-p Global", "valor": f"p = {teste_f.pvalue:.4g}", "badge": "Significativo" if signif_f else "Não significativo", "sub": f"α = {alfa:.2f}", "cor": "emerald" if signif_f else "amber"},
                    {"titulo": "Tamanho de Efeito (η²)", "valor": f"η² = {eta_sq:.3f}", "badge": f"{eta_sq*100:.1f}% variância", "sub": "Proporção explicada", "cor": "violet"},
                    {"titulo": "Kruskal-Wallis (Robusto)", "valor": f"p = {kw_p:.4g}", "badge": f"H = {kw_stat:.3g}", "sub": "Não-paramétrico", "cor": "cyan"},
                ]
            )

            # Boxplot + Jitter de todos os grupos selecionados
            ct = cores_tema()
            fig_a, ax_a = nova_figura(f"Distribuição por Grupo — {m}", grupo, rotulo, figsize=(9.5, 4.4))
            bp = ax_a.boxplot(
                arrays,
                labels=[str(g) for g in grupos_sel],
                patch_artist=True,
                widths=0.45,
                showfliers=False,
            )
            rng_j = np.random.default_rng(42)
            for idx_g, (patch, arr_g) in enumerate(zip(bp["boxes"], arrays)):
                cor = ct["paleta"][idx_g % len(ct["paleta"])]
                patch.set_facecolor(cor)
                patch.set_alpha(0.32)
                patch.set_edgecolor(cor)
                patch.set_linewidth(1.5)
                if len(arr_g) <= 200:
                    jit = rng_j.uniform(-0.13, 0.13, size=len(arr_g))
                    ax_a.scatter(np.full(len(arr_g), idx_g + 1) + jit, arr_g, color=cor, s=14, alpha=0.72)
            for med in bp["medians"]:
                med.set_color(ct["contraste"])
                med.set_linewidth(2)
            for w_l in bp["whiskers"] + bp["caps"]:
                w_l.set_color(ct["tick"])
            if len(grupos_sel) > 5:
                ax_a.tick_params(axis="x", rotation=25)

            aba_anova, aba_tukey, aba_um_vs_todos = st.tabs(
                [
                    "◆ Gráfico & Tabela ANOVA",
                    "≡ Comparações Par-a-Par (Tukey HSD)",
                    "⇄ Cada Grupo vs. Demais (Holm)",
                ]
            )

            with aba_anova:
                tab_anova = pd.DataFrame(
                    [{"F": teste_f.statistic, "p global": teste_f.pvalue, "η²": eta_sq, "gl entre": gl_entre, "gl dentro": gl_dentro}]
                )
                resultado(tab_anova, {**meta, "método": "ANOVA de um fator"}, "anova", fig_a)

            with aba_tukey:
                tk = pairwise_tukeyhsd(
                    np.concatenate(arrays),
                    np.repeat(np.arange(len(grupos_sel)), [len(x) for x in arrays]),
                    alpha=alfa,
                )
                i_idx, j_idx = np.triu_indices(len(grupos_sel), 1)
                pares = pd.DataFrame(
                    {
                        "Grupo A": [grupos_sel[k] for k in i_idx],
                        "Grupo B": [grupos_sel[k] for k in j_idx],
                        "Diferença B − A": tk.meandiffs,
                        "IC inferior": tk.confint[:, 0],
                        "IC superior": tk.confint[:, 1],
                        "p ajustado": tk.pvalues,
                        "Significativo": tk.reject,
                    }
                )
                resultado(pares, {**meta, "método": "Tukey HSD", "grupos": grupos_sel}, "tukey")

            with aba_um_vs_todos:
                linhas_uvt = []
                for idx_i, g_nome in enumerate(grupos_sel):
                    restante = pd.concat([x for j, x in enumerate(arrays) if j != idx_i])
                    try:
                        contraste = comparar(arrays[idx_i], restante, nivel, "Welch independente")
                    except ValueError as erro:
                        linhas_uvt.append({"Grupo": g_nome, "Observação": str(erro)})
                    else:
                        linhas_uvt.append({"Grupo": g_nome, **contraste})
                tab_uvt = pd.DataFrame(linhas_uvt)
                if "p" in tab_uvt:
                    calc = tab_uvt["p"].notna()
                    tab_uvt.loc[calc, "p ajustado (Holm)"] = multipletests(tab_uvt.loc[calc, "p"], method="holm")[1]
                resultado(tab_uvt, {**meta, "método": "Welch: grupo vs demais (Holm)"}, "grupo_demais")

except ValueError as erro:
    st.warning(str(erro))
