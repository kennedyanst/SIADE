import numpy as np
import pandas as pd
import streamlit as st
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from statsmodels.stats.multitest import multipletests

from analises import comparar, finitos, ic_media, ic_por_desenho, pares_por_id
from interface import (
    CIANO,
    ajuda,
    configurar_pagina,
    dados,
    eixo,
    medida,
    metadados,
    nova_figura,
    resultado,
)


configurar_pagina("Inferência")
estudo, nome, df = dados("Inferência")
m = medida(estudo)
grupo = estudo["meta"]["grupo"]
confianca = st.selectbox("Nível de confiança", [90, 95, 99], index=1)
nivel = confianca / 100
analise = st.radio(
    "Pergunta de pesquisa",
    ["Estimar a média", "Comparar dois grupos", "Comparar vários grupos"],
    horizontal=True,
)
st.caption(eixo(estudo, m))
historico = estudo["bases"][nome]["historico"]
complexo = any(h.get("método") in ("Por conglomerados", "Estratificada") for h in historico)
unidade = st.text_input(
    "Unidade experimental",
    placeholder="Ex.: participante, lote ou cultura independente",
    help="Identifique o que constitui uma observação independente no estudo.",
)
if not unidade.strip():
    st.info("Identifique a unidade experimental para interpretar a incerteza.")
    st.stop()
rotulo = eixo(estudo, m)
meta = metadados(
    estudo, nome, medida=m, unidade_experimental=unidade, confiança=confianca, pergunta=analise
)
ids = estudo["meta"].get("identificador")
if ids:
    st.caption(
        f"Identificador {ids} · {len(df)} linhas · {df[ids].nunique()} unidades distintas · {df[ids].isna().sum()} IDs ausentes"
    )
meta["identificador"] = ids


def verificar_independencia(bloco):
    if ids and (bloco[ids].isna().any() or bloco[ids].duplicated().any()):
        raise ValueError(
            "Há identificadores repetidos ou ausentes na seleção. Confira as réplicas, agregue por unidade ou use o teste pareado quando apropriado."
        )


try:
    if complexo:
        meta["população-alvo"] = "População finita de origem"
        if analise != "Estimar a média" or len(historico) != 1:
            st.info(
                "Para este desenho, o estimador disponível é a média populacional após um único sorteio. Os contrastes t e a ANOVA desta tela pressupõem unidades independentes."
            )
            st.stop()
        desenho = historico[0]
        populacao = estudo["bases"][desenho["origem"]]["df"]
        res = ic_por_desenho(populacao, df, m, desenho, nivel)
        st.subheader(f"Média populacional · {rotulo}")
        st.write(
            f"Estimativa {res['Média']:.5g} · IC aproximado de {confianca}% entre {res['IC inferior']:.5g} e {res['IC superior']:.5g}"
        )
        ajuda(
            "A média estratificada pondera os estratos pelo tamanho na população. Para conglomerados selecionados com igual probabilidade, o total estimado é dividido pelo tamanho conhecido da população. O erro inclui a correção para população finita."
        )
        resultado(
            pd.DataFrame([res]),
            {**meta, "método": desenho["método"], "população": len(populacao)},
            "ic_desenho",
        )
        st.stop()
    if analise == "Estimar a média":
        escolha = (
            st.selectbox(
                "Grupo",
                [None, *df[grupo].dropna().unique()],
                format_func=lambda v: "Todas as observações" if v is None else str(v),
            )
            if grupo is not None
            else None
        )
        valores = df[m] if escolha is None else df.loc[df[grupo] == escolha, m]
        populacao_alvo = st.radio(
            "População-alvo", ["População mais ampla", "População finita de origem"], horizontal=True
        )
        meta["população-alvo"] = populacao_alvo
        verificar_independencia(df if escolha is None else df.loc[df[grupo] == escolha])
        sistematica = any(h.get("método") == "Sistemática" for h in historico)
        if sistematica:
            st.info(
                "Um único início sistemático não permite estimar a variância entre inícios. A interpretação para uma população mais ampla pressupõe ordem compatível com independência e ausência de periodicidade."
            )
            meta["ordem_sistematica"] = "Um início; verificar independência e periodicidade"
        metodo_ic = "IC t bilateral da média"
        if populacao_alvo == "População finita de origem":
            original = estudo["bases"]["Original"]["df"]
            universo = original if escolha is None else original.loc[original[grupo] == escolha]
            N = int(universo[m].count())
            validos = finitos(valores)
            n = len(validos)
            if n == 0:
                raise ValueError("Não há observações válidas para a média.")
            res = {"Média": validos.mean(), "N": n}
            meta["N da população com medida"] = N
            if nome == "Original" or (
                len(historico) == 1
                and historico[0].get("método") in ("Sistemática", "Aleatória simples")
                and n == N
            ):
                res["IC inferior"] = res["IC superior"] = res["Média"]
                metodo_ic = "Censo dos valores observados"
            elif len(historico) == 1 and historico[0].get("método") == "Aleatória simples":
                res = ic_media(valores, nivel)
                margem = (res["IC superior"] - res["Média"]) * np.sqrt(1 - n / N)
                res["IC inferior"], res["IC superior"] = res["Média"] - margem, res["Média"] + margem
                metodo_ic = "IC t aproximado com correção para população finita"
            else:
                st.write(f"Média observada: {res['Média']:.5g} · n = {n}")
                resultado(
                    pd.DataFrame([{"Média observada": res["Média"], "N observado": n}]),
                    {**meta, "método": "Descritivo; variância do desenho indisponível"},
                    "media_observada",
                )
                st.stop()
        else:
            res = ic_media(valores, nivel)
        st.caption(metodo_ic)
        st.subheader(f"Média de {rotulo}")
        st.write(
            f"Média {res['Média']:.5g} · IC {confianca}% de {res['IC inferior']:.5g} a {res['IC superior']:.5g} · n = {res['N']}"
        )
        ajuda(
            "No censo, os limites coincidem com a média dos valores observados. Para o IC t, a margem é t crítico × desvio-padrão amostral / √n, com n − 1 graus de liberdade. Pressupõe observações independentes e distribuição aproximadamente normal da média. Valores ausentes são excluídos."
        )
        resultado(pd.DataFrame([res]), {**meta, "método": metodo_ic, "grupo": escolha}, "ic_media")
    else:
        if grupo is None or df[grupo].nunique() < 2:
            st.info(
                "Esta comparação exige uma coluna de grupo com duas ou mais categorias. Confira o mapeamento na Base."
            )
            st.stop()
        grupos = list(df[grupo].dropna().unique())
        if analise == "Comparar dois grupos":
            metodo = st.selectbox(
                "Desenho e método",
                [
                    "Welch independente",
                    "t pareado",
                    "t com variâncias iguais",
                    "Z com desvios populacionais conhecidos",
                ],
            )
            a, b = st.columns(2)
            ga = a.selectbox("Grupo A", grupos)
            gb = b.selectbox("Grupo B", [g for g in grupos if g != ga])
            va, vb = df.loc[df[grupo] == ga, m], df.loc[df[grupo] == gb, m]
            chave, sigmas = None, None
            if metodo != "t pareado":
                verificar_independencia(df[df[grupo].isin([ga, gb])])
            if metodo == "t pareado":
                opcoes_id = [c for c in df.columns if c not in (grupo, m)]
                if not opcoes_id:
                    st.info(
                        "O teste pareado requer uma coluna que identifique a mesma unidade nas duas condições."
                    )
                    st.stop()
                chave = st.selectbox(
                    "Identificador de pareamento",
                    opcoes_id,
                    index=opcoes_id.index(ids) if ids in opcoes_id else 0,
                )
                va, vb = pares_por_id(df, grupo, m, chave, ga, gb)
            if metodo.startswith("Z "):
                sigmas = (
                    a.number_input("DP populacional de A", min_value=0.0, value=0.0),
                    b.number_input("DP populacional de B", min_value=0.0, value=0.0),
                )
            res = comparar(va, vb, nivel, metodo, sigmas)
            st.subheader(f"{ga} − {gb} · {rotulo}")
            st.write(
                f"Diferença de médias {res['Diferença A − B']:.5g} · IC {confianca}% de {res['IC inferior']:.5g} a {res['IC superior']:.5g} · p = {res['p']:.4g}"
            )
            st.caption(f"{metodo} · {ga}: n = {res['N A']} · {gb}: n = {res['N B']}")
            ajuda(
                "O contraste bilateral usa A menos B. Welch permite variâncias diferentes entre grupos independentes. No pareamento, apenas pares completos da mesma unidade entram na comparação. Interprete a magnitude e o intervalo na unidade da medida."
            )
            if chave:
                pares = pd.concat([va, vb], axis=1).dropna()
                va, vb = pares.iloc[:, 0], pares.iloc[:, 1]
            fig, ax = nova_figura(f"{m} por grupo", grupo, rotulo)
            ax.boxplot(
                [finitos(va), finitos(vb)],
                labels=[str(ga), str(gb)],
                patch_artist=True,
                boxprops={"facecolor": CIANO},
                medianprops={"color": "#102022"},
                whiskerprops={"color": "white"},
                capprops={"color": "white"},
                flierprops={"markeredgecolor": CIANO},
            )
            resultado(
                pd.DataFrame([res]),
                {**meta, "método": metodo, "A": ga, "B": gb, "ID": chave, "DP conhecidos": sigmas},
                "contraste",
                fig,
            )
        else:
            ajuda(
                "A ANOVA de um fator testa a igualdade de todas as médias. Pressupõe unidades independentes, resíduos aproximadamente normais e variâncias semelhantes. Tukey apresenta contrastes par a par com ajuste familiar para comparações múltiplas."
            )
            st.caption(
                f"{len(grupos)} grupos na base · {len(grupos)*(len(grupos)-1)//2:,} pares possíveis. Selecione até 24 grupos por análise."
            )
            grupos = st.multiselect(
                "Grupos da ANOVA", grupos, default=grupos if len(grupos) <= 24 else [], max_selections=24
            )
            verificar_independencia(df[df[grupo].isin(grupos)])
            st.caption(f"Seleção atual · {len(grupos)*(len(grupos)-1)//2} comparações par a par.")
            if len(grupos) < 2:
                raise ValueError("Selecione ao menos dois grupos.")
            arrays = [finitos(df.loc[df[grupo] == g, m]) for g in grupos]
            if min(map(len, arrays)) == 0 or all(x.nunique() <= 1 for x in arrays):
                raise ValueError(
                    "Cada grupo precisa de observações válidas, com variação dentro de ao menos um grupo."
                )
            if min(map(len, arrays)) == 1:
                st.caption(
                    "Há grupo com uma única observação. A variância residual é estimada em conjunto pelas réplicas dos demais grupos."
                )
            teste = stats.f_oneway(*arrays)
            st.subheader(f"ANOVA global · {rotulo}")
            st.write(f"{len(grupos)} grupos · F = {teste.statistic:.5g} · p = {teste.pvalue:.4g}")
            resultado(
                pd.DataFrame(
                    [
                        {
                            "F": teste.statistic,
                            "p global": teste.pvalue,
                            "gl entre": len(grupos) - 1,
                            "gl dentro": sum(map(len, arrays)) - len(grupos),
                        }
                    ]
                ),
                {
                    **meta,
                    "método": "ANOVA de um fator",
                    "N por grupo": {str(g): len(x) for g, x in zip(grupos, arrays)},
                },
                "anova",
            )
            if st.toggle("Ver comparações múltiplas de Tukey"):
                tk = pairwise_tukeyhsd(
                    np.concatenate(arrays),
                    np.repeat(np.arange(len(grupos)), [len(x) for x in arrays]),
                    alpha=1 - nivel,
                )
                i, j = np.triu_indices(len(grupos), 1)
                pares = pd.DataFrame(
                    {
                        "Grupo A": [grupos[k] for k in i],
                        "Grupo B": [grupos[k] for k in j],
                        "Diferença B − A": tk.meandiffs,
                        "IC inferior": tk.confint[:, 0],
                        "IC superior": tk.confint[:, 1],
                        "p ajustado": tk.pvalues,
                    }
                )
                resultado(
                    pares,
                    {
                        **meta,
                        "método": "Tukey HSD",
                        "grupos": grupos,
                        "ajuste": "simultâneo para todos os pares",
                    },
                    "tukey",
                )
            if st.toggle("Contrastar cada grupo com os demais reunidos"):
                st.caption(
                    "Cada contraste estima a diferença entre uma categoria e as observações das outras categorias selecionadas, reunidas nas proporções observadas. Os p-valores recebem ajuste de Holm; os ICs são individuais."
                )
                linhas = []
                for i, g in enumerate(grupos):
                    restante = pd.concat([x for j, x in enumerate(arrays) if j != i])
                    try:
                        contraste = comparar(arrays[i], restante, nivel, "Welch independente")
                    except ValueError as erro:
                        linhas.append({"Grupo": g, "Observação": str(erro)})
                    else:
                        linhas.append({"Grupo": g, **contraste})
                tabela = pd.DataFrame(linhas)
                if "p" in tabela:
                    calculados = tabela["p"].notna()
                    tabela.loc[calculados, "p ajustado (Holm)"] = multipletests(
                        tabela.loc[calculados, "p"], method="holm"
                    )[1]
                resultado(
                    tabela,
                    {
                        **meta,
                        "método": "Welch: grupo contra os demais",
                        "grupos": grupos,
                        "ajuste": "Holm nos contrastes estimáveis",
                    },
                    "grupo_demais",
                )
except ValueError as erro:
    st.warning(str(erro))
