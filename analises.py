"""Métodos estatísticos e transformações independentes da interface."""
import math

import numpy as np
import pandas as pd
from scipy import stats


METODOS = ("Aleatória simples", "Sistemática", "Estratificada", "Por conglomerados")


def finitos(serie):
    return pd.to_numeric(serie, errors="coerce").replace([np.inf, -np.inf], np.nan).dropna().astype(float)


def sortear(df, metodo, n, semente, coluna=None):
    rng = np.random.default_rng(semente)
    if not 1 <= n <= len(df):
        raise ValueError("Escolha um tamanho entre 1 e o total de linhas.")
    if metodo == "Aleatória simples":
        posicoes = rng.choice(len(df), n, replace=False)
    elif metodo == "Sistemática":
        passo = len(df) / n
        posicoes = np.floor((np.arange(n) + rng.random()) * passo).astype(int)
    else:
        if df[coluna].isna().any():
            raise ValueError("Preencha os identificadores ausentes ou escolha outra coluna.")
        grupos = list(df.groupby(coluna, sort=False, observed=True).indices.values())
        if metodo == "Por conglomerados":
            if n > len(grupos):
                raise ValueError("A quantidade excede o número de conglomerados.")
            posicoes = np.concatenate([grupos[i] for i in rng.choice(len(grupos), n, replace=False)])
        elif metodo == "Estratificada":
            # Maiores restos mantêm o total solicitado e não excedem a população de cada estrato.
            cotas = np.array([len(g) for g in grupos]) * n / len(df)
            contagens = np.floor(cotas).astype(int)
            faltam = n - contagens.sum()
            ordem = np.argsort(-(cotas - contagens), kind="stable")
            contagens[ordem[:faltam]] += 1
            posicoes = np.concatenate([rng.choice(g, k, replace=False) for g, k in zip(grupos, contagens)])
        else:
            raise ValueError("Método de amostragem desconhecido.")
    return df.iloc[np.sort(posicoes)].copy()


def frequencias(serie, k):
    valores = finitos(serie)
    if valores.empty:
        raise ValueError("A coluna precisa de pelo menos uma medida válida.")
    minimo, maximo = valores.min(), valores.max()
    if minimo == maximo:
        limites, superiores, contagens = [minimo], [maximo], [len(valores)]
    else:
        contagens, bordas = np.histogram(valores, bins=k)
        limites, superiores = bordas[:-1], bordas[1:]
    tabela = pd.DataFrame({"De": limites, "Até": superiores, "Frequência": contagens})
    tabela["Relativa (%)"] = tabela["Frequência"] * 100 / len(valores)
    tabela["Acumulada"] = tabela["Frequência"].cumsum()
    tabela["Acumulada (%)"] = tabela["Relativa (%)"].cumsum()
    return tabela


def descrever(serie):
    x = finitos(serie)
    resumo = {"Válidos": len(x), "Ausentes ou inválidos": len(serie) - len(x)}
    if x.empty:
        return resumo
    modas = x.mode()
    resumo.update(
        {
            "Média": x.mean(),
            "Mediana": x.median(),
            "Moda": ", ".join(f"{v:g}" for v in modas) if len(modas) < len(x) else "Sem moda distinta",
            "Mínimo": x.min(),
            "P10": x.quantile(0.1),
            "Q1": x.quantile(0.25),
            "Q3": x.quantile(0.75),
            "P90": x.quantile(0.9),
            "Máximo": x.max(),
            "Amplitude": x.max() - x.min(),
            "DP amostral": x.std(),
            "Variância": x.var(),
            "CV (%)": 100 * x.std() / x.mean() if x.mean() > 0 else np.nan,
        }
    )
    return resumo


def ic_media(serie, nivel):
    x = finitos(serie)
    if len(x) < 2:
        raise ValueError("O intervalo da média exige pelo menos duas observações válidas.")
    margem = stats.t.ppf((1 + nivel) / 2, len(x) - 1) * x.std() / math.sqrt(len(x))
    return {
        "N": len(x),
        "Média": x.mean(),
        "IC inferior": x.mean() - margem,
        "IC superior": x.mean() + margem,
    }


def ic_por_desenho(populacao, amostra, medida, desenho, nivel):
    """IC aproximado da média de uma população finita, para um sorteio em um estágio."""
    coluna = desenho["coluna"]
    if len(finitos(populacao[medida])) != len(populacao):
        raise ValueError("A estimativa por desenho requer uma medida completa na população de origem.")
    grupos = populacao.groupby(coluna, observed=True).size()
    blocos = amostra.groupby(coluna, observed=True)[medida]
    variancias, graus = [], []
    if desenho["método"] == "Por conglomerados":
        totais = blocos.sum()
        h, k = len(grupos), len(totais)
        fator = h / len(populacao)
        estimativa = fator * totais.mean()
        if k < h:
            if k < 2:
                raise ValueError("Sorteie dois ou mais conglomerados para estimar a variância entre eles.")
            variancias.append(fator**2 * (1 - k / h) * totais.var() / k)
            graus.append(k - 1)
    else:
        estimativa = 0.0
        for grupo, tamanho in grupos.items():
            if grupo not in blocos.groups:
                raise ValueError(
                    "A amostra precisa representar todos os estratos para estimar a média populacional."
                )
            x = blocos.get_group(grupo)
            peso = tamanho / len(populacao)
            estimativa += peso * x.mean()
            if len(x) < tamanho:
                if len(x) < 2:
                    raise ValueError(
                        "Cada estrato parcialmente amostrado precisa de duas observações para estimar o erro."
                    )
                variancias.append(peso**2 * (1 - len(x) / tamanho) * x.var() / len(x))
                graus.append(len(x) - 1)
    variancia = sum(variancias)
    margem = 0.0
    if variancia > 0:
        gl = variancia**2 / sum(v**2 / g for v, g in zip(variancias, graus))
        margem = stats.t.ppf((1 + nivel) / 2, gl) * math.sqrt(variancia)
    return {
        "N": len(amostra),
        "Média": estimativa,
        "IC inferior": estimativa - margem,
        "IC superior": estimativa + margem,
    }


def comparar(a, b, nivel, metodo, sigmas=None):
    if metodo == "t pareado":
        pares = (
            pd.concat([a.rename("a"), b.rename("b")], axis=1).replace([np.inf, -np.inf], np.nan).dropna()
        )
        a, b = pares["a"], pares["b"]
    else:
        a, b = finitos(a), finitos(b)
    if min(len(a), len(b)) < 2:
        raise ValueError(
            "São necessárias pelo menos duas observações válidas por grupo ou dois pares completos."
        )
    efeito = a.mean() - b.mean()
    if metodo == "Z com desvios populacionais conhecidos":
        if not sigmas or min(sigmas) <= 0:
            raise ValueError("Informe os dois desvios-padrão populacionais positivos.")
        erro = math.sqrt(sigmas[0] ** 2 / len(a) + sigmas[1] ** 2 / len(b))
        estatistica = efeito / erro
        p = 2 * stats.norm.sf(abs(estatistica))
        margem = stats.norm.ppf((1 + nivel) / 2) * erro
        baixo, alto = efeito - margem, efeito + margem
    else:
        pareado = metodo == "t pareado"
        if (a - b).std() == 0 if pareado else a.var() + b.var() == 0:
            raise ValueError("Sem variação para estimar a incerteza deste contraste.")
        teste = (
            stats.ttest_rel(a, b)
            if pareado
            else stats.ttest_ind(a, b, equal_var=metodo == "t com variâncias iguais")
        )
        estatistica, p = teste.statistic, teste.pvalue
        baixo, alto = teste.confidence_interval(confidence_level=nivel)
    return {
        "N A": len(a),
        "N B": len(b),
        "Média A": a.mean(),
        "Média B": b.mean(),
        "Diferença A − B": efeito,
        "IC inferior": baixo,
        "IC superior": alto,
        "Estatística": estatistica,
        "p": p,
    }


def pares_por_id(df, grupo, medida, unidade, a, b):
    selecao = df.loc[df[grupo].isin([a, b]), [unidade, grupo, medida]].dropna(subset=[unidade])
    if selecao.duplicated([unidade, grupo]).any():
        raise ValueError(
            "Há medidas repetidas para o mesmo identificador e grupo. Defina uma observação por condição."
        )
    pares = selecao.pivot(index=unidade, columns=grupo, values=medida).reindex(columns=[a, b])
    return pares[a], pares[b]
