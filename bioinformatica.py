import math
import numpy as np
import pandas as pd
from scipy.stats import binom
from statsmodels.stats.multitest import multipletests


def simular(cenario, n, semente):
    rng = np.random.default_rng(semente)
    valores = rng.uniform(size=n)
    if cenario == "Mistura com sinais":
        indice = rng.choice(n, n // 5, replace=False)
        valores[indice] = rng.beta(0.25, 1, len(indice))
    elif cenario == "Baixo poder (Quase lá)":
        indice = rng.choice(n, n // 6, replace=False)
        valores[indice] = rng.beta(0.68, 1.0, len(indice))
    elif cenario == "Lombada por correlação / modelo":
        indice = rng.choice(n, n // 5, replace=False)
        valores[indice] = np.clip(rng.normal(0.32, 0.035, len(indice)), 0.001, 0.999)
    elif cenario == "Valores discretos":
        valores = np.ceil(valores * 10) / 10
    return pd.DataFrame({"Hipótese": [f"H{i+1}" for i in range(n)], "p bruto": valores})


def ajustar(tabela, coluna, alfa, metodo):
    p = pd.to_numeric(tabela[coluna], errors="coerce")
    if p.empty or p.isna().any() or not p.between(0, 1).all():
        raise ValueError(
            "A família de testes precisa estar completa, com um p bruto entre 0 e 1 por linha. Confira valores ausentes e o separador decimal."
        )
    rejeita, ajustados, *_ = multipletests(p, alpha=alfa, method=metodo)
    return pd.DataFrame({"p bruto": p.to_numpy(), "p ajustado": ajustados, "Selecionada": rejeita})


def higher_criticism_tukey(p_valores, frac_max: float = 0.5) -> dict:
    """
    Calcula a estatística Higher Criticism (Crítica Maior de John Tukey / Donoho & Jin, 2004)
    e o teste exato da primeira classe para detectar sinal coletivo fraco quando o FDR zera.
    """
    p = np.asarray(p_valores, dtype=float)
    p = np.sort(p[np.isfinite(p) & (p >= 0.0) & (p <= 1.0)])
    m = p.size
    if m < 5:
        return {
            "hc_stat": 0.0,
            "p_hc_limiar": 0.05,
            "esperado_bin1": m * 0.05,
            "teto_95_bin1": int(binom.ppf(0.95, m, 0.05)) if m > 0 else 0,
            "observado_bin1": int(np.sum(p <= 0.05)),
            "excesso_bin1": False,
            "sinal_coletivo": False,
        }

    m0 = max(2, int(m * frac_max))
    ranks = np.arange(1, m0 + 1, dtype=float) / m
    p_sub = np.clip(p[:m0], 1.0 / (m * 10.0), 1.0 - 1e-12)
    z_scores = np.sqrt(m) * (ranks - p_sub) / np.sqrt(p_sub * (1.0 - p_sub))
    # Evitar instabilidade de 1 ou 2 outliers isolados exigindo i >= 2 para HC robusto
    idx_max = int(np.argmax(z_scores[1:]) + 1) if m0 > 2 else 0
    hc_stat = float(z_scores[idx_max])
    p_crit = float(p_sub[idx_max])

    # Teste binomial da primeira barra [0, 0.05] (exemplo clássico de Breheny et al., 2018)
    esperado_005 = m * 0.05
    teto_95_005 = int(binom.ppf(0.95, m, 0.05))
    obs_005 = int(np.sum(p <= 0.05))
    limiar_khmaladze = math.sqrt(2.0 * math.log(max(2.0, math.log(max(3.0, m))))) + 0.8

    return {
        "hc_stat": hc_stat,
        "p_hc_limiar": p_crit,
        "esperado_bin1": esperado_005,
        "teto_95_bin1": teto_95_005,
        "observado_bin1": obs_005,
        "excesso_bin1": obs_005 > teto_95_005,
        "sinal_coletivo": (obs_005 > teto_95_005) or (hc_stat > max(2.3, limiar_khmaladze)),
    }


def controle_qualidade_bonferroni(p_valores, k_classes: int = 20, alfa_global: float = 0.05) -> dict:
    """
    Implementa a linha de controle de qualidade de Bonferroni nas classes do histograma
    (Breheny et al., 2018): divide alfa_global por k_classes (ex.: 0.05 / 20 = 0.0025 -> 99,75%)
    e identifica 'lombadas' anômalas fora da primeira barra (classes 2..k).
    """
    p = np.asarray(p_valores, dtype=float)
    p = p[np.isfinite(p)]
    m = len(p)
    if m == 0 or k_classes < 2:
        return {"teto_bonferroni": 0, "confianca_pct": 99.75, "lombadas": [], "tem_lombada": False}

    alfa_por_barra = alfa_global / k_classes
    confianca_pct = (1.0 - alfa_por_barra) * 100.0
    teto_bonf = int(binom.ppf(1.0 - alfa_por_barra, m, 1.0 / k_classes))

    bordas = np.linspace(0.0, 1.0, k_classes + 1)
    contagens, _ = np.histogram(p, bins=bordas)

    lombadas = []
    # Ignora a classe 0 ([0, 1/k]), pois ali o excesso representa sinal biológico esperado
    for idx in range(1, k_classes):
        if int(contagens[idx]) > teto_bonf:
            lombadas.append(
                {
                    "classe": idx + 1,
                    "de": float(bordas[idx]),
                    "ate": float(bordas[idx + 1]),
                    "contagem": int(contagens[idx]),
                    "excesso": int(contagens[idx] - teto_bonf),
                }
            )

    return {
        "teto_bonferroni": teto_bonf,
        "confianca_pct": confianca_pct,
        "contagens": contagens,
        "bordas": bordas,
        "lombadas": lombadas,
        "tem_lombada": len(lombadas) > 0,
    }


def diagnosticar_histograma_p(p_valores, k_classes: int = 20) -> dict:
    """
    Diagnóstico integrado de Breheny, Stromberg & Lambert (2018):
    pi_0 de Storey, Higher Criticism de Tukey e Controle de Bonferroni para lombadas.
    """
    p = np.asarray(p_valores, dtype=float)
    p = p[np.isfinite(p)]
    if p.size == 0:
        return {
            "pi0": 1.0,
            "sinal_estimado_pct": 0.0,
            "perfil": "Indefinido",
            "interpretacao": "Sem valores de p válidos.",
            "hc": higher_criticism_tukey([]),
            "bonferroni": controle_qualidade_bonferroni([], k_classes),
        }

    pi0 = float(np.clip(2.0 * np.mean(p > 0.5), 0.0, 1.0))
    hc = higher_criticism_tukey(p)
    bonf = controle_qualidade_bonferroni(p, k_classes=k_classes)

    frac_esq = float(np.mean(p <= 0.05))
    frac_dir = float(np.mean(p >= 0.80))
    unicos_pct = len(np.unique(np.round(p, 6))) / max(1, len(p))

    if unicos_pct < 0.05 and len(p) >= 100:
        perfil = "Discreto / Escalonado"
        interp = "Picos discretos típicos de contagens baixas ou testes exatos; considere métodos adaptados."
    elif bonf["tem_lombada"]:
        faixas_txt = ", ".join(f"[{b['de']:.2f}; {b['ate']:.2f}]" for b in bonf["lombadas"][:3])
        perfil = "Lombada Intermediária / Direita"
        interp = (
            f"Barras fora da origem ({faixas_txt}) cruzaram o teto de Bonferroni ({bonf['confianca_pct']:.2f}%). "
            "Pode indicar violação de normalidade (teste Wilcoxon), lote residual ou blocos fortemente correlacionados (complexos proteicos) — use a Deconvolução de Lombadas abaixo!"
        )
    elif frac_esq > 0.08 and 0.14 <= frac_dir <= 0.26:
        perfil = "Regular com Sinal Biológico"
        interp = "Platô uniforme à direita combinado com pico à esquerda: boa calibração estatística com proteínas diferencialmente abundantes."
    elif hc["sinal_coletivo"] and frac_esq <= 0.10:
        perfil = "Sinal Sutil (Baixo Poder / Quase Lá)"
        interp = (
            f"Ladeira sutil detectada pela Crítica Maior de Tukey (HC = {hc['hc_stat']:.2f}; 1ª barra = {hc['observado_bin1']} > teto {hc['teto_95_bin1']}). "
            "Há resposta biológica genuína diluída por amostra pequena — resgate módulos co-regulados em Redes de Complexos!"
        )
    elif frac_dir > 0.28 and frac_esq < 0.04:
        perfil = "Conservador (Empurrado p/ Direita)"
        interp = "Excesso de p-valores próximos a 1 indica variância superestimada, covariáveis omitidas ou sobre-ajuste."
    elif frac_esq > 0.35 and pi0 < 0.45:
        perfil = "Anti-conservador Intenso"
        interp = "Fração massiva de p baixos: verifique se há efeito biológico global intenso ou efeito de lote não corrigido."
    else:
        perfil = "Uniforme (Compatível com Nula)"
        interp = "Distribuição compatível com o acaso uniforme em [0, 1], sem anomalias estruturais aparentes."

    return {
        "pi0": pi0,
        "sinal_estimado_pct": (1.0 - pi0) * 100.0,
        "perfil": perfil,
        "interpretacao": interp,
        "hc": hc,
        "bonferroni": bonf,
    }
