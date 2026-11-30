"""
Motor científico de Bioinformática Ômica e Proteômica Quantitativa (SIADE 3.0).
Baseado em:
- Välikangas, Suomi & Elo (2018) — Normalização em proteômica label-free (VSN, Mediana, Quantil, Loess)
- Zhu et al. (2021, BatchServer) & Nat. Commun. (2025) — Avaliação PCA/PVCA e correção de Batch Effect em proteínas
- Wang et al. (2025) & Gonidaki et al. (2026) — Imputação (KNN, 1/2 LOD, MinProb) e ComBat com proteção de covariável
- Smyth (2004) & Breheny et al. (2018) — Estatística t moderada (Empirical Bayes), Volcano Plot e diagnóstico de p-valores
"""
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.nonparametric.smoothers_lowess import lowess
from statsmodels.stats.multitest import multipletests


def _matriz_numerica(df: pd.DataFrame, medidas: list[str]) -> np.ndarray:
    return df[medidas].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)


def diagnosticar_ausentes(df: pd.DataFrame, medidas: list[str]) -> dict:
    """Analisa padrão de valores ausentes (MCAR/MAR vs. MNAR dependente de intensidade)."""
    X = _matriz_numerica(df, medidas)
    total_celulas = X.size
    total_na = int(np.isnan(X).sum())
    pct_na = (total_na / total_celulas * 100.0) if total_celulas else 0.0

    na_por_prot = np.isnan(X).mean(axis=0) * 100.0
    media_por_prot = np.nanmean(X, axis=0)

    validos = np.isfinite(media_por_prot) & (na_por_prot > 0)
    if validos.sum() >= 5 and np.unique(na_por_prot[validos]).size > 1:
        corr_mnar, p_mnar = stats.spearmanr(media_por_prot[validos], na_por_prot[validos])
    else:
        corr_mnar, p_mnar = 0.0, 1.0

    if corr_mnar < -0.22 and p_mnar < 0.05:
        padrao = "MNAR predominante (censura abaixo do LOD)"
    elif pct_na == 0:
        padrao = "Matriz completa (0% ausentes)"
    else:
        padrao = "MAR / MCAR ou misto"

    # CV mediano nas proteínas (convertendo de escala Log2 se valores típicos <= 40)
    escala_log2 = bool(np.nanmax(np.abs(X)) <= 45) if np.isfinite(X).any() else True
    if escala_log2:
        # CV geométrico aproximado a partir do DP em log2: sqrt(2^(ln(2)*s^2) - 1)
        s_prot = np.nanstd(X, axis=0, ddof=1)
        cvs = np.sqrt(np.maximum(0.0, np.exp((np.log(2) * s_prot) ** 2) - 1.0)) * 100.0
    else:
        cvs = (np.nanstd(X, axis=0, ddof=1) / np.where(media_por_prot > 0, media_por_prot, np.nan)) * 100.0

    tabela_prot = pd.DataFrame(
        {
            "Proteína / Variável": medidas,
            "Média Observada": media_por_prot,
            "Ausentes (%)": na_por_prot,
            "Completude (%)": 100.0 - na_por_prot,
            "CV Estimado (%)": cvs,
        }
    ).sort_values("Ausentes (%)", ascending=False)

    return {
        "pct_ausentes": pct_na,
        "total_ausentes": total_na,
        "corr_intensidade_na": float(corr_mnar),
        "p_mnar": float(p_mnar),
        "padrao": padrao,
        "cv_mediano": float(np.nanmedian(cvs)) if np.isfinite(cvs).any() else 0.0,
        "escala_log2": escala_log2,
        "tabela_proteinas": tabela_prot,
    }


def imputar_omica(
    df: pd.DataFrame,
    medidas: list[str],
    metodo: str = "KNN",
    k: int = 5,
    max_ausentes_pct: float = 50.0,
    semente: int = 42,
) -> tuple[pd.DataFrame, list[str], dict]:
    """
    Filtra variáveis com excesso de ausentes e imputa valores faltantes pelos métodos
    avaliados em Wang et al. (2025) e Gonidaki et al. (2026).
    """
    X_full = _matriz_numerica(df, medidas)
    pct_na_col = np.isnan(X_full).mean(axis=0) * 100.0
    manter_mask = (pct_na_col <= max_ausentes_pct) & (~np.all(np.isnan(X_full), axis=0))
    medidas_retidas = [m for m, ok in zip(medidas, manter_mask) if ok]
    if not medidas_retidas:
        raise ValueError("Nenhuma variável atendeu ao critério mínimo de completude selecionado.")

    X = X_full[:, manter_mask].copy()
    mascara_na = np.isnan(X)
    qtd_imputada = int(mascara_na.sum())
    escala_log2 = bool(np.nanmax(np.abs(X)) <= 45)

    if qtd_imputada > 0:
        if metodo == "1/2 LOD":
            mins = np.nanmin(X, axis=0)
            substitutos = (mins - 1.0) if escala_log2 else (mins / 2.0)
            inds = np.where(mascara_na)
            X[inds] = np.take(substitutos, inds[1])

        elif metodo == "Gaussiana (MinProb / Perseus)":
            rng = np.random.default_rng(semente)
            for i in range(X.shape[0]):
                faltam = mascara_na[i, :]
                if not faltam.any():
                    continue
                obs = X[i, ~faltam]
                mu = float(np.mean(obs)) if obs.size else float(np.nanmean(X))
                sd = float(np.std(obs, ddof=1)) if obs.size > 1 else float(np.nanstd(X))
                sd = sd if sd > 0 else 0.5
                X[i, faltam] = rng.normal(loc=mu - 1.8 * sd, scale=0.3 * sd, size=int(faltam.sum()))

        elif metodo == "KNN":
            # Padronização provisória por coluna para distâncias euclidianas equilibradas entre amostras
            medias_c = np.nanmean(X, axis=0)
            dps_c = np.nanstd(X, axis=0)
            dps_c = np.where(dps_c > 0, dps_c, 1.0)
            Z = (X - medias_c) / dps_c
            X_out = X.copy()
            n_amostras = X.shape[0]

            for i in range(n_amostras):
                cols_na = np.where(mascara_na[i])[0]
                if cols_na.size == 0:
                    continue
                obs_i = ~mascara_na[i]
                # Distância média quadrática nas coordenadas observadas em comum
                diff = Z - Z[i]
                comum = (~mascara_na) & obs_i[None, :]
                n_comum = comum.sum(axis=1)
                soma_q = np.where(comum, diff**2, 0.0).sum(axis=1)
                dist = np.where(n_comum > 0, np.sqrt(soma_q / np.maximum(1, n_comum)), np.inf)
                dist[i] = np.inf

                for col_j in cols_na:
                    candidatos = np.where((~mascara_na[:, col_j]) & np.isfinite(dist))[0]
                    if candidatos.size == 0:
                        X_out[i, col_j] = medias_c[col_j]
                    else:
                        viz_idx = candidatos[np.argsort(dist[candidatos])[:k]]
                        pesos = 1.0 / np.maximum(dist[viz_idx], 1e-6)
                        X_out[i, col_j] = float(np.average(X[viz_idx, col_j], weights=pesos))
            X = X_out

        elif metodo == "Mediana":
            meds = np.nanmedian(X, axis=0)
            inds = np.where(mascara_na)
            X[inds] = np.take(meds, inds[1])

        elif metodo == "Média":
            means = np.nanmean(X, axis=0)
            inds = np.where(mascara_na)
            X[inds] = np.take(means, inds[1])
        else:
            raise ValueError(f"Método de imputação desconhecido: {metodo}")

    colunas_meta = [c for c in df.columns if c not in medidas]
    novo_df = pd.concat(
        [
            df[colunas_meta].reset_index(drop=True),
            pd.DataFrame(X, columns=medidas_retidas),
        ],
        axis=1,
    )
    resumo = {
        "metodo_imputacao": metodo,
        "variaveis_iniciais": len(medidas),
        "variaveis_retidas": len(medidas_retidas),
        "variaveis_removidas": len(medidas) - len(medidas_retidas),
        "valores_imputados": qtd_imputada,
    }
    return novo_df, medidas_retidas, resumo


def normalizar_omica(
    df: pd.DataFrame,
    medidas: list[str],
    metodo: str = "VSN (Estabilização de Variância)",
    aplicar_log2: bool = False,
) -> pd.DataFrame:
    """
    Aplica normalização quantitativa entre amostras (linhas) ao longo das variáveis/proteínas (colunas),
    conforme Välikangas, Suomi & Elo (2018).
    """
    X = _matriz_numerica(df, medidas).copy()
    if X.shape[1] < 2:
        raise ValueError("A normalização requer ao menos 2 variáveis numéricas (proteínas/genes).")

    if aplicar_log2:
        min_pos = np.nanmin(X[X > 0]) if np.any(X > 0) else 1.0
        X = np.log2(np.maximum(X, min_pos * 0.5))

    if metodo == "Nenhuma (Apenas Log2)" or metodo == "Nenhuma":
        X_norm = X

    elif metodo == "Mediana Global":
        med_amostra = np.nanmedian(X, axis=1, keepdims=True)
        med_global = float(np.nanmedian(med_amostra))
        X_norm = X - med_amostra + med_global

    elif metodo == "Quantil":
        X_norm = X.copy()
        tem_na = np.isnan(X).any()
        if not tem_na:
            ordem = np.argsort(X, axis=1)
            ordenado = np.take_along_axis(X, ordem, axis=1)
            media_rank = np.mean(ordenado, axis=0)
            for i in range(X.shape[0]):
                X_norm[i, ordem[i]] = media_rank
        else:
            # Quantil tolerante a NaNs por interpolação de percentis
            grade = np.linspace(0, 1, X.shape[1])
            perfis = np.vstack(
                [np.nanquantile(X[i], grade) if np.isfinite(X[i]).any() else np.zeros_like(grade) for i in range(X.shape[0])]
            )
            alvo = np.nanmean(perfis, axis=0)
            for i in range(X.shape[0]):
                val = ~np.isnan(X[i])
                if val.sum() >= 2:
                    ranks = stats.rankdata(X[i, val], method="average")
                    u = (ranks - 1.0) / max(1, val.sum() - 1)
                    X_norm[i, val] = np.interp(u, grade, alvo)

    elif metodo == "VSN (Estabilização de Variância)":
        # Calibração afim robusta por amostra (mediana + MAD) seguida de arsinh / escala estabilizada
        med_i = np.nanmedian(X, axis=1, keepdims=True)
        mad_i = np.nanmedian(np.abs(X - med_i), axis=1, keepdims=True) * 1.4826
        mad_i = np.where(mad_i > 1e-6, mad_i, 1.0)
        med_ref = float(np.nanmedian(med_i))
        mad_ref = float(np.nanmedian(mad_i))
        z = (X - med_i) / mad_i
        # Suavização hiperbólica para estabilizar caudas de baixa intensidade
        X_norm = med_ref + mad_ref * np.arcsinh(z) / np.arcsinh(1.0)

    elif metodo == "Loess Local (M-A)":
        ref = np.nanmedian(X, axis=0)
        X_norm = X.copy()
        for i in range(X.shape[0]):
            val = np.isfinite(X[i]) & np.isfinite(ref)
            if val.sum() >= 6:
                A = 0.5 * (X[i, val] + ref[val])
                M = X[i, val] - ref[val]
                ajuste = lowess(M, A, frac=0.4, return_sorted=False)
                X_norm[i, val] = X[i, val] - ajuste
    else:
        raise ValueError(f"Método de normalização desconhecido: {metodo}")

    novo = df.copy()
    novo[medidas] = X_norm
    return novo


def calcular_pca(df: pd.DataFrame, medidas: list[str], n_comp: int = 3) -> tuple[pd.DataFrame, np.ndarray]:
    """Calcula PCA via SVD após imputação provisória pela mediana da coluna e padronização."""
    X = _matriz_numerica(df, medidas)
    if X.shape[0] < 3 or X.shape[1] < 2:
        raise ValueError("O PCA requer pelo menos 3 amostras e 2 variáveis numéricas.")

    meds = np.nanmedian(X, axis=0)
    inds = np.where(np.isnan(X))
    X_imp = X.copy()
    X_imp[inds] = np.take(meds, inds[1])

    X_cent = X_imp - X_imp.mean(axis=0, keepdims=True)
    sd = X_cent.std(axis=0, ddof=1, keepdims=True)
    X_std = X_cent / np.where(sd > 1e-8, sd, 1.0)

    U, S, _ = np.linalg.svd(X_std, full_matrices=False)
    k = min(n_comp, S.size)
    scores = U[:, :k] * S[:k]
    var_total = float(np.sum(S**2))
    var_exp = (S[:k] ** 2 / var_total * 100.0) if var_total > 0 else np.zeros(k)

    cols_pc = [f"PC{i+1}" for i in range(k)]
    pc_df = pd.DataFrame(scores, columns=cols_pc, index=df.index)
    return pc_df, var_exp


def _r2_fator_pcs(scores: np.ndarray, pesos_var: np.ndarray, categorias: pd.Series) -> float:
    """Estima % ponderada de variância explicada (PVCA simplificado) de um fator nos PCs."""
    mask = categorias.notna().to_numpy()
    if mask.sum() < 3:
        return 0.0
    S = scores[mask]
    grupos = categorias[mask].astype(str).to_numpy()
    unicos = np.unique(grupos)
    if unicos.size < 2:
        return 0.0

    pesos = pesos_var / max(1e-9, np.sum(pesos_var))
    r2_pond = 0.0
    for j in range(S.shape[1]):
        y = S[:, j]
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        if ss_tot <= 1e-12:
            continue
        ss_bet = sum(
            float(np.sum(grupos == g)) * float((y[grupos == g].mean() - y.mean()) ** 2)
            for g in unicos
        )
        r2_pond += pesos[j] * (ss_bet / ss_tot)
    return float(r2_pond * 100.0)


def avaliar_efeito_lote(
    df: pd.DataFrame,
    medidas: list[str],
    col_lote: str,
    col_grupo: str | None = None,
) -> dict:
    """Calcula PCA, variância explicada por Lote vs. Biologia (PVCA) e teste de confusão Lote×Grupo."""
    pc_df, var_exp = calcular_pca(df, medidas, n_comp=min(5, len(medidas), len(df) - 1))
    scores = pc_df.to_numpy()

    var_lote = _r2_fator_pcs(scores, var_exp, df[col_lote])
    var_bio = _r2_fator_pcs(scores, var_exp, df[col_grupo]) if col_grupo and col_grupo in df else 0.0

    # Índice de dispersão entre centróides dos lotes nos 2 primeiros PCs
    g_lote = df[col_lote].astype(str).to_numpy()
    centroides = np.vstack([scores[g_lote == b, :2].mean(axis=0) for b in np.unique(g_lote)])
    disp_entre = float(np.mean(np.linalg.norm(centroides - scores[:, :2].mean(axis=0), axis=1)))
    disp_total = float(np.mean(np.linalg.norm(scores[:, :2] - scores[:, :2].mean(axis=0), axis=1)))
    indice_sep_lote = disp_entre / max(disp_total, 1e-6)

    p_qui2 = np.nan
    confundido = False
    if col_grupo and col_grupo in df:
        tab_cont = pd.crosstab(df[col_lote], df[col_grupo])
        if tab_cont.shape[0] >= 2 and tab_cont.shape[1] >= 2:
            _, p_qui2, _, _ = stats.chi2_contingency(tab_cont)
            # Verifica se algum lote tem apenas 1 grupo biológico (confusão total) ou desbalanceamento forte
            confundido = bool((tab_cont == 0).any().any() or p_qui2 < 0.05)

    return {
        "pca_df": pc_df,
        "var_explicada": var_exp,
        "pvca_lote_pct": var_lote,
        "pvca_bio_pct": var_bio,
        "indice_lote": indice_sep_lote,
        "p_desbalanceamento": float(p_qui2) if np.isfinite(p_qui2) else None,
        "desbalanceado": confundido,
    }


def corrigir_efeito_lote(
    df: pd.DataFrame,
    medidas: list[str],
    col_lote: str,
    col_grupo: str | None = None,
    metodo: str = "ComBat (+Covariável Biológica)",
) -> pd.DataFrame:
    """
    Corrige efeito técnico de lote preservando o sinal biológico:
    - ComBat Paramétrico Empirical Bayes (Johnson, Li & Rabinovic, 2007) com ou sem covariável biológica;
    - Centragem pela Mediana do Lote;
    - Ratio-based Batch Correction (Nat. Commun., 2025).
    """
    X_raw = _matriz_numerica(df, medidas)
    if np.isnan(X_raw).all(axis=0).any():
        raise ValueError("Remova ou impute variáveis totalmente vazias antes de corrigir o efeito de lote.")

    # Imputação temporária apenas nas posições NaN para álgebra matricial, restaurando NaNs ao final se desejado
    mascara_na = np.isnan(X_raw)
    X = X_raw.copy()
    if mascara_na.any():
        meds = np.nanmedian(X, axis=0)
        inds = np.where(mascara_na)
        X[inds] = np.take(meds, inds[1])

    lotes = df[col_lote].astype(str).to_numpy()
    nomes_lotes = list(dict.fromkeys(lotes))
    if len(nomes_lotes) < 2:
        raise ValueError("A coluna de lote precisa ter ao menos 2 lotes distintos.")
    for b in nomes_lotes:
        if np.sum(lotes == b) < 2:
            raise ValueError(f"O lote '{b}' possui menos de 2 amostras; cada lote requer ao menos 2 amostras.")

    if metodo == "Centragem por Mediana do Lote":
        med_global = np.median(X, axis=0, keepdims=True)
        X_corr = X.copy()
        for b in nomes_lotes:
            idx = lotes == b
            X_corr[idx] = X[idx] - np.median(X[idx], axis=0, keepdims=True) + med_global

    elif metodo == "Ratio por Lote":
        media_global = np.mean(X, axis=0, keepdims=True)
        X_corr = X.copy()
        for b in nomes_lotes:
            idx = lotes == b
            m_b = np.mean(X[idx], axis=0, keepdims=True)
            X_corr[idx] = X[idx] * (media_global / np.where(np.abs(m_b) > 1e-8, m_b, 1.0))

    elif metodo in ("ComBat (+Covariável Biológica)", "ComBat Sem Covariável"):
        n_samples, n_genes = X.shape
        n_batches = len(nomes_lotes)

        # Matriz indicadora de lotes B (n_samples x n_batches)
        B = np.column_stack([(lotes == b).astype(float) for b in nomes_lotes])
        n_por_lote = B.sum(axis=0)

        # Matriz de covariáveis biológicas X_bio (sem intercepto para identificabilidade junto a B)
        usar_cov = (metodo == "ComBat (+Covariável Biológica)") and (col_grupo is not None) and (col_grupo in df)
        if usar_cov and df[col_grupo].nunique(dropna=True) >= 2:
            dummies_df = pd.get_dummies(df[col_grupo].astype(str), drop_first=True, dtype=float)
            X_bio = dummies_df.to_numpy()
            design = np.hstack([B, X_bio])
        else:
            X_bio = np.zeros((n_samples, 0))
            design = B

        # 1. Ajuste linear conjunto: Y = B * alpha_b + X_bio * beta
        coef, _, _, _ = np.linalg.lstsq(design, X, rcond=None)
        alpha_lotes = coef[:n_batches, :]  # (n_batches x n_genes)
        beta_bio = coef[n_batches:, :]     # (n_cov x n_genes)

        # Média global ponderada pelo tamanho dos lotes e sinal biológico preservado
        pesos_lote = (n_por_lote / n_samples)[:, None]
        grand_mean = np.sum(pesos_lote * alpha_lotes, axis=0, keepdims=True)  # (1 x n_genes)
        sinal_bio = X_bio @ beta_bio if X_bio.shape[1] > 0 else np.zeros_like(X)

        pred_completo = design @ coef
        var_pooled = np.sum((X - pred_completo) ** 2, axis=0, keepdims=True) / max(1, n_samples - design.shape[1])
        sd_pooled = np.sqrt(np.maximum(var_pooled, 1e-8))

        # 2. Dados padronizados Z (removendo média geral e preservando/isolando covariável biológica)
        Z = (X - grand_mean - sinal_bio) / sd_pooled

        # 3. Estimativas amostrais de locação (gamma_hat) e escala (delta_hat^2) por lote
        gamma_hat = (B.T @ Z) / n_por_lote[:, None]  # (n_batches x n_genes)
        delta_hat = np.zeros((n_batches, n_genes))
        for i_b, b in enumerate(nomes_lotes):
            z_b = Z[lotes == b, :]
            delta_hat[i_b, :] = np.var(z_b, axis=0, ddof=1)
        delta_hat = np.maximum(delta_hat, 1e-6)

        # 4. Hiperparâmetros Empirical Bayes (Método dos Momentos de Johnson et al., 2007)
        gamma_bar = np.mean(gamma_hat, axis=1)
        tau_sq = np.maximum(np.var(gamma_hat, axis=1, ddof=1), 1e-6)

        m_delta = np.mean(delta_hat, axis=1)
        s2_delta = np.maximum(np.var(delta_hat, axis=1, ddof=1), 1e-6)
        aprior = (2.0 * s2_delta + m_delta**2) / s2_delta
        bprior = (m_delta * s2_delta + m_delta**3) / s2_delta

        # 5. Solução iterativa EB para gamma* e delta*^2 em cada lote
        gamma_star = np.zeros_like(gamma_hat)
        delta_star = np.zeros_like(delta_hat)

        for i_b, b in enumerate(nomes_lotes):
            z_b = Z[lotes == b, :]
            n_i = z_b.shape[0]
            g_old = gamma_hat[i_b, :].copy()
            d_old = delta_hat[i_b, :].copy()

            for _ in range(30):
                # Posterior média normal para gamma*
                g_new = (n_i * tau_sq[i_b] * gamma_hat[i_b, :] + d_old * gamma_bar[i_b]) / (
                    n_i * tau_sq[i_b] + d_old
                )
                # Posterior inversa-gama para delta*^2
                soma_sq = np.sum((z_b - g_new[None, :]) ** 2, axis=0)
                d_new = (bprior[i_b] + 0.5 * soma_sq) / (n_i / 2.0 + aprior[i_b] - 1.0)
                d_new = np.maximum(d_new, 1e-6)
                if max(np.max(np.abs(g_new - g_old)), np.max(np.abs(d_new - d_old))) < 1e-5:
                    g_old, d_old = g_new, d_new
                    break
                g_old, d_old = g_new, d_new

            gamma_star[i_b, :] = g_old
            delta_star[i_b, :] = d_old

        # 6. Reconstrução dos dados ajustados re-injetando grand_mean e o sinal biológico X_bio * beta_bio
        Z_adj = np.zeros_like(Z)
        for i_b, b in enumerate(nomes_lotes):
            idx = lotes == b
            Z_adj[idx, :] = (Z[idx, :] - gamma_star[i_b, :][None, :]) / np.sqrt(delta_star[i_b, :])[None, :]

        X_corr = Z_adj * sd_pooled + grand_mean + sinal_bio
    else:
        raise ValueError(f"Método de correção de lote desconhecido: {metodo}")

    if mascara_na.any():
        X_corr[mascara_na] = np.nan

    novo = df.copy()
    novo[medidas] = X_corr
    return novo


def abundancia_diferencial(
    df: pd.DataFrame,
    medidas: list[str],
    col_grupo: str,
    grupo_a: str,
    grupo_b: str,
    metodo_teste: str = "Moderado (Empirical Bayes / Limma)",
    metodo_ajuste: str = "fdr_bh",
    alfa: float = 0.05,
    fc_limiar: float = 0.58,
    col_bloco: str | None = None,
) -> pd.DataFrame:
    """
    Executa análise de abundância/expressão diferencial em lote para todas as variáveis numéricas
    (proteínas/genes), com suporte opcional a desenho pareado por Doador/Bloco (Donor-Paired DEA).
    """
    if col_bloco and col_bloco in df.columns:
        df_a = (
            df.loc[df[col_grupo] == grupo_a, [col_bloco, *medidas]]
            .dropna(subset=[col_bloco])
            .copy()
        )
        df_b = (
            df.loc[df[col_grupo] == grupo_b, [col_bloco, *medidas]]
            .dropna(subset=[col_bloco])
            .copy()
        )
        df_a[medidas] = df_a[medidas].apply(pd.to_numeric, errors="coerce")
        df_b[medidas] = df_b[medidas].apply(pd.to_numeric, errors="coerce")
        grp_a = df_a.groupby(df_a[col_bloco].astype(str))[medidas].mean()
        grp_b = df_b.groupby(df_b[col_bloco].astype(str))[medidas].mean()
        comuns = grp_a.index.intersection(grp_b.index)
        if len(comuns) < 3:
            raise ValueError(
                f"O pareamento por '{col_bloco}' exige ao menos 3 doadores/blocos presentes em ambos os estados ({len(comuns)} encontrados)."
            )
        Xa_full = grp_a.loc[comuns].to_numpy(dtype=float)
        Xb_full = grp_b.loc[comuns].to_numpy(dtype=float)
        par_ok = np.isfinite(Xa_full) & np.isfinite(Xb_full)
        n_pares_col = np.sum(par_ok, axis=0)
        validas = n_pares_col >= 3
        if not np.any(validas):
            raise ValueError("Nenhuma variável possui pelo menos 3 pares completos entre os grupos selecionados.")

        nomes_val = [m for m, ok in zip(medidas, validas) if ok]
        Xa = np.where(par_ok[:, validas], Xa_full[:, validas], np.nan)
        Xb = np.where(par_ok[:, validas], Xb_full[:, validas], np.nan)
        n_d = n_pares_col[validas].astype(float)
        ma = np.nanmean(Xa, axis=0)
        mb = np.nanmean(Xb, axis=0)
        escala_log2 = bool(np.nanmax(np.abs(np.concatenate([ma, mb]))) <= 45)
        D = (Xa - Xb) if escala_log2 else np.log2(np.maximum(Xa, 1e-9) / np.maximum(Xb, 1e-9))
        log2_fc = np.nanmean(D, axis=0)
        vd = np.nanvar(D, axis=0, ddof=1)
        gl_p = np.maximum(1.0, n_d - 1.0)

        if metodo_teste == "Moderado (Empirical Bayes / Limma)":
            s2_pos = vd[vd > 1e-10]
            s0_sq = float(np.median(s2_pos)) if s2_pos.size else 1e-4
            if s2_pos.size >= 5:
                z_var = np.log(s2_pos)
                disp = max(float(np.var(z_var, ddof=1)) - float(np.mean(2.0 / gl_p[vd > 1e-10])), 0.05)
                d0 = float(np.clip(2.0 / disp, 2.0, 25.0))
            else:
                d0 = 4.0
            s2_mod = (d0 * s0_sq + gl_p * vd) / (d0 + gl_p)
            erro = np.sqrt(s2_mod / n_d)
            t_stat = log2_fc / np.where(erro > 1e-12, erro, np.nan)
            p_bruto = 2.0 * stats.t.sf(np.abs(t_stat), df=d0 + gl_p)
        elif metodo_teste == "Wilcoxon / Mann-Whitney (Não-paramétrico)":
            t_stat = np.zeros(len(nomes_val))
            p_bruto = np.ones(len(nomes_val))
            for j in range(len(nomes_val)):
                dj = D[np.isfinite(D[:, j]), j]
                dj_nz = dj[np.abs(dj) > 1e-12]
                if dj_nz.size < 3:
                    t_stat[j], p_bruto[j] = 0.0, 1.0
                else:
                    res_w = stats.wilcoxon(dj_nz, alternative="two-sided")
                    sinal = 1.0 if np.median(dj_nz) >= 0 else -1.0
                    t_stat[j] = sinal * abs(stats.norm.isf(min(0.4999, max(1e-15, res_w.pvalue / 2.0))))
                    p_bruto[j] = float(res_w.pvalue)
        else:  # t Pareado intra-doador
            erro = np.sqrt(vd / n_d)
            t_stat = log2_fc / np.where(erro > 1e-12, erro, np.nan)
            p_bruto = 2.0 * stats.t.sf(np.abs(t_stat), df=gl_p)

        p_bruto = np.clip(np.nan_to_num(p_bruto, nan=1.0), 1e-300, 1.0)
        rejeita, p_adj, *_ = multipletests(p_bruto, alpha=alfa, method=metodo_ajuste)
        p_adj = np.clip(p_adj, 1e-300, 1.0)
        status = np.where(
            rejeita & (log2_fc >= fc_limiar),
            f"Aumentada em {grupo_a}",
            np.where(rejeita & (log2_fc <= -fc_limiar), f"Reduzida em {grupo_a}", "Não significativa"),
        )
        return (
            pd.DataFrame(
                {
                    "Teste": nomes_val,
                    f"Média {grupo_a}": ma,
                    f"Média {grupo_b}": mb,
                    "Log2 FC": log2_fc,
                    "Estatística t": t_stat,
                    "p bruto": p_bruto,
                    "p ajustado": p_adj,
                    "-Log10(p ajustado)": -np.log10(p_adj),
                    "Selecionada": rejeita & (np.abs(log2_fc) >= fc_limiar),
                    "Regulação": status,
                }
            )
            .sort_values("p ajustado", ascending=True)
            .reset_index(drop=True)
        )

    sub_a = df.loc[df[col_grupo] == grupo_a, medidas].apply(pd.to_numeric, errors="coerce")
    sub_b = df.loc[df[col_grupo] == grupo_b, medidas].apply(pd.to_numeric, errors="coerce")

    Xa = sub_a.to_numpy(dtype=float)
    Xb = sub_b.to_numpy(dtype=float)

    na_cnt = np.sum(np.isfinite(Xa), axis=0)
    nb_cnt = np.sum(np.isfinite(Xb), axis=0)
    validas = (na_cnt >= 2) & (nb_cnt >= 2)
    if not np.any(validas):
        raise ValueError("Cada grupo precisa de pelo menos 2 observações válidas nas variáveis analisadas.")

    nomes_val = [m for m, ok in zip(medidas, validas) if ok]
    Xa = Xa[:, validas]
    Xb = Xb[:, validas]
    na = na_cnt[validas].astype(float)
    nb = nb_cnt[validas].astype(float)

    ma = np.nanmean(Xa, axis=0)
    mb = np.nanmean(Xb, axis=0)

    # Se os dados estiverem em escala linear positiva grande (>50), calcula Log2(ma/mb); caso contrário ma - mb
    escala_log2 = bool(np.nanmax(np.abs(np.concatenate([ma, mb]))) <= 45)
    if escala_log2:
        log2_fc = ma - mb
    else:
        log2_fc = np.log2(np.maximum(ma, 1e-9) / np.maximum(mb, 1e-9))

    va = np.nanvar(Xa, axis=0, ddof=1)
    vb = np.nanvar(Xb, axis=0, ddof=1)
    gl_ord = na + nb - 2.0
    s2_pool = ((na - 1.0) * va + (nb - 1.0) * vb) / np.maximum(1.0, gl_ord)

    if metodo_teste == "Moderado (Empirical Bayes / Limma)":
        s2_pos = s2_pool[s2_pool > 1e-10]
        s0_sq = float(np.median(s2_pos)) if s2_pos.size else 1e-4
        # Graus de liberdade a priori estimados pela dispersão das log-variâncias (Smyth, 2004)
        if s2_pos.size >= 5:
            z_var = np.log(s2_pos)
            disp = max(float(np.var(z_var, ddof=1)) - float(np.mean(2.0 / np.maximum(gl_ord[s2_pool > 1e-10], 1.0))), 0.05)
            d0 = float(np.clip(2.0 / disp, 2.0, 25.0))
        else:
            d0 = 4.0
        s2_mod = (d0 * s0_sq + gl_ord * s2_pool) / (d0 + gl_ord)
        erro = np.sqrt(s2_mod * (1.0 / na + 1.0 / nb))
        t_stat = (ma - mb) / np.where(erro > 1e-12, erro, np.nan)
        p_bruto = 2.0 * stats.t.sf(np.abs(t_stat), df=d0 + gl_ord)

    elif metodo_teste == "t de Student":
        erro = np.sqrt(s2_pool * (1.0 / na + 1.0 / nb))
        t_stat = (ma - mb) / np.where(erro > 1e-12, erro, np.nan)
        p_bruto = 2.0 * stats.t.sf(np.abs(t_stat), df=gl_ord)

    elif metodo_teste == "Wilcoxon / Mann-Whitney (Não-paramétrico)":
        t_stat = np.zeros(len(nomes_val))
        p_bruto = np.ones(len(nomes_val))
        for j in range(len(nomes_val)):
            va_j = Xa[np.isfinite(Xa[:, j]), j]
            vb_j = Xb[np.isfinite(Xb[:, j]), j]
            if np.all(va_j == vb_j[0]) and np.all(vb_j == vb_j[0]):
                t_stat[j], p_bruto[j] = 0.0, 1.0
            else:
                u_val, p_val = stats.mannwhitneyu(va_j, vb_j, alternative="two-sided")
                # Estatística padronizada aproximada Z de Mann-Whitney com sinal da mediana
                mu_u = len(va_j) * len(vb_j) / 2.0
                sd_u = np.sqrt(len(va_j) * len(vb_j) * (len(va_j) + len(vb_j) + 1.0) / 12.0)
                t_stat[j] = (u_val - mu_u) / max(sd_u, 1e-9)
                p_bruto[j] = p_val

    else:  # Welch independente
        erro = np.sqrt(va / na + vb / nb)
        t_stat = (ma - mb) / np.where(erro > 1e-12, erro, np.nan)
        num_gl = (va / na + vb / nb) ** 2
        den_gl = (va / na) ** 2 / np.maximum(1.0, na - 1.0) + (vb / nb) ** 2 / np.maximum(1.0, nb - 1.0)
        gl_welch = num_gl / np.where(den_gl > 1e-12, den_gl, 1.0)
        p_bruto = 2.0 * stats.t.sf(np.abs(t_stat), df=gl_welch)

    p_bruto = np.nan_to_num(p_bruto, nan=1.0)
    p_bruto = np.clip(p_bruto, 1e-300, 1.0)
    rejeita, p_adj, *_ = multipletests(p_bruto, alpha=alfa, method=metodo_ajuste)
    p_adj = np.clip(p_adj, 1e-300, 1.0)

    status = np.where(
        rejeita & (log2_fc >= fc_limiar),
        f"Aumentada em {grupo_a}",
        np.where(
            rejeita & (log2_fc <= -fc_limiar),
            f"Reduzida em {grupo_a}",
            "Não significativa",
        ),
    )

    res = pd.DataFrame(
        {
            "Teste": nomes_val,
            f"Média {grupo_a}": ma,
            f"Média {grupo_b}": mb,
            "Log2 FC": log2_fc,
            "Estatística t": t_stat,
            "p bruto": p_bruto,
            "p ajustado": p_adj,
            "-Log10(p ajustado)": -np.log10(p_adj),
            "Selecionada": rejeita & (np.abs(log2_fc) >= fc_limiar),
            "Regulação": status,
        }
    ).sort_values("p ajustado", ascending=True).reset_index(drop=True)
    return res


def envelope_permutacao_p(
    df: pd.DataFrame,
    medidas: list[str],
    col_grupo: str,
    grupo_a: str,
    grupo_b: str,
    k_classes: int = 20,
    n_perm: int = 150,
    semente: int = 42,
) -> dict:
    """
    Calcula o envelope de permutação de rótulos de amostra (preservando a correlação intrínseca
    entre proteínas nas colunas, conforme Breheny et al., 2018).
    Verifica também se o número de combinações distintas C(nA+nB, nA) >= 100.
    """
    import math

    sub = df.loc[df[col_grupo].isin([grupo_a, grupo_b])].copy()
    rotulos = (sub[col_grupo] == grupo_a).to_numpy()
    na = int(np.sum(rotulos))
    nb = int(len(rotulos) - na)
    n_tot = na + nb

    comb_possiveis = math.comb(n_tot, na) if (na > 0 and nb > 0 and n_tot <= 60) else (10**9 if na > 0 and nb > 0 else 0)
    if comb_possiveis < 100:
        return {
            "viavel": False,
            "combinacoes": comb_possiveis,
            "motivo": (
                f"Amostra pequena ({na} vs {nb} → apenas {comb_possiveis} combinações únicas; mínimo exigido = 100 "
                "para estimar o percentil 95%/99% sem repetição)."
            ),
        }

    X = sub[medidas].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    # Preenchimento rápido pela mediana da coluna apenas para cálculo vetorizado de permutações
    meds = np.nanmedian(X, axis=0)
    inds = np.where(np.isnan(X))
    if inds[0].size:
        X = X.copy()
        X[inds] = np.take(meds, inds[1])

    rng = np.random.default_rng(semente)
    bordas = np.linspace(0.0, 1.0, k_classes + 1)
    hist_perms = np.zeros((n_perm, k_classes), dtype=float)
    gl = max(1.0, float(n_tot - 2))

    for p_idx in range(n_perm):
        perm_mask = rng.permutation(rotulos)
        Xa = X[perm_mask]
        Xb = X[~perm_mask]
        ma = Xa.mean(axis=0)
        mb = Xb.mean(axis=0)
        va = Xa.var(axis=0, ddof=1)
        vb = Xb.var(axis=0, ddof=1)
        s2 = ((na - 1) * va + (nb - 1) * vb) / gl
        ep = np.sqrt(np.maximum(s2 * (1.0 / na + 1.0 / nb), 1e-12))
        t_vals = (ma - mb) / ep
        p_vals = 2.0 * stats.t.sf(np.abs(t_vals), df=gl)
        hist_perms[p_idx], _ = np.histogram(p_vals, bins=bordas)

    teto_95_perm = np.percentile(hist_perms, 97.5, axis=0)
    piso_95_perm = np.percentile(hist_perms, 2.5, axis=0)
    teto_bonf_perm = float(np.percentile(np.max(hist_perms[:, 1:], axis=1), 95.0))

    return {
        "viavel": True,
        "combinacoes": comb_possiveis,
        "piso_95": piso_95_perm,
        "teto_95": teto_95_perm,
        "teto_global_corrigido": teto_bonf_perm,
    }
