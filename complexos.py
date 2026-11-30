"""
Motor de Redes de Co-Abundância, Descoberta de Complexos Multiproteicos e Deconvolução de Lombadas.
Implementa:
- Correlação par-a-par vetorizada: Biweight Midcorrelation (Bicor / WGCNA), Pearson e Spearman + BH-FDR
- Detecção de comunidades densas: Louvain (NetworkX) e Markov Cluster Algorithm (MCL vetorizado)
- Cruzamento (Overlay) com interações físicas conhecidas (STRING / BioGRID) e cálculo de Novelty Score
- Engenharia reversa / deconvolução de faixas e lombadas do histograma de p-valores (Breheny et al., 2018)
- Visualizador interativo HTML5 Canvas autocontido (arestas sólidas = conhecidas, tracejadas = novas)
"""
import csv
from io import StringIO
import json

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def _bicor_matriz(X: np.ndarray) -> np.ndarray:
    """Calcula matriz de Biweight Midcorrelation (Langfelder & Horvath, WGCNA) entre colunas de X."""
    med = np.nanmedian(X, axis=0, keepdims=True)
    mad = np.nanmedian(np.abs(X - med), axis=0, keepdims=True)
    # Fallback seguro para colunas com MAD nulo
    zero_mad = (mad <= 1e-12) | ~np.isfinite(mad)
    denom = np.where(zero_mad, 1.0, 9.0 * mad)
    u = (X - med) / denom
    pesos = np.where((np.abs(u) < 1.0) & (~zero_mad), (1.0 - u**2) ** 2, 0.0)
    pesos = np.where(np.isfinite(X), pesos, 0.0)

    X_cent = np.where(np.isfinite(X), X - med, 0.0)
    num = pesos * X_cent
    norma = np.sqrt(np.sum(num**2, axis=0, keepdims=True))

    # Colunas onde MAD era zero usam padronização de Pearson comum
    if np.any(zero_mad):
        xc_p = np.nan_to_num(X - np.nanmean(X, axis=0, keepdims=True), nan=0.0)
        n_p = np.sqrt(np.sum(xc_p**2, axis=0, keepdims=True))
        num = np.where(zero_mad, xc_p, num)
        norma = np.where(zero_mad, n_p, norma)

    Z = num / np.where(norma > 1e-12, norma, 1.0)
    R = Z.T @ Z
    np.fill_diagonal(R, 1.0)
    return np.clip(R, -1.0, 1.0)


def construir_rede_coabundancia(
    df: pd.DataFrame,
    medidas: list[str],
    metodo_corr: str = "Biweight Midcorrelation (Bicor)",
    escopo: str = "Resíduos intra-grupo (Remove efeito médio de condição)",
    col_grupo: str | None = None,
    condicao_alvo: str | None = None,
    r_minimo: float = 0.65,
    fdr_maximo: float = 0.05,
    apenas_positivas: bool = True,
) -> tuple[nx.Graph, pd.DataFrame, dict]:
    """
    Constrói grafo não-direcionado de co-abundância proteica filtrado por |r| e BH-FDR.
    """
    if escopo == "Apenas na condição selecionada" and col_grupo and condicao_alvo is not None:
        sub_df = df.loc[df[col_grupo] == condicao_alvo, medidas].copy()
    else:
        sub_df = df[medidas].copy()

    X = sub_df.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    n_amostras, n_prot = X.shape
    if n_amostras < 4 or n_prot < 3:
        raise ValueError("A construção da rede requer ao menos 4 amostras na seleção e 3 proteínas/variáveis.")

    # Preencher eventuais NaNs residuais pela mediana da proteína
    if np.isnan(X).any():
        meds = np.nanmedian(X, axis=0)
        inds = np.where(np.isnan(X))
        X = X.copy()
        X[inds] = np.take(meds, inds[1])

    gl_perdidos = 2
    if escopo.startswith("Resíduos intra-grupo") and col_grupo and col_grupo in df:
        grupos_arr = df.loc[sub_df.index, col_grupo].astype(str).to_numpy()
        unicos_g = np.unique(grupos_arr)
        if 1 < unicos_g.size < n_amostras - 2:
            X = X.copy()
            for g in unicos_g:
                idx = grupos_arr == g
                X[idx] -= X[idx].mean(axis=0, keepdims=True)
            gl_perdidos = 1 + unicos_g.size

    if metodo_corr.startswith("Biweight"):
        R = _bicor_matriz(X)
    elif metodo_corr == "Spearman":
        R, _ = stats.spearmanr(X, axis=0)
        R = np.atleast_2d(R)
    else:
        R = np.corrcoef(X, rowvar=False)

    R = np.nan_to_num(R, nan=0.0)
    np.fill_diagonal(R, 1.0)

    i_idx, j_idx = np.triu_indices(n_prot, k=1)
    r_vals = R[i_idx, j_idx]
    gl = max(2.0, float(n_amostras - gl_perdidos))
    t_vals = r_vals * np.sqrt(gl / np.maximum(1.0 - r_vals**2, 1e-12))
    p_brutos = np.clip(2.0 * stats.t.sf(np.abs(t_vals), df=gl), 1e-300, 1.0)
    _, p_fdr, *_ = multipletests(p_brutos, alpha=fdr_maximo, method="fdr_bh")

    if apenas_positivas:
        mask_ok = (r_vals >= r_minimo) & (p_fdr <= fdr_maximo)
    else:
        mask_ok = (np.abs(r_vals) >= r_minimo) & (p_fdr <= fdr_maximo)

    arestas_df = pd.DataFrame(
        {
            "Proteína A": [medidas[k] for k in i_idx[mask_ok]],
            "Proteína B": [medidas[k] for k in j_idx[mask_ok]],
            "Correlação (r)": r_vals[mask_ok],
            "|r|": np.abs(r_vals[mask_ok]),
            "p bruto": p_brutos[mask_ok],
            "FDR (BH)": p_fdr[mask_ok],
        }
    ).sort_values("|r|", ascending=False).reset_index(drop=True)

    G = nx.Graph()
    for _, linha in arestas_df.iterrows():
        G.add_edge(
            linha["Proteína A"],
            linha["Proteína B"],
            r=float(linha["Correlação (r)"]),
            peso_abs=float(linha["|r|"]),
            fdr=float(linha["FDR (BH)"]),
        )

    info = {
        "n_amostras_usadas": n_amostras,
        "pares_totais": len(r_vals),
        "arestas_retidas": len(arestas_df),
        "nos_conectados": G.number_of_nodes(),
        "aviso_poucas_amostras": n_amostras < 8,
    }
    return G, arestas_df, info


def _mcl_clustering(G: nx.Graph, inflacao: float = 2.0, max_iter: int = 35) -> list[set[str]]:
    """Implementação matricial exata do Markov Cluster Algorithm (MCL — Van Dongen) p/ complexos proteicos."""
    nos = list(G.nodes())
    n = len(nos)
    if n == 0:
        return []

    A = nx.to_numpy_array(G, nodelist=nos, weight="peso_abs", dtype=float)
    # Auto-laços estabilizam atratores no MCL
    np.fill_diagonal(A, np.maximum(np.max(A, axis=0), 1.0))
    M = A / np.maximum(A.sum(axis=0, keepdims=True), 1e-12)

    for _ in range(max_iter):
        M_ant = M.copy()
        # Expansão (potência 2)
        M = M @ M
        # Inflação (potência elemento a elemento + renormalização de coluna)
        M = np.power(np.maximum(M, 0.0), inflacao)
        M[M < 1e-5] = 0.0
        soma_col = M.sum(axis=0, keepdims=True)
        M = M / np.where(soma_col > 1e-12, soma_col, 1.0)
        if np.allclose(M, M_ant, atol=1e-4):
            break

    # Interpretar atratores conectando j -> i quando M[i, j] > 0.05
    H = nx.Graph()
    H.add_nodes_from(range(n))
    linhas, cols = np.where(M > 0.05)
    for r_i, c_j in zip(linhas, cols):
        if r_i != c_j:
            H.add_edge(int(r_i), int(c_j))

    return [{nos[idx] for idx in comp} for comp in nx.connected_components(H)]


def detectar_comunidades(
    G: nx.Graph,
    metodo: str = "Louvain",
    resolucao: float = 1.1,
    inflacao_mcl: float = 2.0,
    tamanho_minimo: int = 3,
) -> list[list[str]]:
    if G.number_of_nodes() == 0:
        return []

    if metodo.startswith("MCL"):
        brutas = _mcl_clustering(G, inflacao=inflacao_mcl)
    else:
        brutas = nx.community.louvain_communities(
            G, weight="peso_abs", resolution=resolucao, seed=42
        )

    filtradas = [sorted(c) for c in brutas if len(c) >= tamanho_minimo]
    filtradas.sort(key=len, reverse=True)
    return filtradas


COMPARTIMENTOS_NEUTROFILO = {
    "Complexo NADPH Oxidase (Burst Oxidativo)": {"CYBB", "CYBA", "NCF1", "NCF2", "NCF4", "RAC1", "RAC2"},
    "Grânulo Azurófilo / Primário & NETose": {"MPO", "ELANE", "CTSG", "PRTN3", "AZU1", "BPI", "DEFA1", "DEFA3", "DEFA4", "PADI4", "SRGN"},
    "Grânulo Específico / Secundário (Defesa)": {"LTF", "LCN2", "NGAL", "CAMP", "OLFM4", "CEACAM8", "CHI3L1", "CYB5R4"},
    "Grânulo de Gelatinase / Terciário": {"MMP9", "MMP8", "ARG1", "CRISP3", "TIMP2"},
    "Citoesqueleto, Priming & Exocitose (NPRG)": {"COTL1", "SCIN", "CLIC1", "RAB27A", "LCP1", "CORO1A", "ACTB", "VASP", "S100A8", "S100A9"},
    "Proteassoma Core 20S": {"PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMB1", "PSMB2", "PSMB5"},
    "Inflamassoma NLRP3": {"NLRP3", "PYCARD", "CASP1", "IL1B", "GSDMD"},
}


def classificar_compartimento_neutrofilo(membros: list[str]) -> str:
    """Identifica o compartimento subcelular / grânulo predominante de um cluster de proteínas em neutrófilos."""
    conj = {m.strip().upper() for m in membros}
    hits = []
    for nome_comp, genes_ref in COMPARTIMENTOS_NEUTROFILO.items():
        inter = len(conj & genes_ref)
        if inter > 0:
            hits.append((inter, nome_comp))
    if not hits:
        return "Módulo Não Catalogado / Candidato De Novo"
    hits.sort(key=lambda x: x[0], reverse=True)
    if len(hits) >= 2 and hits[1][0] >= 2:
        return f"{hits[0][1].split(' (')[0]} + {hits[1][1].split(' (')[0]}"
    return hits[0][1]


def ppi_referencia_humana() -> pd.DataFrame:
    """
    Base de referência PPI simplificada (padrão STRING / BioGRID) cobrindo complexos humanos clássicos
    de ativação e priming de neutrófilos, grânulos, inflamação, proteassoma e biomarcadores renais.
    """
    pares = [
        # Complexo NADPH Oxidase (Burst Oxidativo em Neutrófilos)
        ("CYBB", "CYBA", 0.999), ("NCF1", "NCF2", 0.997), ("NCF1", "NCF4", 0.992),
        ("NCF2", "NCF4", 0.990), ("CYBB", "NCF2", 0.965), ("CYBA", "NCF1", 0.955),
        ("RAC2", "NCF2", 0.972), ("RAC2", "CYBB", 0.940),
        # Grânulo Azurófilo / NETose
        ("MPO", "ELANE", 0.960), ("ELANE", "CTSG", 0.975), ("ELANE", "PRTN3", 0.968),
        ("CTSG", "PRTN3", 0.952), ("MPO", "CTSG", 0.935), ("AZU1", "ELANE", 0.948),
        # Maquinaria de Priming, Citoesqueleto & Exocitose de Grânulos Específicos/Gelatinase
        ("COTL1", "SCIN", 0.895), ("COTL1", "ACTB", 0.965), ("SCIN", "ACTB", 0.950),
        ("COTL1", "CLIC1", 0.845), ("RAB27A", "MMP9", 0.880), ("RAB27A", "LTF", 0.870),
        ("LTF", "CAMP", 0.925), ("LTF", "LCN2", 0.940), ("CAMP", "MMP9", 0.890),
        # Inflamassoma NLRP3 & Alarminas Calprotectina
        ("S100A8", "S100A9", 0.999), ("NLRP3", "PYCARD", 0.998), ("PYCARD", "CASP1", 0.996),
        ("NLRP3", "CASP1", 0.985), ("CASP1", "IL1B", 0.990),
        # Proteassoma Core 20S
        ("PSMA1", "PSMA2", 0.999), ("PSMA1", "PSMA3", 0.998), ("PSMA2", "PSMA3", 0.998),
        ("PSMB1", "PSMB2", 0.997), ("PSMA1", "PSMB1", 0.992), ("PSMA2", "PSMB5", 0.991),
        # Remodelamento Renal / Extracelular (Coorte CKD)
        ("COL1A1", "TIMP1", 0.915), ("B2M", "CST3", 0.860), ("ALB", "APOE", 0.885),
        ("UMOD", "EGF", 0.840), ("SERPINA1", "KNG1", 0.870),
    ]
    return pd.DataFrame(pares, columns=["Protein_A", "Protein_B", "Score"])


def ler_ppi_arquivo(conteudo: bytes, score_min: float = 0.4) -> set[tuple[str, str]]:
    texto = conteudo.decode("utf-8-sig", errors="replace")
    delim = "\t" if texto.splitlines()[0].count("\t") >= texto.splitlines()[0].count(",") else ","
    df_ppi = pd.read_csv(StringIO(texto), sep=delim)
    if len(df_ppi.columns) < 2:
        raise ValueError("A tabela PPI deve conter pelo menos duas colunas (Protein_A, Protein_B).")
    col_a, col_b = df_ppi.columns[0], df_ppi.columns[1]
    if len(df_ppi.columns) >= 3:
        sc = pd.to_numeric(df_ppi.iloc[:, 2], errors="coerce")
        # STRING às vezes usa escala 0..1000
        if sc.max() > 1.5:
            sc = sc / 1000.0
        df_ppi = df_ppi.loc[sc.fillna(1.0) >= score_min]

    pares = set()
    for a, b in zip(df_ppi[col_a].astype(str), df_ppi[col_b].astype(str)):
        u, v = a.strip().upper(), b.strip().upper()
        if u and v and u != v:
            pares.add((min(u, v), max(u, v)))
    return pares


def pares_ppi_padrao(score_min: float = 0.4) -> set[tuple[str, str]]:
    df_ref = ppi_referencia_humana()
    df_ref = df_ref[df_ref["Score"] >= score_min]
    return {
        (min(a.upper(), b.upper()), max(a.upper(), b.upper()))
        for a, b in zip(df_ref["Protein_A"], df_ref["Protein_B"])
    }


def anotar_complexos_e_novidade(
    G: nx.Graph,
    comunidades: list[list[str]],
    pares_conhecidos: set[tuple[str, str]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Cruza o grafo experimental com a base PPI (STRING/BioGRID), rotula arestas em Conhecidas vs. Novas
    e calcula o Novelty Score e a Coesão de cada complexo candidato.
    """
    mapa_cluster = {}
    for idx, membros in enumerate(comunidades, 1):
        cid = f"C{idx:02d}"
        for m in membros:
            mapa_cluster[m] = cid

    linhas_arestas = []
    for u, v, d in G.edges(data=True):
        chave = (min(u.upper(), v.upper()), max(u.upper(), v.upper()))
        conhecida = chave in pares_conhecidos
        d["conhecida"] = conhecida
        d["status_ppi"] = "Conhecida (STRING/BioGRID)" if conhecida else "Candidata Nova (Inédita)"
        c_u = mapa_cluster.get(u, "Isolado")
        c_v = mapa_cluster.get(v, "Isolado")
        linhas_arestas.append(
            {
                "Proteína A": u,
                "Proteína B": v,
                "Cluster": c_u if c_u == c_v else f"{c_u} ↔ {c_v}",
                "Correlação (r)": round(d["r"], 4),
                "FDR (BH)": d["fdr"],
                "Status PPI": d["status_ppi"],
            }
        )
    df_arestas_anot = pd.DataFrame(linhas_arestas)

    linhas_clusters = []
    for idx, membros in enumerate(comunidades, 1):
        cid = f"C{idx:02d}"
        sub = G.subgraph(membros)
        n_nos = sub.number_of_nodes()
        n_ar = sub.number_of_edges()
        max_ar = n_nos * (n_nos - 1) / 2.0
        densidade = (n_ar / max_ar) if max_ar > 0 else 0.0
        r_medio = float(np.mean([d["peso_abs"] for _, _, d in sub.edges(data=True)])) if n_ar else 0.0
        n_conhecidas = sum(1 for _, _, d in sub.edges(data=True) if d.get("conhecida"))
        n_novas = n_ar - n_conhecidas
        frac_nova = (n_novas / n_ar) if n_ar else 0.0

        # Coesão experimental ponderada por densidade e força média de correlação
        coesao = densidade * r_medio

        # Novelty Score científico: valoriza alta coesão experimental combinada com arestas novas,
        # dando bônus a expansões ancoradas em núcleos PPI conhecidos (guilt-by-association)
        ancoragem_bonus = 1.18 if (0.0 < frac_nova < 1.0 and n_conhecidas >= 1) else 1.0
        novelty_score = float(np.clip(100.0 * coesao * (0.35 + 0.65 * frac_nova) * ancoragem_bonus, 0.0, 100.0))

        if n_conhecidas > 0 and n_novas > 0:
            categoria = "Expansão de Complexo (Subunidades Recrutadas)"
            # Identifica quais proteínas do cluster só têm arestas novas (subunidades candidatas recrutadas!)
            recrutadas = [
                no for no in membros
                if all(not sub[no][viz].get("conhecida", False) for viz in sub.neighbors(no))
            ]
        elif n_conhecidas == 0:
            categoria = "Complexo Candidato Inédito (De Novo)"
            recrutadas = list(membros)
        else:
            categoria = "Complexo Canônico Validado"
            recrutadas = []

        comp_neut = classificar_compartimento_neutrofilo(membros)
        linhas_clusters.append(
            {
                "Cluster": cid,
                "Compartimento Funcional": comp_neut,
                "Classificação": categoria,
                "Subunidades": n_nos,
                "Arestas": n_ar,
                "Conhecidas (PPI)": n_conhecidas,
                "Novas (Inéditas)": n_novas,
                "Densidade": round(densidade, 3),
                "|r| Médio": round(r_medio, 3),
                "Novelty Score": round(novelty_score, 1),
                "Candidatas Recrutadas / Novas": ", ".join(recrutadas) if recrutadas else "—",
                "Proteínas Constituintes": ", ".join(membros),
            }
        )

    df_clusters = pd.DataFrame(linhas_clusters)
    if not df_clusters.empty:
        df_clusters = df_clusters.sort_values("Novelty Score", ascending=False).reset_index(drop=True)
    return df_clusters, df_arestas_anot


def deconvoluir_faixa_p(
    df: pd.DataFrame,
    tabela_dea: pd.DataFrame,
    col_grupo: str,
    p_min: float,
    p_max: float,
    r_minimo: float = 0.60,
) -> dict:
    """
    Engenharia reversa / deconvolução de uma faixa ou 'lombada' do histograma de p-valores:
    avalia se o acúmulo decorre de (1) assimetria/outliers paramétricos ou (2) módulos/complexos proteicos correlacionados.
    """
    sub_dea = tabela_dea.loc[(tabela_dea["p bruto"] >= p_min) & (tabela_dea["p bruto"] <= p_max)]
    prots = [p for p in sub_dea["Teste"].astype(str).tolist() if p in df.columns]
    if len(prots) < 3:
        return {
            "n_proteinas": len(prots),
            "causa_provavel": "Poucas proteínas na faixa selecionada (< 3) para deconvolução em rede.",
            "assimetria_media": 0.0,
            "clusters": pd.DataFrame(),
        }

    X = df[prots].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    skews = [abs(float(stats.skew(X[np.isfinite(X[:, j]), j]))) for j in range(X.shape[1]) if np.isfinite(X[:, j]).sum() >= 4]
    skew_medio = float(np.mean(skews)) if skews else 0.0

    G, _, _ = construir_rede_coabundancia(
        df,
        prots,
        metodo_corr="Biweight Midcorrelation (Bicor)",
        escopo="Resíduos intra-grupo (Remove efeito médio de condição)",
        col_grupo=col_grupo,
        r_minimo=r_minimo,
        fdr_maximo=0.10,
    )
    comunidades = detectar_comunidades(G, metodo="Louvain", tamanho_minimo=3)
    df_clusters, _ = anotar_complexos_e_novidade(G, comunidades, pares_ppi_padrao())

    if not df_clusters.empty:
        causa = (
            f"Co-regulação Biológica Detectada: {len(df_clusters)} módulo(s)/complexo(s) fortemente acoplados "
            f"(|r| ≥ {r_minimo:.2f}) explicam o agrupamento conjunto de p-valores nesta faixa!"
        )
    elif skew_medio > 1.1:
        causa = (
            f"Assimetria Forte Detectada (|Skew| médio = {skew_medio:.2f}): "
            "provável violação da suposição de normalidade ('pino quadrado no buraco redondo'). Troque para o teste de Wilcoxon/Mann-Whitney acima!"
        )
    else:
        causa = "Sem blocos densos de co-abundância residual nesta faixa; provável flutuação estocástica ou fator técnico externo."

    return {
        "n_proteinas": len(prots),
        "assimetria_media": skew_medio,
        "causa_provavel": causa,
        "clusters": df_clusters,
    }


def gerar_html_rede_interativa(
    G: nx.Graph,
    comunidades: list[list[str]],
    tema_claro: bool = False,
    altura_px: int = 520,
) -> str:
    """
    Gera visualizador interativo autocontido em HTML5 Canvas (sem depender de CDNs externos):
    - Nós coloridos pelo Cluster de co-abundância (arrastáveis com o mouse, zoom/pan, busca e tooltip)
    - Arestas SÓLIDAS = Interação física conhecida (STRING / BioGRID)
    - Arestas TRACEJADAS = Nova interação candidata descoberta experimentalmente
    """
    paleta = (
        ["#0284c7", "#059669", "#d97706", "#e11d48", "#7c3aed", "#0d9488", "#db2777", "#4f46e5"]
        if tema_claro
        else ["#22d3ee", "#34d399", "#fbbf24", "#fb7185", "#a78bfa", "#38bdf8", "#f472b6", "#a3e635"]
    )
    bg = "#ffffff" if tema_claro else "#131f2e"
    fg = "#0f172a" if tema_claro else "#f1f5f9"
    muted = "#475569" if tema_claro else "#94a3b8"
    borda = "#cbd5e1" if tema_claro else "#263f58"
    cor_conhecida = "#64748b" if tema_claro else "#94a3b8"
    cor_nova = "#0284c7" if tema_claro else "#22d3ee"

    mapa_cluster = {}
    mapa_cor = {}
    for idx, membros in enumerate(comunidades):
        cid = f"C{idx+1:02d}"
        cor = paleta[idx % len(paleta)]
        for m in membros:
            mapa_cluster[m] = cid
            mapa_cor[m] = cor

    # Limitar visualização aos 140 nós mais conectados para manter 60 FPS fluidos
    nos_ordenados = sorted(G.nodes(), key=lambda n: G.degree(n), reverse=True)[:140]
    H = G.subgraph(nos_ordenados)
    pos = nx.spring_layout(H, weight="peso_abs", seed=42, k=1.15 / max(1, np.sqrt(max(1, len(H)))))

    nodes_json = []
    idx_map = {}
    for i, no in enumerate(H.nodes()):
        idx_map[no] = i
        x_p, y_p = pos[no]
        grau = H.degree(no)
        novas_n = sum(1 for viz in H.neighbors(no) if not H[no][viz].get("conhecida", False))
        conh_n = grau - novas_n
        nodes_json.append(
            {
                "id": no,
                "x": float(x_p),
                "y": float(y_p),
                "cluster": mapa_cluster.get(no, "Par isolado"),
                "color": mapa_cor.get(no, muted),
                "degree": grau,
                "known": conh_n,
                "novel": novas_n,
                "radius": min(18, 7 + grau * 1.15),
            }
        )

    edges_json = []
    for u, v, d in H.edges(data=True):
        edges_json.append(
            {
                "s": idx_map[u],
                "t": idx_map[v],
                "r": round(float(d.get("r", 0.0)), 3),
                "known": bool(d.get("conhecida", False)),
            }
        )

    dados_js = json.dumps({"nodes": nodes_json, "edges": edges_json})
    return f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<style>
  body {{ margin:0; background:{bg}; color:{fg}; font-family:system-ui,-apple-system,sans-serif; overflow:hidden; }}
  .wrap {{ position:relative; width:100%; height:{altura_px}px; border:1px solid {borda}; border-radius:10px; box-sizing:border-box; }}
  .legend {{
    position:absolute; top:10px; left:12px; z-index:2; background:{bg}ee; border:1px solid {borda};
    border-radius:8px; padding:7px 11px; font-size:12px; display:flex; gap:14px; align-items:center;
  }}
  .tip {{
    position:absolute; pointer-events:none; display:none; z-index:5; background:{bg}; color:{fg};
    border:1px solid {cor_nova}; border-radius:8px; padding:8px 11px; font-size:12px;
    box-shadow:0 4px 12px rgba(0,0,0,0.22); line-height:1.45;
  }}
  canvas {{ width:100%; height:100%; display:block; cursor:grab; }}
  canvas:active {{ cursor:grabbing; }}
</style>
</head>
<body>
<div class="wrap">
  <div class="legend">
    <span><strong>Aresta Sólida:</strong> STRING/BioGRID</span>
    <span style="color:{cor_nova};"><strong>- - - Tracejada:</strong> Candidata Nova</span>
    <span style="color:{muted};">Arraste nós · Roda do mouse = Zoom</span>
  </div>
  <div id="tip" class="tip"></div>
  <canvas id="cv"></canvas>
</div>
<script>
const data = {dados_js};
const cv = document.getElementById('cv');
const ctx = cv.getContext('2d');
const tip = document.getElementById('tip');
let W = 800, H = {altura_px}, scale = 1.0, ox = 0, oy = 0;
let dragNode = null, panning = false, lx = 0, ly = 0, hoverNode = null;

function resize() {{
  const rect = cv.parentElement.getBoundingClientRect();
  W = rect.width; H = rect.height;
  cv.width = W * devicePixelRatio; cv.height = H * devicePixelRatio;
  ctx.setTransform(devicePixelRatio, 0, 0, devicePixelRatio, 0, 0);
  draw();
}}

function toScreen(n) {{
  return [(n.x * 0.40 * Math.min(W, H)) * scale + W/2 + ox, (n.y * 0.40 * Math.min(W, H)) * scale + H/2 + oy];
}}

function draw() {{
  ctx.clearRect(0, 0, W, H);
  for (const e of data.edges) {{
    const [x1, y1] = toScreen(data.nodes[e.s]);
    const [x2, y2] = toScreen(data.nodes[e.t]);
    ctx.beginPath();
    if (e.known) {{
      ctx.setLineDash([]);
      ctx.strokeStyle = "{cor_conhecida}";
      ctx.lineWidth = 1.8;
      ctx.globalAlpha = 0.72;
    }} else {{
      ctx.setLineDash([5, 4]);
      ctx.strokeStyle = "{cor_nova}";
      ctx.lineWidth = 1.9;
      ctx.globalAlpha = 0.88;
    }}
    ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.stroke();
  }}
  ctx.setLineDash([]); ctx.globalAlpha = 1.0;

  for (const n of data.nodes) {{
    const [x, y] = toScreen(n);
    const r = n.radius * Math.sqrt(scale);
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fillStyle = n.color;
    ctx.fill();
    ctx.lineWidth = (hoverNode === n) ? 2.8 : 1.4;
    ctx.strokeStyle = (hoverNode === n) ? "{fg}" : "{bg}";
    ctx.stroke();

    ctx.fillStyle = "{fg}";
    ctx.font = "bold 11px system-ui, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(n.id, x, y - r - 4);
  }}
}}

function pick(mx, my) {{
  for (let i = data.nodes.length - 1; i >= 0; i--) {{
    const n = data.nodes[i];
    const [x, y] = toScreen(n);
    const r = n.radius * Math.sqrt(scale) + 3;
    if ((mx - x)**2 + (my - y)**2 <= r*r) return n;
  }}
  return null;
}}

cv.addEventListener('mousedown', e => {{
  const rect = cv.getBoundingClientRect();
  const mx = e.clientX - rect.left, my = e.clientY - rect.top;
  const hit = pick(mx, my);
  if (hit) {{ dragNode = hit; }} else {{ panning = true; lx = mx; ly = my; }}
}});

window.addEventListener('mousemove', e => {{
  const rect = cv.getBoundingClientRect();
  const mx = e.clientX - rect.left, my = e.clientY - rect.top;
  if (dragNode) {{
    const f = 0.40 * Math.min(W, H) * scale;
    dragNode.x = (mx - W/2 - ox) / f;
    dragNode.y = (my - H/2 - oy) / f;
    draw(); return;
  }}
  if (panning) {{
    ox += mx - lx; oy += my - ly; lx = mx; ly = my;
    draw(); return;
  }}
  const hit = pick(mx, my);
  if (hit !== hoverNode) {{ hoverNode = hit; draw(); }}
  if (hit) {{
    tip.style.display = 'block';
    tip.style.left = Math.min(W - 210, mx + 14) + 'px';
    tip.style.top = Math.max(10, my - 10) + 'px';
    tip.innerHTML = `<strong>${{hit.id}}</strong> · ${{hit.cluster}}<br>Conexões: ${{hit.degree}} (${{hit.known}} PPI · ${{hit.novel}} novas)`;
  }} else {{
    tip.style.display = 'none';
  }}
}});

window.addEventListener('mouseup', () => {{ dragNode = null; panning = false; }});
cv.addEventListener('wheel', e => {{
  e.preventDefault();
  scale = Math.min(3.5, Math.max(0.4, scale * (e.deltaY < 0 ? 1.12 : 0.89)));
  draw();
}}, {{passive: false}});

window.addEventListener('resize', resize);
resize();
</script>
</body>
</html>"""


def exportar_fasta_cluster(membros: list[str], registros_fasta_lista: list[tuple[str, str]]) -> str:
    """Filtra sequências FASTA cujo cabeçalho ou identificador contenha o nome das proteínas do cluster."""
    saida = []
    for cab, seq in registros_fasta_lista:
        cab_up = cab.upper()
        for prot in membros:
            p_up = prot.upper()
            # Verifica correspondência por token/gene symbol no cabeçalho FASTA
            tokens = cab_up.replace("|", " ").replace("=", " ").replace("[", " ").replace("]", " ").split()
            if p_up in tokens or cab_up.startswith(p_up) or f"GN={p_up}" in cab_up:
                saida.append(f">{cab}\n{seq}")
                break
    return "\n".join(saida) + ("\n" if saida else "")
