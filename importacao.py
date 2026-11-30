import csv
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from openpyxl import load_workbook


def detectar_nuvem() -> bool:
    """Detecta execução no Streamlit Community Cloud (ou via variável SIADE_CLOUD=1/0)."""
    flag = os.environ.get("SIADE_CLOUD")
    if flag in ("0", "1"):
        return flag == "1"
    return Path("/mount/src").exists() or bool(os.environ.get("STREAMLIT_SHARING_MODE"))


MODO_CLOUD = detectar_nuvem()

CSV_MB = 50 if MODO_CLOUD else 500
XLSX_MB = 15 if MODO_CLOUD else 100
LINHAS = 200_000 if MODO_CLOUD else 1_000_000
COLUNAS = 1_500 if MODO_CLOUD else 5_000
CELULAS = 5_000_000 if MODO_CLOUD else 50_000_000


def separador_sugerido(conteudo):
    trecho = conteudo[:8192].decode("utf-8-sig", errors="replace")
    try:
        return csv.Sniffer().sniff(trecho, delimiters=",;\t|").delimiter
    except csv.Error:
        return ";" if trecho.count(";") > trecho.count(",") else ","


def validar_tamanho(conteudo, nome):
    if not nome.lower().endswith((".csv", ".xlsx", ".tsv")):
        raise ValueError("Escolha um arquivo CSV, TSV ou XLSX.")
    excel = nome.lower().endswith(".xlsx")
    limite = XLSX_MB if excel else CSV_MB
    if len(conteudo) > limite * 1024**2:
        raise ValueError(f"O arquivo excede o limite configurado de {limite} MiB.")
    if excel:
        limite_xml = (24 if MODO_CLOUD else 400) * 1024**2
        with ZipFile(BytesIO(conteudo)) as pacote:
            membros = pacote.infolist()
            if len(membros) > 2000 or sum(x.file_size for x in membros) > limite_xml:
                raise ValueError("O arquivo Excel excede o limite de descompactação segura.")


def abas_excel(conteudo):
    validar_tamanho(conteudo, "planilha.xlsx")
    livro = load_workbook(BytesIO(conteudo), read_only=True, data_only=True)
    try:
        return livro.sheetnames
    finally:
        livro.close()


def _validar_cabecalhos(nomes):
    limpos = [str(v).strip() if v is not None else "" for v in nomes]
    if not limpos or len(limpos) > COLUNAS or not all(limpos) or len(set(limpos)) != len(limpos):
        raise ValueError(f"Use entre 1 e {COLUNAS} cabeçalhos preenchidos e distintos.")
    return limpos


def valor_excel(celula):
    valor = celula.value
    formato = getattr(celula, "number_format", None)
    if isinstance(valor, int) and valor >= 0 and formato and len(formato) > 1 and set(formato) == {"0"}:
        return str(valor).zfill(len(formato))
    return valor


def montar_tabela(linhas):
    cab = next(linhas, ())
    nomes = _validar_cabecalhos(cab)
    dados = []
    teto_linhas = min(LINHAS, max(1, CELULAS // len(nomes)))
    for numero, linha in enumerate(linhas, 2):
        if not linha or all(v is None or v == "" for v in linha):
            continue
        if len(linha) != len(nomes):
            raise ValueError(f"Confira os campos e o separador na linha {numero}.")
        if len(dados) >= teto_linhas:
            raise ValueError(f"A tabela excede {LINHAS:,} linhas ou {CELULAS:,} células.")
        dados.append([None if v == "" else v for v in linha])
    if not dados:
        raise ValueError("A tabela precisa de pelo menos uma linha de dados.")
    return pd.DataFrame(dados, columns=nomes)


def ler_tabela(conteudo, nome, separador=",", decimal=".", aba=0, codificacao="utf-8-sig"):
    validar_tamanho(conteudo, nome)
    if nome.lower().endswith(".xlsx"):
        livro = load_workbook(BytesIO(conteudo), read_only=True, data_only=True)
        try:
            folha = livro.worksheets[aba] if isinstance(aba, int) else livro[aba]
            if folha.max_row and folha.max_row > LINHAS + 1:
                raise ValueError(f"A aba excede {LINHAS:,} linhas de dados.")
            if folha.max_column and folha.max_column > COLUNAS:
                raise ValueError(f"Use no máximo {COLUNAS:,} colunas.")
            return montar_tabela(([valor_excel(c) for c in linha] for linha in folha.iter_rows()))
        finally:
            livro.close()

    # Para arquivos CSV grandes (> 2 MiB), usa leitor vetorizado em C preservando strings e zeros à esquerda
    if len(conteudo) > 2 * 1024**2:
        try:
            df = pd.read_csv(
                BytesIO(conteudo),
                sep=separador,
                encoding=codificacao,
                dtype=str,
                keep_default_na=False,
                on_bad_lines="error",
                engine="c",
            )
        except Exception as erro:
            raise ValueError(f"Falha ao ler CSV: {erro}") from erro
        df.columns = _validar_cabecalhos(df.columns)
        df = df.replace("", None).dropna(how="all").reset_index(drop=True)
        if df.empty:
            raise ValueError("A tabela precisa de pelo menos uma linha de dados.")
        if len(df) > LINHAS or df.size > CELULAS:
            raise ValueError(f"A tabela excede {LINHAS:,} linhas ou {CELULAS:,} células.")
        return df

    texto = conteudo.decode(codificacao)
    if not texto.strip():
        raise ValueError("O arquivo está vazio.")
    linhas_raw = texto.splitlines()
    try:
        leitor = csv.reader(linhas_raw, delimiter=separador, strict=True)
        return montar_tabela(leitor)
    except csv.Error as erro:
        raise ValueError("CSV inválido ou campo mal formatado. Confira aspas e delimitadores.") from erro


def converter(serie, decimal="."):
    if not pd.api.types.is_numeric_dtype(serie):
        serie = serie.astype("string").str.strip().str.replace(decimal, ".", regex=False)
    return pd.to_numeric(serie, errors="coerce").astype(float).replace([np.inf, -np.inf], np.nan)


def diagnosticar_colunas_auto(df: pd.DataFrame, decimal: str = ".") -> dict:
    """Detecta automaticamente identificador, grupo, lote (batch) e colunas numéricas."""
    amostra = df.head(300)
    candidatas_num = [
        c
        for c in df.columns
        if amostra[c].notna().any()
        and converter(amostra[c], decimal).count() == amostra[c].count()
        and not amostra[c].astype("string").str.match(r"^0[0-9]+$").any()
    ]

    nomes_id = ("id", "identificador", "id_participante", "id_amostra", "sample_id", "paciente")
    ident = next((c for c in df.columns if c.lower() in nomes_id), None)

    nomes_batch = ("batch", "lote", "batch_ms", "corrida", "placa", "run")
    lote = next(
        (c for c in df.columns if c != ident and any(b in c.lower() for b in nomes_batch)),
        None,
    )

    nao_num = [c for c in df.columns if c not in candidatas_num and c not in (ident, lote)]
    grupo = nao_num[0] if nao_num else None

    medidas = [c for c in candidatas_num if c not in (ident, lote, grupo)]
    return {
        "identificador": ident,
        "grupo": grupo,
        "lote": lote,
        "medidas": medidas,
        "candidatas": candidatas_num,
    }


@lru_cache(maxsize=1)
def _cache_exemplo_100k() -> tuple[pd.DataFrame, str, str]:
    caminho = Path(__file__).resolve().parent / "dados_celulas_brancas_100k.csv"
    if caminho.exists():
        bruto = caminho.read_bytes()
        digest = sha256(bruto).hexdigest()
        df = pd.read_csv(BytesIO(bruto), engine="pyarrow")
        return df, caminho.name, digest
    rng = np.random.default_rng(2024)
    df_fb = pd.DataFrame(
        {
            "Tipo de Célula": ["Linfócito", "Monócito", "Neutrófilo", "Eosinófilo", "Basófilo"] * 10,
            "Amostra 1": rng.normal(10, 2, 50).round(3),
            "Amostra 2": rng.normal(8, 1, 50).round(3),
        }
    )
    digest_fb = sha256(df_fb.to_csv(index=False).encode("utf-8")).hexdigest()
    return df_fb, "dados_celulas_brancas_100k.csv", digest_fb


def carregar_exemplo_padrao() -> tuple[pd.DataFrame, str, str]:
    df, nome, digest = _cache_exemplo_100k()
    return df.copy(), nome, digest


def exemplo_publico():
    df, _, _ = carregar_exemplo_padrao()
    return df


def exemplo_proteomica_ckd():
    """
    Gera coorte sintética realista de Proteômica Quantitativa MS (inspirada em Gonidaki et al., 2026
    e Välikangas et al., 2018): 160 amostras em 4 lotes MS com desbalanceamento moderado,
    60 proteínas (sendo 14 biomarcadores diferenciais reais de CKD) e ~8% de ausentes MNAR/MAR.
    """
    rng = np.random.default_rng(2026)
    n_amostras = 160
    n_prot = 60

    nomes_marcadores = [
        "B2M", "CST3", "NGAL", "TIMP1", "COL1A1", "HAVCR1", "IGFBP7",  # Up em CKD
        "UMOD", "EGF", "ALB", "APOE", "SERPINA1", "KNG1", "CLU",       # Down em CKD
    ]
    nomes_prot = nomes_marcadores + [f"PROT_{i:03d}" for i in range(15, n_prot + 1)]

    # 4 lotes com leve desbalanceamento entre Controle e CKD (como em coortes clínicas reais)
    lotes = np.repeat(["Batch_01", "Batch_02", "Batch_03", "Batch_04"], 40)
    probs_ckd = [0.35, 0.45, 0.60, 0.65]
    condicao = []
    for b_idx in range(4):
        n_ckd = int(round(40 * probs_ckd[b_idx]))
        bloco = ["CKD"] * n_ckd + ["Controle"] * (40 - n_ckd)
        rng.shuffle(bloco)
        condicao.extend(bloco)
    condicao = np.array(condicao)

    # Intensidades base em escala Log2 (~18 a 26)
    medias_base = rng.uniform(18.5, 25.0, size=n_prot)
    mat = rng.normal(loc=medias_base, scale=0.85, size=(n_amostras, n_prot))

    # Sinal biológico verdadeiro nos 14 biomarcadores
    eh_ckd = (condicao == "CKD").astype(float)[:, None]
    efeitos_bio = np.zeros(n_prot)
    efeitos_bio[:7] = np.array([1.85, 1.55, 1.40, 1.15, 1.05, 0.95, 0.85])
    efeitos_bio[7:14] = np.array([-1.90, -1.50, -1.30, -1.10, -0.95, -0.88, -0.80])
    mat += eh_ckd * efeitos_bio[None, :]

    # Efeito sistemático de Lote (aditivo + multiplicativo por proteína + viés de carregamento por amostra)
    shifts_lote = {"Batch_01": -1.6, "Batch_02": +1.4, "Batch_03": -0.8, "Batch_04": +1.9}
    scales_lote = {"Batch_01": 1.20, "Batch_02": 0.85, "Batch_03": 1.15, "Batch_04": 0.90}
    ruido_prot_lote = {b: rng.normal(0, 0.55, size=n_prot) for b in shifts_lote}

    for i in range(n_amostras):
        b = lotes[i]
        drift_amostra = rng.normal(0, 0.45)
        mat[i, :] = (
            medias_base
            + (mat[i, :] - medias_base) * scales_lote[b]
            + shifts_lote[b]
            + ruido_prot_lote[b]
            + drift_amostra
        )

    # Inserir valores ausentes dependentes da intensidade (MNAR / abaixo do LOD) + 2% aleatórios (MAR)
    prob_mnar = 1.0 / (1.0 + np.exp((mat - 18.4) * 1.8))
    mascara_na = (rng.random(mat.shape) < prob_mnar * 0.45) | (rng.random(mat.shape) < 0.02)
    # Garantir que nenhuma proteína fique 100% vazia
    for j in range(n_prot):
        if mascara_na[:, j].mean() > 0.45:
            mascara_na[rng.choice(n_amostras, size=int(n_amostras * 0.7), replace=False), j] = False
    mat[mascara_na] = np.nan

    df = pd.DataFrame(np.round(mat, 4), columns=nomes_prot)
    df.insert(0, "Batch_MS", lotes)
    df.insert(0, "Diagnostico", condicao)
    df.insert(0, "ID_Amostra", [f"CKD-{i+1:04d}" for i in range(n_amostras)])
    return df


def combinar_matriz_e_metadados(
    bruto_matriz: bytes,
    nome_matriz: str,
    bruto_meta: bytes,
    nome_meta: str,
) -> pd.DataFrame:
    """
    Integra uma matriz quantitativa no formato proteômico padrão (Protein_ID nas linhas × Amostras nas colunas)
    com uma tabela de metadados das amostras (Sample_ID, Condição, Lote, Réplica).
    """
    sep_m = separador_sugerido(bruto_matriz) if not nome_matriz.lower().endswith(".xlsx") else ","
    sep_meta = separador_sugerido(bruto_meta) if not nome_meta.lower().endswith(".xlsx") else ","

    df_mat = ler_tabela(bruto_matriz, nome_matriz, separador=sep_m)
    df_meta = ler_tabela(bruto_meta, nome_meta, separador=sep_meta)

    col_prot = df_mat.columns[0]
    ids_prot = df_mat[col_prot].astype(str).str.strip()
    if ids_prot.duplicated().any():
        ids_prot = ids_prot + "_" + pd.Series(range(1, len(ids_prot) + 1), dtype=str)

    mat_t = df_mat.iloc[:, 1:].copy()
    mat_t.index = ids_prot
    mat_t = mat_t.T.reset_index().rename(columns={"index": "Sample_ID"})
    mat_t["Sample_ID"] = mat_t["Sample_ID"].astype(str).str.strip()

    col_sample_meta = df_meta.columns[0]
    df_meta = df_meta.copy()
    df_meta[col_sample_meta] = df_meta[col_sample_meta].astype(str).str.strip()

    combinado = pd.merge(
        df_meta,
        mat_t,
        left_on=col_sample_meta,
        right_on="Sample_ID",
        how="inner",
    )
    if col_sample_meta != "Sample_ID" and "Sample_ID" in combinado.columns:
        combinado = combinado.drop(columns=["Sample_ID"])
    if combinado.empty:
        raise ValueError(
            "Nenhuma amostra coincidiu entre as colunas da matriz proteica e a 1ª coluna do arquivo de metadados."
        )
    return combinado


def exemplo_neutrofilos_complexos() -> pd.DataFrame:
    """
    Coorte sintética de Proteômica Quantitativa (LFQ/DIA) de Ativação de Neutrófilos e Resposta Inflamatória:
    48 amostras (24 Repouso vs. 24 Ativado_PMA) em 3 lotes, contendo 4 complexos multiproteicos co-abundantes:
    1. NADPH Oxidase (CYBB, CYBA, NCF1, NCF2, NCF4, RAC2) + 2 subunidades candidatas novas (PXDC_NOVO1, STIM_NOVO2)
    2. Grânulo Azurófilo / NETose (MPO, ELANE, CTSG, PRTN3, AZU1) + 1 candidata (NET_CAND1)
    3. Complexo inédito De Novo de estresse/isquemia (ISQ_MOD1, ISQ_MOD2, ISQ_MOD3, ISQ_MOD4)
    4. Proteassoma 20S (PSMA1, PSMA2, PSMA3, PSMB1, PSMB2, PSMB5) — co-regulado sem efeito de grupo (gera lombada no p-histograma!)
    """
    rng = np.random.default_rng(2027)
    n_amostras = 48
    condicao = np.array(["Repouso"] * 24 + ["Ativado_PMA"] * 24)
    lotes = np.tile(["Lote_01", "Lote_02", "Lote_03"], n_amostras // 3)
    eh_ativ = (condicao == "Ativado_PMA").astype(float)

    c1 = ["CYBB", "CYBA", "NCF1", "NCF2", "NCF4", "RAC2", "PXDC_NOVO1", "STIM_NOVO2"]
    c2 = ["MPO", "ELANE", "CTSG", "PRTN3", "AZU1", "NET_CAND1"]
    c3 = ["ISQ_MOD1", "ISQ_MOD2", "ISQ_MOD3", "ISQ_MOD4"]
    c4 = ["PSMA1", "PSMA2", "PSMA3", "PSMB1", "PSMB2", "PSMB5"]
    fundo = [f"NEUT_BG{i:02d}" for i in range(1, 27)]
    todas = c1 + c2 + c3 + c4 + fundo

    dados = {}
    # Fatores latentes estocásticos de cada complexo multiproteico
    lat_c1 = rng.normal(0, 1.0, n_amostras)
    lat_c2 = rng.normal(0, 1.0, n_amostras)
    lat_c3 = rng.normal(0, 1.0, n_amostras)
    # No proteassoma (c4), um leve desvio amostral casual gera uma 'lombada' coesa perto de p ~ 0.25-0.35
    lat_c4 = rng.normal(0, 1.1, n_amostras) + 0.30 * eh_ativ

    for p in c1:
        dados[p] = 22.5 + 1.35 * eh_ativ + 0.95 * lat_c1 + rng.normal(0, 0.24, n_amostras)
    for p in c2:
        dados[p] = 23.2 + 0.95 * eh_ativ + 0.90 * lat_c2 + rng.normal(0, 0.26, n_amostras)
    for p in c3:
        dados[p] = 20.8 + 1.10 * eh_ativ + 0.96 * lat_c3 + rng.normal(0, 0.20, n_amostras)
    for p in c4:
        dados[p] = 24.0 + 0.98 * lat_c4 + rng.normal(0, 0.16, n_amostras)
    for p in fundo:
        dados[p] = rng.uniform(19.0, 24.5) + rng.normal(0, 0.85, n_amostras)

    df = pd.DataFrame(dados).round(4)
    df.insert(0, "Lote_MS", lotes)
    df.insert(0, "Condicao", condicao)
    df.insert(0, "Sample_ID", [f"NEUT-{i+1:03d}" for i in range(n_amostras)])
    return df
