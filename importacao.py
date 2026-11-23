import csv
from io import BytesIO, TextIOWrapper
from zipfile import ZipFile

import numpy as np
import pandas as pd
from openpyxl import load_workbook


CSV_MB = 12
XLSX_MB = 3
LINHAS = 100_000
COLUNAS = 120
CELULAS = 600_000


def separador_sugerido(conteudo):
    trecho = conteudo[:8192].decode("utf-8-sig", errors="replace")
    try:
        return csv.Sniffer().sniff(trecho, delimiters=",;\t|").delimiter
    except csv.Error:
        return ","


def validar_tamanho(conteudo, nome):
    if not nome.lower().endswith((".csv", ".xlsx")):
        raise ValueError("Escolha um arquivo CSV ou XLSX.")
    excel = nome.lower().endswith(".xlsx")
    limite = XLSX_MB if excel else CSV_MB
    if len(conteudo) > limite * 1024**2:
        raise ValueError(f"O arquivo excede o limite de {limite} MiB.")
    if excel:
        with ZipFile(BytesIO(conteudo)) as pacote:
            membros = pacote.infolist()
            if len(membros) > 500 or sum(x.file_size for x in membros) > 24 * 1024**2:
                raise ValueError(
                    "O Excel excede o limite de 24 MiB descompactados ou de componentes internos."
                )


def abas_excel(conteudo):
    validar_tamanho(conteudo, "planilha.xlsx")
    livro = load_workbook(BytesIO(conteudo), read_only=True, data_only=True)
    try:
        return livro.sheetnames
    finally:
        livro.close()


def montar_tabela(linhas):
    cab = next(linhas, ())
    nomes = [str(v).strip() if v is not None else "" for v in cab]
    if not nomes or len(nomes) > COLUNAS or not all(nomes) or len(set(nomes)) != len(nomes):
        raise ValueError(f"Use entre 1 e {COLUNAS} cabeçalhos preenchidos e distintos.")
    dados = []
    for numero, linha in enumerate(linhas, 2):
        if not linha or all(v is None or v == "" for v in linha):
            continue
        if len(linha) != len(nomes):
            raise ValueError(f"Confira os campos e o separador na linha {numero}.")
        if len(dados) >= min(LINHAS, CELULAS // len(nomes)):
            raise ValueError(f"A tabela excede {LINHAS} linhas ou {CELULAS} células.")
        dados.append([None if v == "" else v for v in linha])
    if not dados:
        raise ValueError("A tabela precisa de pelo menos uma linha de dados.")
    return pd.DataFrame(dados, columns=nomes)


def valor_excel(celula):
    valor = celula.value
    formato = getattr(celula, "number_format", None)
    if isinstance(valor, int) and valor >= 0 and formato and len(formato) > 1 and set(formato) == {"0"}:
        return str(valor).zfill(len(formato))
    return valor


def ler_tabela(conteudo, nome, separador=",", decimal=".", aba=0, codificacao="utf-8-sig"):
    validar_tamanho(conteudo, nome)
    if nome.lower().endswith(".xlsx"):
        livro = load_workbook(BytesIO(conteudo), read_only=True, data_only=True)
        try:
            folha = livro.worksheets[aba] if isinstance(aba, int) else livro[aba]
            if folha.max_row and folha.max_row > LINHAS + 1:
                raise ValueError(f"A aba excede {LINHAS} linhas de dados.")
            if folha.max_column and folha.max_column > COLUNAS:
                raise ValueError(f"Use no máximo {COLUNAS} colunas.")
            return montar_tabela(([valor_excel(c) for c in linha] for linha in folha.iter_rows()))
        finally:
            livro.close()
    with TextIOWrapper(BytesIO(conteudo), encoding=codificacao, newline="") as fluxo:
        try:
            return montar_tabela(csv.reader(fluxo, delimiter=separador, strict=True))
        except csv.Error as erro:
            raise ValueError("CSV inválido ou campo muito longo. Confira aspas e delimitadores.") from erro


def converter(serie, decimal):
    if not pd.api.types.is_numeric_dtype(serie):
        serie = serie.astype("string").str.strip().str.replace(decimal, ".", regex=False)
    return pd.to_numeric(serie, errors="coerce").astype(float).replace([np.inf, -np.inf], np.nan)


def exemplo_publico():
    rng = np.random.default_rng(2024)
    return pd.DataFrame(
        {
            "Tipo de Célula": ["Linfócito", "Monócito", "Neutrófilo", "Eosinófilo", "Basófilo"] * 10,
            "Amostra 1": rng.normal(10, 2, 50).round(3),
            "Amostra 2": rng.normal(8, 1, 50).round(3),
        }
    )
