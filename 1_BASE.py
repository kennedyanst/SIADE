from hashlib import sha256
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile

import pandas as pd
import streamlit as st
from openpyxl.utils.exceptions import InvalidFileException

from importacao import (
    CSV_MB,
    XLSX_MB,
    abas_excel,
    converter,
    exemplo_publico,
    ler_tabela,
    separador_sugerido,
)
from interface import (
    configurar_pagina,
    gerenciar_estudo,
    instalar_base,
    link,
    metadados,
    resultado,
    sobre,
    trilha,
    aviso_dados,
)


configurar_pagina("Base de dados")
estado = st.session_state
estado.setdefault("etapa", 1)


def preparar(nome, conteudo, exemplo=False):
    estado.pendente = {"nome": nome, "conteudo": conteudo, "exemplo": exemplo}
    estado.etapa = 2
    st.rerun()


def receber_planilha():
    arquivo = estado.get("envio_planilha")
    if arquivo is not None:
        estado.pendente = {"nome": arquivo.name, "conteudo": arquivo.getvalue(), "exemplo": False}
        estado.etapa = 2


def origem():
    st.title("Escolha a origem dos dados")
    st.write("Importe sua planilha ou explore uma base de exemplo.")
    principal, exemplo = st.columns([1.15, 1])
    with principal.container(border=True, key="importar"):
        st.subheader("Importar planilha")
        aviso_dados()
        st.caption(
            f"CSV até {CSV_MB} MiB · Excel até {XLSX_MB} MiB · 100 mil linhas, 120 colunas e 600 mil células."
        )
        st.file_uploader(
            "Selecionar arquivo CSV ou XLSX",
            type=["csv", "xlsx"],
            max_upload_size=CSV_MB,
            label_visibility="collapsed",
            key="envio_planilha",
            on_change=receber_planilha,
        )
    with exemplo.container(border=True, key="exemplo"):
        st.subheader("Base de exemplo")
        st.caption("Prévia de dados didáticos · células brancas")
        exemplo_df = exemplo_publico()
        st.dataframe(exemplo_df.head(4), hide_index=True, width="stretch")
        if st.button("Usar base de exemplo", width="stretch"):
            preparar("celulas_sinteticas.csv", exemplo_df.to_csv(index=False).encode(), True)
    link("Genômica", "Analisar arquivo FASTA →")
    link("Bioinformática", "Explorar testes múltiplos →")
    if "estudo" in estado and st.button("Voltar à base em uso"):
        estado.etapa = 3
        st.rerun()


def conferir():
    st.title("Confira a importação")
    pendente = estado.pendente
    nome, bruto = pendente["nome"], pendente["conteudo"]
    st.write(nome)
    if st.button("Escolher outra origem"):
        estado.etapa = 1
        estado.pop("pendente", None)
        st.rerun()
    sep = separador_sugerido(bruto)
    aba = None
    codificacao = "utf-8-sig"
    a, b, c = st.columns(3)
    opcoes = {",": "Vírgula", ";": "Ponto e vírgula", "\t": "Tabulação", "|": "Barra vertical"}
    try:
        if nome.lower().endswith(".xlsx"):
            if "abas" not in pendente:
                pendente["abas"] = abas_excel(bruto)
            aba = a.selectbox("Aba", pendente["abas"])
        else:
            sep = a.selectbox(
                "Separador", list(opcoes), index=list(opcoes).index(sep), format_func=opcoes.get
            )
            codificacao = c.selectbox(
                "Codificação",
                ["utf-8-sig", "cp1252"],
                format_func=lambda x: "UTF-8" if x == "utf-8-sig" else "Windows-1252",
            )
        decimal = b.selectbox("Decimal", [".", ","], index=int(sep == ";"))
        chave = (sep, aba, codificacao)
        if pendente.get("leitura") != chave:
            pendente["tabela"] = ler_tabela(bruto, nome, sep, decimal, aba, codificacao)
            pendente["leitura"] = chave
            pendente.pop("decimal_sugerido", None)
        df = pendente["tabela"].copy(deep=False)
    except (
        ValueError,
        UnicodeError,
        OSError,
        BadZipFile,
        KeyError,
        InvalidFileException,
        ParseError,
        IndexError,
    ) as erro:
        st.error(f"Não foi possível ler a tabela. Confira o formato e os parâmetros. {erro}")
        return
    st.caption(f"Primeiras cinco linhas · {len(df)} linhas e {len(df.columns)} colunas")
    st.dataframe(df.head(), hide_index=True, width="stretch")
    if pendente.get("decimal_sugerido") != decimal:
        amostra = df.head(200)
        pendente["candidatas"] = [
            c
            for c in df
            if amostra[c].notna().any()
            and converter(amostra[c], decimal).count() == amostra[c].count()
            and not amostra[c].astype("string").str.match(r"^0[0-9]+$").any()
        ]
        pendente["decimal_sugerido"] = decimal
        pendente["convertidas"] = {}
    candidatas = pendente["candidatas"]
    opcoes_id = [None, *df.columns]
    sugestao_id = next((c for c in df if c.lower() in ("id", "identificador", "id_participante")), None)
    ident = st.selectbox(
        "Identificador da unidade experimental",
        opcoes_id,
        index=opcoes_id.index(sugestao_id),
        format_func=lambda v: v if v is not None else "Sem identificador",
    )
    grupos = [None, *[c for c in df if c != ident]]
    sugestao = next((x for x in df if x != ident and x not in candidatas), None)
    grupo = st.selectbox(
        "Coluna de grupo",
        grupos,
        index=grupos.index(sugestao),
        format_func=lambda v: v if v is not None else "Sem agrupamento",
    )
    disponiveis = [x for x in df if x not in (grupo, ident)]
    medidas = st.multiselect(
        "Medidas numéricas", disponiveis, default=[x for x in candidatas if x in disponiveis]
    )
    with st.expander("Unidades de medida"):
        comum = st.text_input("Unidade comum às medidas", placeholder="Ex.: mg/dL")
        diferentes = st.multiselect("Medidas com outra unidade", medidas)
        unidades = {m: comum for m in medidas}
        for m in diferentes:
            unidades[m] = st.text_input(f"Unidade de {m}", key=f"unidade_{m}")
    invalidos = 0
    vazias = []
    for m in medidas:
        if m not in pendente["convertidas"]:
            x = converter(df[m], decimal)
            pendente["convertidas"][m] = x, int((df[m].notna() & x.isna()).sum()), not x.notna().any()
        x, falhas, vazia = pendente["convertidas"][m]
        invalidos += falhas
        if vazia:
            vazias.append(m)
        df[m] = x
    permitir = True
    if invalidos:
        permitir = st.checkbox(f"Tratar {invalidos} valores não numéricos ou infinitos como ausentes")
    if vazias:
        st.info("Sem valores numéricos válidos: " + ", ".join(vazias))
    if st.button(
        "Confirmar e explorar", type="primary", disabled=not medidas or bool(vazias) or not permitir
    ):
        meta = {
            "arquivo": nome,
            "origem": "Exemplo didático" if pendente["exemplo"] else "Upload",
            "sha256": sha256(bruto).hexdigest(),
            "aba": aba,
            "decimal": decimal,
            "separador": sep if aba is None else None,
            "codificação": codificacao if aba is None else None,
            "grupo": grupo,
            "identificador": ident,
            "medidas": medidas,
            "unidades": unidades,
            "valores convertidos em ausentes": invalidos,
        }
        instalar_base(df, meta)
        estado.pop("pendente", None)
        st.rerun()


def explorar():
    estudo = estado.estudo
    df = estudo["bases"]["Original"]["df"]
    st.title("Explore a base importada")
    st.caption(
        f"{estudo['meta']['origem']} · {estudo['meta']['arquivo']} · Original · {len(df)} linhas × {len(df.columns)} colunas"
    )
    with st.container(horizontal=True):
        link("Amostragem", "Gerar uma amostra →")
        link("Posição e dispersão", "Analisar medidas →")
        if st.button("Trocar de base"):
            estado.etapa = 1
            st.rerun()
    gerenciar_estudo(estudo)
    visao = st.radio(
        "Inspeção",
        ["Primeiras linhas", "Últimas linhas", "Colunas e qualidade", "Resumo numérico"],
        horizontal=True,
    )
    if visao == "Colunas e qualidade":
        tabela = pd.DataFrame(
            {
                "Coluna": df.columns,
                "Tipo": df.dtypes.astype(str).values,
                "Ausentes": df.isna().sum().values,
                "Valores únicos": df.nunique().values,
            }
        )
    elif visao == "Resumo numérico":
        tabela = df[estudo["meta"]["medidas"]].describe().rename_axis("Estatística").reset_index()
    else:
        tabela = df.head(10) if visao == "Primeiras linhas" else df.tail(10)
    resultado(tabela, metadados(estudo, "Original", inspeção=visao), "base")


with st.container(key="apresentacao"):
    st.write(
        "O SIADE é um projeto de iniciação científica em Biomedicina da UDF, com apoio da FAPDF. Ele ajuda estudantes e pesquisadores a explorar dados, comparar amostras e analisar sequências genômicas."
    )
    if st.button("Conheça o projeto", type="tertiary"):
        sobre()
lateral, conteudo = st.columns([1, 5.5], gap="medium")
with lateral:
    trilha(estado.etapa)
with conteudo:
    if estado.etapa == 1:
        origem()
    elif estado.etapa == 2:
        conferir()
    else:
        explorar()
