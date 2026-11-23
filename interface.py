"""Navegação, dados da sessão e exportações compartilhadas pelas páginas do SIADE."""
from datetime import datetime
from html import escape
from io import BytesIO
import json
from pathlib import Path
from uuid import uuid4

import pandas as pd
import streamlit as st
from matplotlib.figure import Figure


RAIZ = Path(__file__).resolve().parent
PAGINAS = {
    "Base de dados": "1_BASE.py",
    "Amostragem": "pages/2_AMOSTRAGEM.py",
    "Frequências": "pages/3_DISTRIBUIÇÃO DE FREQUÊNCIA.py",
    "Posição e dispersão": "pages/4_POSIÇÃO E DISPERSÃO.py",
    "Distribuições": "pages/5_DISTRIBUIÇÃO ESTATÍSTICA.py",
    "Inferência": "pages/6_INTERVALO DE CONFIANÇA E TESTE DE HIPOTESE.py",
    "Visualização": "pages/7_VISUALIZAÇÃO.py",
    "Genômica": "pages/8_GENÔMICA.py",
    "Bioinformática": "pages/9_BIOINFORMÁTICA.py",
}
CIANO = "#32e4df"


@st.dialog("Sobre o projeto")
def sobre():
    st.markdown(
        "**Análise de Bases de Dados Genômicos e Desenvolvimento de Ferramentas Computacionais Para as Ciências Biomédicas**"
    )
    st.write(
        "Projeto de iniciação científica do curso de Biomedicina do Centro Universitário do Distrito Federal (UDF), com apoio da Fundação de Apoio à Pesquisa do Distrito Federal (FAPDF)."
    )
    st.write(
        "O SIADE aproxima estudantes e pesquisadores da exploração de dados biomédicos, da amostragem, da inferência estatística e da análise descritiva de sequências."
    )
    st.markdown("**Bolsista**  \nKennedy Anderson Nascimento Santos")
    st.markdown("**Orientador**  \nProf. Dr. Adriano Rios da Silva Santana Leite")
    st.caption("Período do projeto · 01/10/2023 a 01/10/2024")


def link(pagina, label=None):
    st.page_link(PAGINAS[pagina], label=label or pagina)


def configurar_pagina(titulo):
    st.set_page_config(
        page_title=f"{titulo} · SIADE",
        page_icon=str(RAIZ / "favicon_io/favicon.ico"),
        layout="wide",
        initial_sidebar_state="collapsed",
    )
    st.html(RAIZ / "css/estilo.css")
    with st.container(key="cabecalho"):
        marca, menu, projeto, logos = st.columns([5, 1.35, 1.8, 1.65], vertical_alignment="center")
        marca.html(
            '<div class="marca"><b><i aria-hidden="true"><u></u><u></u><u></u></i> SIADE</b><span>Sistema de Análise de Dados e Estatística</span></div>'
        )
        with menu.popover("Módulos", width="stretch"):
            for pagina in PAGINAS:
                link(pagina)
        if projeto.button("Sobre o projeto", width="stretch"):
            sobre()
        with logos:
            udf, fap = st.columns(2, vertical_alignment="center")
            udf.image(str(RAIZ / "logo_udf_online_branco.png"), width=66)
            fap.image(str(RAIZ / "fap.jpg"), width=62)
    if titulo != "Base de dados":
        st.title(titulo)


def ajuda(texto):
    with st.expander("Entenda o método"):
        st.write(texto)


def aviso_dados():
    st.caption(
        "O arquivo é processado no servidor da aplicação. Envie dados sintéticos ou autorizados para divulgação. Remova identificadores pessoais, inclusive do nome do arquivo e de cabeçalhos FASTA."
    )


def limpar_sessao():
    for chave in list(st.session_state):
        del st.session_state[chave]


def gerenciar_estudo(estudo):
    bases = estudo["bases"]
    with st.expander("Versões e dados da sessão"):
        memoria = sum(item["df"].memory_usage(deep=True).sum() for item in bases.values())
        st.caption(
            f"{len(bases)} de 8 versões · tabelas ocupam aproximadamente {memoria / 1024**2:.1f} MiB. Recarregar a sessão pode encerrar o estudo."
        )
        pais = {h["origem"] for item in bases.values() for h in item["historico"]}
        folhas = [v for v in bases if v != "Original" and v not in pais]
        if folhas:
            escolha = st.selectbox("Versão derivada a remover", folhas)
            if st.button("Remover versão selecionada"):
                del bases[escolha]
                if estudo["ativo"] == escolha:
                    estudo["ativo"] = "Original"
                st.session_state.pop("sorteio", None)
                st.rerun()
        st.button("Encerrar estudo e limpar dados", on_click=limpar_sessao)


def instalar_base(df, meta):
    st.session_state.estudo = {
        "id": uuid4().hex,
        "meta": meta,
        "ativo": "Original",
        "bases": {"Original": {"df": df.reset_index(drop=True), "historico": []}},
    }
    st.session_state.pop("sorteio", None)
    st.session_state.etapa = 3


def derivar(estudo, origem, df, nome, parametros):
    memoria = sum(v["df"].memory_usage(deep=True).sum() for v in estudo["bases"].values())
    if len(estudo["bases"]) >= 8 or memoria + df.memory_usage(deep=True).sum() > 96 * 1024**2:
        st.warning("O estudo atingiu o limite de versões ou memória. Remova uma versão na página Base.")
        st.stop()
    numero = estudo.get("sequencia", len(estudo["bases"]))
    chave = f"{numero:02d} · {nome}"
    estudo["sequencia"] = numero + 1
    estudo["bases"][chave] = {
        "df": df,
        "historico": [
            *estudo["bases"][origem]["historico"],
            {"origem": origem, "versão": chave, **parametros},
        ],
    }
    estudo["ativo"] = chave
    return chave


def dados(pagina):
    estudo = st.session_state.get("estudo")
    if not estudo:
        st.info("Escolha uma planilha ou a base de exemplo para iniciar esta análise.")
        link("Base de dados", "Escolher base de dados")
        st.stop()
    nomes = list(estudo["bases"])
    # A chave inclui a versão ativa para que uma nova amostra apareça imediatamente em outras telas.
    seletor = f"versao_{pagina}_{estudo['id']}_{estudo['ativo']}"
    nome = st.selectbox("Base ou amostra", nomes, index=nomes.index(estudo["ativo"]), key=seletor)
    if estudo["ativo"] != nome:
        estudo["ativo"] = nome
        st.rerun()
    df = estudo["bases"][nome]["df"]
    st.caption(
        f"{estudo['meta']['arquivo']} · {nome} · {len(df):,} de {len(estudo['bases']['Original']['df']):,} linhas"
    )
    return estudo, nome, df


def medida(estudo):
    return st.selectbox("Medida", estudo["meta"]["medidas"])


def unidade(estudo, coluna):
    return estudo["meta"].get("unidades", {}).get(coluna, "")


def eixo(estudo, coluna):
    u = unidade(estudo, coluna)
    return f"{coluna} ({u})" if u else coluna


def metadados(estudo, nome, **opcoes):
    return {
        **estudo["meta"],
        "versão": nome,
        "linhas da versão": len(estudo["bases"][nome]["df"]),
        "histórico": estudo["bases"][nome]["historico"],
        **opcoes,
    }


def nova_figura(titulo, xlabel="", ylabel=""):
    fig = Figure(figsize=(8, 4.3), layout="constrained", facecolor="#111719")
    ax = fig.subplots()
    ax.set_facecolor("#111719")
    ax.set_title(titulo, color="#f3f7f6", loc="left", pad=14, wrap=True)
    ax.set_xlabel(xlabel, color="#d7e2e2")
    ax.set_ylabel(ylabel, color="#d7e2e2")
    ax.tick_params(colors="#d7e2e2", labelsize=9)
    for spine in ax.spines.values():
        spine.set_color("#415255")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#354345", linewidth=0.6)
    return fig, ax


def csv_planilha(tabela):
    def literal(v):
        if isinstance(v, str) and (
            v.lstrip().startswith(("=", "+", "-", "@")) or v.startswith(("\t", "\r", "\n"))
        ):
            return "'" + v
        return v

    copia = tabela.copy(deep=False)
    for i, dtype in enumerate(tabela.dtypes):
        if (
            pd.api.types.is_object_dtype(dtype)
            or pd.api.types.is_string_dtype(dtype)
            or isinstance(dtype, pd.CategoricalDtype)
        ):
            copia.isetitem(i, tabela.iloc[:, i].map(literal))
    copia.columns = [literal(v) for v in tabela.columns]
    return copia.to_csv(index=False, sep=";", decimal=",").encode("utf-8-sig")


def figura_png(figura):
    buf = BytesIO()
    figura.savefig(buf, format="png", dpi=160)
    return buf.getvalue()


def resultado(tabela, meta, prefixo, figura=None):
    if figura is not None:
        st.pyplot(figura, width="stretch")
    st.dataframe(tabela, hide_index=True, width="stretch")
    completo = st.checkbox(
        "Incluir origem, cabeçalhos e parâmetros detalhados no resumo",
        key=f"detalhes_{prefixo}",
        help="O CSV e o PNG contêm os dados exibidos. Confira seus rótulos antes de compartilhar.",
    )
    registro = {
        **(
            meta
            if completo
            else {
                k: meta[k]
                for k in (
                    "método",
                    "classes",
                    "alfa",
                    "confiança",
                    "população-alvo",
                    "cenário",
                    "semente",
                    "testes",
                    "ordem_sistematica",
                )
                if k in meta
            }
        ),
        "SIADE": "2.0.0",
        "gerado em": datetime.now().astimezone().isoformat(timespec="seconds"),
        "linhas do resultado": len(tabela),
        "módulo": prefixo,
    }
    # O resumo inclui valores escalares; tabelas extensas acompanham o resumo pelo CSV.
    if completo and len(tabela) <= 100:
        registro["resultado"] = json.loads(tabela.to_json(orient="records", force_ascii=False))
    with st.container(horizontal=True):
        st.download_button(
            "Tabela CSV",
            lambda: csv_planilha(tabela),
            f"{prefixo}.csv",
            "text/csv",
            key=f"csv_{prefixo}",
            on_click="ignore",
        )
        if figura is not None:
            st.download_button(
                "Figura PNG",
                lambda: figura_png(figura),
                f"{prefixo}.png",
                "image/png",
                key=f"png_{prefixo}",
                on_click="ignore",
            )
        st.download_button(
            "Resumo da análise",
            json.dumps(registro, ensure_ascii=False, indent=2, default=str),
            f"{prefixo}.json",
            "application/json",
            key=f"json_{prefixo}",
            on_click="ignore",
        )


def trilha(etapa):
    itens = []
    for n, label in enumerate(("Origem", "Conferência", "Exploração"), 1):
        estado = "atual" if n == etapa else "concluido" if n < etapa else ""
        atual = ' aria-current="step"' if n == etapa else ""
        itens.append(f'<li class="{estado}"{atual}><b>{n}</b>{escape(label)}</li>')
    st.html(
        '<nav class="trilha" aria-label="Etapas de importação"><strong>Importação</strong><ol>'
        + "".join(itens)
        + "</ol></nav>"
    )
