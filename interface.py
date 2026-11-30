"""Navegação lateral (Tema Escuro / Tema Claro), gestão de sessão, KPIs e exportação 300 DPI do SIADE 3.0."""
import base64
from datetime import datetime
from html import escape
from io import BytesIO
import json
import os
from pathlib import Path
from uuid import uuid4

import pandas as pd
import streamlit as st
from matplotlib.figure import Figure


from importacao import CSV_MB, MODO_CLOUD, XLSX_MB


RAIZ = Path(__file__).resolve().parent
MAX_VERSOES = 8 if MODO_CLOUD else 24
MAX_MEMORIA_MB = 320 if MODO_CLOUD else 1536

PAGINAS = {
    "Base de dados": "1_BASE.py",
    "Amostragem": "pages/2_AMOSTRAGEM.py",
    "Frequências": "pages/3_DISTRIBUIÇÃO DE FREQUÊNCIA.py",
    "Posição e dispersão": "pages/4_POSIÇÃO E DISPERSÃO.py",
    "Distribuições": "pages/5_DISTRIBUIÇÃO ESTATÍSTICA.py",
    "Inferência": "pages/6_INTERVALO DE CONFIANÇA E TESTE DE HIPOTESE.py",
    "Visualização": "pages/7_VISUALIZAÇÃO.py",
    "QC e Normalização Ômica": "pages/10_QC E NORMALIZAÇÃO ÔMICA.py",
    "Efeito de Lote": "pages/11_EFEITO DE LOTE.py",
    "Bioinformática": "pages/9_BIOINFORMÁTICA.py",
    "Complexos Proteicos": "pages/12_COMPLEXOS PROTEICOS.py",
    "Genômica": "pages/8_GENÔMICA.py",
}

SECOES_MENU = [
    ("Entrada de Dados", [
        ("Base de dados", "1. Base & Desenho do Estudo"),
    ]),
    ("Eixo 1 · Bioestatística", [
        ("Amostragem", "2. Amostragem Probabilística"),
        ("Frequências", "3. Descritiva & Frequências"),
        ("Distribuições", "4. Distribuições & Q-Q Plot"),
        ("Inferência", "5. Inferência & Grupos"),
        ("Visualização", "5b. Visualização Exploratória"),
    ]),
    ("Eixo 2 · Bioinformática Ômica", [
        ("QC e Normalização Ômica", "6. QC, Ausentes & Normalização"),
        ("Efeito de Lote", "7. Efeito de Lote (Batch Effect)"),
        ("Bioinformática", "8. Abundância Diferencial & FDR"),
        ("Complexos Proteicos", "9. Redes & Complexos Proteicos"),
        ("Genômica", "10. Sequências FASTA & Peptídeos"),
    ]),
]

CIANO = "#22d3ee"
ESMERALDA = "#34d399"
AMBAR = "#fbbf24"
CORAL = "#fb7185"
VIOLETA = "#a78bfa"
PALETA_GRUPOS = (CIANO, ESMERALDA, AMBAR, CORAL, VIOLETA, "#38bdf8", "#f472b6", "#a3e635")
PALETA_GRUPOS_CLARO = ("#0284c7", "#059669", "#d97706", "#e11d48", "#7c3aed", "#0d9488", "#db2777", "#4f46e5")


def tema_claro_ativo() -> bool:
    return st.session_state.get("tema_siade", "Escuro") == "Claro"


def cores_tema() -> dict:
    """Retorna tokens cromáticos adaptados ao tema ativo (Escuro Deep Biotech vs. Claro Clean Lab)."""
    if tema_claro_ativo():
        return {
            "claro": True,
            "fundo_fig": "#ffffff",
            "fundo_leg": "#f8fafc",
            "texto": "#0f172a",
            "label": "#334155",
            "tick": "#475569",
            "spine": "#cbd5e1",
            "grid": "#e2e8f0",
            "contraste": "#0f172a",
            "borda_barra": "#ffffff",
            "ciano": "#0284c7",
            "esmeralda": "#059669",
            "ambar": "#d97706",
            "coral": "#e11d48",
            "violeta": "#7c3aed",
            "neutro": "#94a3b8",
            "paleta": PALETA_GRUPOS_CLARO,
        }
    return {
        "claro": False,
        "fundo_fig": "#131f2e",
        "fundo_leg": "#131f2e",
        "texto": "#f1f5f9",
        "label": "#cbd5e1",
        "tick": "#94a3b8",
        "spine": "#2e4763",
        "grid": "#22354c",
        "contraste": "#ffffff",
        "borda_barra": "#0b1118",
        "ciano": CIANO,
        "esmeralda": ESMERALDA,
        "ambar": AMBAR,
        "coral": CORAL,
        "violeta": VIOLETA,
        "neutro": "#64748b",
        "paleta": PALETA_GRUPOS,
    }


@st.cache_data
def _logo_b64(arquivo: str, mime: str) -> str:
    caminho = RAIZ / arquivo
    if not caminho.exists():
        return ""
    return f"data:{mime};base64," + base64.b64encode(caminho.read_bytes()).decode("ascii")


@st.dialog("Sobre o projeto SIADE")
def sobre():
    st.markdown(
        "**Análise de Bases de Dados Genômicos, Bioestatística e Ferramentas Computacionais para Bioinformática Ômica**"
    )
    st.write(
        "Iniciado como projeto de Iniciação Científica (PIBIC) no curso de Biomedicina do Centro Universitário do Distrito Federal (UDF), com apoio da FAPDF, e expandido para fluxos de Proteômica Quantitativa e Bioinformática."
    )
    st.markdown("**Autor / Pesquisador:** Kennedy Anderson Nascimento Santos")
    st.markdown("**Orientador PIBIC:** Prof. Dr. Adriano Rios da Silva Santana Leite")
    st.caption("SIADE 3.0 · Bioestatística Clássica & Bioinformática Ômica")


def link(pagina, label=None):
    st.page_link(PAGINAS[pagina], label=label or pagina)


def _alternar_tema_callback():
    escolha = st.session_state.get("_widget_tema_sidebar")
    if escolha in ("Escuro", "Claro"):
        st.session_state["tema_siade"] = escolha


def _render_sidebar():
    st.session_state.setdefault("tema_siade", "Escuro")

    with st.sidebar:
        st.html(
            """
            <div>
              <div class="siade-brand">
                <span class="siade-bars"><span></span><span></span><span></span></span>
                <span class="siade-brand-title">SIADE</span>
                <span class="siade-version-pill">v3.0</span>
              </div>
              <div class="siade-brand-sub">Bioestatística &amp; Bioinformática Ômica</div>
            </div>
            """
        )

        # Botão de alternância de tema no topo da barra lateral
        st.segmented_control(
            "Tema da aplicação",
            options=["Escuro", "Claro"],
            default=st.session_state["tema_siade"],
            selection_mode="single",
            required=True,
            format_func=lambda v: "🌙 Escuro" if v == "Escuro" else "☀️ Claro",
            key="_widget_tema_sidebar",
            on_change=_alternar_tema_callback,
            label_visibility="collapsed",
            width="stretch",
        )

        estudo = st.session_state.get("estudo")
        if estudo:
            df_ativo = estudo["bases"][estudo["ativo"]]["df"]
            st.html(
                f"""
                <div class="siade-study-box">
                  <div class="siade-study-label">Estudo Ativo na Sessão</div>
                  <div class="siade-study-file">{escape(str(estudo['meta']['arquivo']))}</div>
                  <div class="siade-study-dim">{len(df_ativo):,} linhas × {len(df_ativo.columns)} colunas</div>
                </div>
                """
            )
            nomes_versoes = list(estudo["bases"].keys())
            escolhida = st.selectbox(
                "Versão ativa do pipeline",
                nomes_versoes,
                index=nomes_versoes.index(estudo["ativo"]),
                key=f"sb_versao_{estudo['id']}_{len(nomes_versoes)}",
                label_visibility="collapsed",
            )
            if escolhida != estudo["ativo"]:
                estudo["ativo"] = escolhida
                st.rerun()

        for titulo_secao, itens in SECOES_MENU:
            st.html(f'<div class="siade-nav-section">{escape(titulo_secao)}</div>')
            for chave_pag, rotulo_pag in itens:
                st.page_link(PAGINAS[chave_pag], label=rotulo_pag, width="stretch")

        st.divider()
        udf_src = _logo_b64("logo_udf_online_branco.png", "image/png")
        fap_src = _logo_b64("fap.jpg", "image/jpeg")
        if udf_src or fap_src:
            st.html(
                f"""
                <div style="font-size:0.65rem;font-weight:700;letter-spacing:0.06em;color:#64748b;margin-bottom:6px;">
                  APOIO INSTITUCIONAL · PESQUISA
                </div>
                <div style="display:grid;grid-template-columns:1fr 1fr;gap:8px;margin-bottom:8px;">
                  <div class="siade-logo-dark">
                    <img src="{udf_src}" alt="UDF" style="max-height:38px;max-width:100%;object-fit:contain;" />
                  </div>
                  <div class="siade-logo-light">
                    <img src="{fap_src}" alt="FAPDF" style="max-height:38px;max-width:100%;object-fit:contain;" />
                  </div>
                </div>
                """
            )
        if st.button("Sobre o projeto", width="stretch", key="btn_sobre_sidebar"):
            sobre()


def configurar_pagina(titulo: str, subtitulo: str = "", eixo_tag: str = "") -> None:
    st.set_page_config(
        page_title=f"{titulo} · SIADE",
        page_icon=str(RAIZ / "favicon_io/favicon.ico"),
        layout="wide",
        initial_sidebar_state="expanded",
    )
    st.html(RAIZ / "css/estilo.css")
    _render_sidebar()

    if tema_claro_ativo():
        st.html(RAIZ / "css/estilo_claro.css")
        base_nativa = getattr(getattr(st, "context", None), "theme", None)
        if getattr(base_nativa, "type", "dark") == "dark":
            # Converte o canvas nativo do st.dataframe para fundo claro e texto escuro mantendo matizes
            st.html(
                "<style>[data-testid='stDataFrame'] { filter: invert(0.94) hue-rotate(180deg); border-radius: 8px; border: 1px solid #cbd5e1; }</style>"
            )

    if not eixo_tag:
        eh_omica = titulo in (
            "QC e Normalização Ômica",
            "Efeito de Lote",
            "Bioinformática",
            "Complexos Proteicos",
            "Genômica",
        ) or any(p in titulo for p in ("Ômica", "Lote", "Abundância", "Complexos", "FASTA"))
        eixo_tag = "EIXO 2 · BIOINFORMÁTICA ÔMICA" if eh_omica else (
            "ENTRADA DE DADOS" if titulo == "Base de dados" else "EIXO 1 · BIOESTATÍSTICA"
        )

    classe_cor = "siade-axis-violet" if "EIXO 2" in eixo_tag else "siade-axis-cyan"
    col_head, col_modo = st.columns([3.4, 1.3], vertical_alignment="center")
    with col_head:
        st.html(
            f'<div><span class="siade-axis-pill {classe_cor}">{escape(eixo_tag)}</span>'
            f'<span class="siade-page-sub">{escape(subtitulo)}</span></div>'
        )
        if titulo != "Base de dados":
            st.title(titulo)
    with col_modo:
        st.toggle(
            "Exportar figuras em Fundo Branco (300 DPI)",
            value=tema_claro_ativo(),
            key="modo_artigo_branco",
            help="Gera o arquivo PNG em 300 DPI com fundo branco acadêmico pronto para artigos e dissertação.",
        )


def render_kpis(itens: list[dict]) -> None:
    ct = cores_tema()
    mapa_hex = {
        "cyan": ct["ciano"],
        "emerald": ct["esmeralda"],
        "amber": ct["ambar"],
        "coral": ct["coral"],
        "violet": ct["violeta"],
    }
    blocos = []
    for it in itens:
        cor_nome = it.get("cor", "cyan")
        cor_borda = mapa_hex.get(cor_nome, ct["ciano"])
        badge_html = (
            f'<span class="siade-badge badge-{cor_nome}">{escape(str(it["badge"]))}</span>'
            if it.get("badge")
            else ""
        )
        sub_html = f'<span>{escape(str(it.get("sub", "")))}</span>' if it.get("sub") else ""
        blocos.append(
            f"""
            <div class="siade-kpi" style="border-left-color:{cor_borda};">
              <div class="siade-kpi-title">{escape(str(it['titulo']))}</div>
              <div class="siade-kpi-val">{escape(str(it['valor']))}</div>
              <div class="siade-kpi-foot">{badge_html}{sub_html}</div>
            </div>
            """
        )
    st.html('<div class="siade-kpi-grid">' + "".join(blocos) + "</div>")


def banner_cientifico(texto: str, alerta: bool = False) -> None:
    cls = "siade-banner siade-banner-warn" if alerta else "siade-banner"
    icone = "⚠" if alerta else "✓"
    st.html(f'<div class="{cls}"><strong>{icone}</strong> {escape(texto)}</div>')


def ajuda(texto):
    with st.expander("📐 Entenda o método e os pressupostos"):
        st.write(texto)


def aviso_dados():
    st.caption(
        f"Suporte a bases biomédicas e matrizes ômicas até {CSV_MB} MiB (CSV/TSV) e {XLSX_MB} MiB (Excel). Remova dados pessoais sensíveis antes de compartilhar exportações."
    )


def limpar_sessao():
    tema_salvo = st.session_state.get("tema_siade", "Escuro")
    for chave in list(st.session_state):
        del st.session_state[chave]
    st.session_state["tema_siade"] = tema_salvo
    st.session_state["estudo_encerrado"] = True


def gerenciar_estudo(estudo):
    bases = estudo["bases"]
    with st.expander(f"🌳 Histórico do Pipeline e Versões na Sessão ({len(bases)}/{MAX_VERSOES})"):
        memoria = sum(item["df"].memory_usage(deep=True).sum() for item in bases.values())
        st.caption(
            f"{len(bases)} de {MAX_VERSOES} versões ativas · memória ocupada: {memoria / 1024**2:.1f} MiB."
        )
        linhas_hist = []
        for nome_v, item_v in bases.items():
            ult = item_v["historico"][-1] if item_v["historico"] else {"origem": "—"}
            linhas_hist.append(
                {
                    "Versão": nome_v,
                    "Linhas": len(item_v["df"]),
                    "Colunas": len(item_v["df"].columns),
                    "Origem imediata": ult.get("origem", "Upload/Exemplo"),
                    "Ativa": "Sim" if estudo["ativo"] == nome_v else "",
                }
            )
        st.dataframe(pd.DataFrame(linhas_hist), hide_index=True, width="stretch")

        pais = {h["origem"] for item in bases.values() for h in item["historico"]}
        folhas = [v for v in bases if v != "Original" and v not in pais]
        if folhas:
            c1, c2 = st.columns([2, 1])
            escolha = c1.selectbox("Versão derivada a remover", folhas)
            if c2.button("Remover versão selecionada", width="stretch"):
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
    if (
        len(estudo["bases"]) >= MAX_VERSOES
        or memoria + df.memory_usage(deep=True).sum() > MAX_MEMORIA_MB * 1024**2
    ):
        st.warning("O estudo atingiu o limite de versões em memória. Remova versões antigas na página Base.")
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
    if not estudo and not st.session_state.get("estudo_encerrado"):
        from importacao import carregar_exemplo_padrao, diagnosticar_colunas_auto

        df_p, nome_p, hash_p = carregar_exemplo_padrao()
        diag = diagnosticar_colunas_auto(df_p)
        instalar_base(
            df_p,
            {
                "arquivo": nome_p,
                "origem": "Exemplo Padrão (100k Células)",
                "sha256": hash_p,
                "aba": None,
                "decimal": ".",
                "separador": ",",
                "codificação": "utf-8",
                "grupo": diag["grupo"],
                "lote": diag["lote"],
                "identificador": diag["identificador"],
                "medidas": diag["medidas"],
                "unidades": {m: "" for m in diag["medidas"]},
                "valores convertidos em ausentes": 0,
            },
        )
        estudo = st.session_state.get("estudo")
    if not estudo:
        st.info("Carregue uma planilha ou selecione uma das bases demonstrativas na página inicial para começar.")
        link("Base de dados", "Ir para 1. Base & Desenho do Estudo →")
        st.stop()
    nomes = list(estudo["bases"])
    seletor = f"versao_{pagina}_{estudo['id']}_{estudo['ativo']}"
    nome = st.selectbox("Base ou versão do pipeline", nomes, index=nomes.index(estudo["ativo"]), key=seletor)
    if estudo["ativo"] != nome:
        estudo["ativo"] = nome
        st.rerun()
    df = estudo["bases"][nome]["df"]
    st.caption(
        f"Arquivo: `{estudo['meta']['arquivo']}` · Versão: **{nome}** · {len(df):,} de {len(estudo['bases']['Original']['df']):,} linhas · {len(estudo['meta']['medidas'])} medidas numéricas"
    )
    return estudo, nome, df


def medida(estudo, rotulo="Medida numérica", key=None):
    return st.selectbox(rotulo, estudo["meta"]["medidas"], key=key)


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


def estilizar_eixo(ax, titulo="", xlabel="", ylabel="", ct=None):
    ct = ct or cores_tema()
    ax.set_facecolor(ct["fundo_fig"])
    if titulo:
        ax.set_title(titulo, color=ct["texto"], loc="left", pad=10, fontweight="bold", fontsize=10.5, wrap=True)
    if xlabel:
        ax.set_xlabel(xlabel, color=ct["label"], fontsize=9)
    if ylabel:
        ax.set_ylabel(ylabel, color=ct["label"], fontsize=9)
    ax.tick_params(colors=ct["tick"], labelsize=8.5)
    for spine in ax.spines.values():
        spine.set_color(ct["spine"])
    ax.set_axisbelow(True)
    ax.grid(True, linestyle="--", color=ct["grid"], linewidth=0.6, alpha=0.85)


def estilizar_legenda(ax, fontsize=8.0, loc=None):
    ct = cores_tema()
    if loc is None:
        n_pts = sum(len(col.get_offsets()) for col in ax.collections if hasattr(col, "get_offsets"))
        if n_pts > 2000:
            loc = "upper right"
    kwargs = {"facecolor": ct["fundo_leg"], "edgecolor": ct["spine"], "labelcolor": ct["texto"], "fontsize": fontsize}
    if loc:
        kwargs["loc"] = loc
    return ax.legend(**kwargs)


def nova_figura(titulo, xlabel="", ylabel="", figsize=(8.2, 4.4)):
    ct = cores_tema()
    fig = Figure(figsize=figsize, layout="constrained", facecolor=ct["fundo_fig"])
    ax = fig.subplots()
    estilizar_eixo(ax, titulo, xlabel, ylabel, ct)
    return fig, ax


def nova_grade_figuras(nrows=1, ncols=2, figsize=(11.8, 4.6), sharey=False):
    ct = cores_tema()
    fig = Figure(figsize=figsize, layout="constrained", facecolor=ct["fundo_fig"])
    axes = fig.subplots(nrows, ncols, sharey=sharey)
    for ax in (axes.ravel() if hasattr(axes, "ravel") else [axes]):
        estilizar_eixo(ax, ct=ct)
    return fig, axes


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
    copia.columns = [literal(v) for v in copia.columns]
    return copia.to_csv(index=False, sep=";", decimal=",").encode("utf-8-sig")


def figura_png(figura: Figure) -> bytes:
    """Exporta figura em 180 DPI (tema escuro) ou 300 DPI em fundo branco acadêmico."""
    modo_artigo = bool(st.session_state.get("modo_artigo_branco", False)) or tema_claro_ativo()
    buf = BytesIO()
    if not modo_artigo:
        figura.savefig(buf, format="png", dpi=180, facecolor=figura.get_facecolor())
        return buf.getvalue()

    if tema_claro_ativo():
        figura.savefig(buf, format="png", dpi=300, facecolor="#ffffff")
        return buf.getvalue()

    bg_orig = figura.get_facecolor()
    estados_axes = []
    for ax in figura.axes:
        estados_axes.append(
            (
                ax,
                ax.get_facecolor(),
                ax.title.get_color(),
                ax.xaxis.label.get_color(),
                ax.yaxis.label.get_color(),
                [sp.get_edgecolor() for sp in ax.spines.values()],
            )
        )
        ax.set_facecolor("#ffffff")
        ax.title.set_color("#0f172a")
        ax.xaxis.label.set_color("#1e293b")
        ax.yaxis.label.set_color("#1e293b")
        ax.tick_params(colors="#334155")
        for sp in ax.spines.values():
            sp.set_color("#94a3b8")
        leg = ax.get_legend()
        if leg is not None:
            leg.get_frame().set_facecolor("#f8fafc")
            for txt in leg.get_texts():
                txt.set_color("#0f172a")

    try:
        figura.patch.set_facecolor("#ffffff")
        figura.savefig(buf, format="png", dpi=300, facecolor="#ffffff")
    finally:
        figura.patch.set_facecolor(bg_orig)
        for ax, fc, tc, xlc, ylc, sp_cols in estados_axes:
            ax.set_facecolor(fc)
            ax.title.set_color(tc)
            ax.xaxis.label.set_color(xlc)
            ax.yaxis.label.set_color(ylc)
            ax.tick_params(colors="#94a3b8")
            for sp, sc in zip(ax.spines.values(), sp_cols):
                sp.set_color(sc)
            leg = ax.get_legend()
            if leg is not None:
                leg.get_frame().set_facecolor("#131f2e")
                for txt in leg.get_texts():
                    txt.set_color("#f1f5f9")
    return buf.getvalue()


def resultado(tabela, meta, prefixo, figura=None, mostrar_abas=False):
    max_tela = 5_000
    tabela_tela = tabela.head(max_tela) if len(tabela) > max_tela else tabela
    if mostrar_abas and figura is not None:
        aba_graf, aba_tab = st.tabs(["◆ Visualização Gráfica", "≡ Tabela de Resultados"])
        with aba_graf:
            st.pyplot(figura, width="stretch")
        with aba_tab:
            st.dataframe(tabela_tela, hide_index=True, width="stretch")
            if len(tabela) > max_tela:
                st.caption(f"Exibindo {max_tela:,} de {len(tabela):,} linhas em tela para fluidez; o download CSV exporta a tabela integral.")
    else:
        if figura is not None:
            st.pyplot(figura, width="stretch")
        st.dataframe(tabela_tela, hide_index=True, width="stretch")
        if len(tabela) > max_tela:
            st.caption(f"Exibindo {max_tela:,} de {len(tabela):,} linhas em tela para fluidez; o download CSV exporta a tabela integral.")

    completo = st.checkbox(
        "Incluir origem, cabeçalhos e histórico completo no manifesto JSON",
        key=f"detalhes_{prefixo}",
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
        "SIADE": "3.0.0",
        "gerado em": datetime.now().astimezone().isoformat(timespec="seconds"),
        "linhas do resultado": len(tabela),
        "módulo": prefixo,
    }
    if completo and len(tabela) <= 100:
        registro["resultado"] = json.loads(tabela.to_json(orient="records", force_ascii=False))

    rotulo_png = (
        "Figura PNG (Artigo 300 DPI)"
        if (st.session_state.get("modo_artigo_branco", False) or tema_claro_ativo())
        else "Figura PNG"
    )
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
                rotulo_png,
                lambda: figura_png(figura),
                f"{prefixo}.png",
                "image/png",
                key=f"png_{prefixo}",
                on_click="ignore",
            )
        st.download_button(
            "Manifesto JSON",
            json.dumps(registro, ensure_ascii=False, indent=2, default=str),
            f"{prefixo}.json",
            "application/json",
            key=f"json_{prefixo}",
            on_click="ignore",
        )
