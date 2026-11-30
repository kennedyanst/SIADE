from hashlib import sha256
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile

import pandas as pd
import streamlit as st
from openpyxl.utils.exceptions import InvalidFileException

from fasta import exemplo_fasta_neutrofilos, registros_fasta
from importacao import (
    CSV_MB,
    XLSX_MB,
    abas_excel,
    carregar_exemplo_padrao,
    combinar_matriz_e_metadados,
    converter,
    diagnosticar_colunas_auto,
    exemplo_neutrofilos_complexos,
    exemplo_proteomica_ckd,
    exemplo_single_cell_neutrofilos,
    ler_tabela,
    separador_sugerido,
)
from interface import (
    aviso_dados,
    configurar_pagina,
    gerenciar_estudo,
    instalar_base,
    link,
    metadados,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Base de dados",
    subtitulo="Upload unificado sem etapas bloqueantes · Suporte a Bioestatística e Matrizes Ômicas",
    eixo_tag="ENTRADA DE DADOS",
)
st.title("Base de Dados & Desenho do Estudo")

estado = st.session_state


def _ativar_rapido(
    df_bruto: pd.DataFrame,
    nome: str,
    bruto_bytes: bytes | None,
    origem_str: str,
    decimal: str = ".",
    sep=None,
    aba=None,
    cod=None,
    hash_precalculado: str | None = None,
):
    diag = diagnosticar_colunas_auto(df_bruto, decimal=decimal)
    df = df_bruto.copy()
    medidas_validas = []
    invalidos = 0
    for m in diag["medidas"]:
        if pd.api.types.is_float_dtype(df[m]):
            medidas_validas.append(m)
            continue
        conv = converter(df[m], decimal)
        if conv.notna().any():
            invalidos += int((df[m].notna() & conv.isna()).sum())
            df[m] = conv
            medidas_validas.append(m)

    if not medidas_validas:
        # Tentar todas as colunas caso nenhuma tenha sido óbvia na amostra inicial
        for c in df.columns:
            if c in (diag["identificador"], diag["grupo"], diag["lote"]):
                continue
            conv = converter(df[c], decimal)
            if conv.notna().any():
                df[c] = conv
                medidas_validas.append(c)

    if not medidas_validas:
        raise ValueError("Nenhuma coluna com valores numéricos válidos foi encontrada na tabela.")

    meta = {
        "arquivo": nome,
        "origem": origem_str,
        "sha256": hash_precalculado or sha256(bruto_bytes or b"").hexdigest(),
        "aba": aba,
        "decimal": decimal,
        "separador": sep,
        "codificação": cod,
        "grupo": diag["grupo"],
        "lote": diag["lote"],
        "doador": diag.get("doador"),
        "identificador": diag["identificador"],
        "medidas": medidas_validas,
        "unidades": {m: "" for m in medidas_validas},
        "valores convertidos em ausentes": invalidos,
    }
    instalar_base(df, meta)
    estado.pop("estudo_encerrado", None)
    estado.pop("pendente_upload", None)


# Carrega automaticamente a amostra padrão de 100k células na abertura inicial da aplicação
if "estudo" not in estado and not estado.get("estudo_encerrado") and "pendente_upload" not in estado:
    df_padrao, nome_padrao, hash_padrao = carregar_exemplo_padrao()
    _ativar_rapido(
        df_padrao,
        nome_padrao,
        None,
        "Exemplo Padrão (100k Células)",
        ".",
        ",",
        None,
        "utf-8",
        hash_precalculado=hash_padrao,
    )


def _receber_upload():
    arq = estado.get("uploader_siade3")
    if arq is not None:
        bruto = arq.getvalue()
        nome = arq.name
        try:
            if nome.lower().endswith(".xlsx"):
                abas = abas_excel(bruto)
                if len(abas) == 1:
                    df_lido = ler_tabela(bruto, nome, aba=abas[0])
                    _ativar_rapido(df_lido, nome, bruto, "Upload", ".", None, abas[0], None)
                    return
                estado.pendente_upload = {"nome": nome, "bruto": bruto, "abas": abas}
            else:
                sep = separador_sugerido(bruto)
                dec = "," if sep == ";" else "."
                try:
                    df_lido = ler_tabela(bruto, nome, sep, dec, codificacao="utf-8-sig")
                    cod = "utf-8-sig"
                except UnicodeDecodeError:
                    df_lido = ler_tabela(bruto, nome, sep, dec, codificacao="cp1252")
                    cod = "cp1252"
                _ativar_rapido(df_lido, nome, bruto, "Upload", dec, sep, None, cod)
        except (ValueError, UnicodeError, OSError, BadZipFile, KeyError, InvalidFileException, ParseError) as erro:
            estado.pendente_upload = {"nome": nome, "bruto": bruto, "erro": str(erro)}


# Zona superior: Upload + Exemplos em 1 clique
col_up, col_demo = st.columns([1.35, 1.0], gap="medium")

with col_up.container(border=True):
    st.subheader("Importar Planilha ou Matriz Ômica")
    aviso_dados()
    st.caption(f"CSV / TSV até {CSV_MB} MiB · Excel (.xlsx) até {XLSX_MB} MiB · Auto-detecção instantânea.")
    st.file_uploader(
        "Selecionar arquivo CSV, TSV ou XLSX",
        type=["csv", "tsv", "xlsx"],
        max_upload_size=CSV_MB,
        label_visibility="collapsed",
        key="uploader_siade3",
        on_change=_receber_upload,
    )

with col_demo.container(border=True):
    st.subheader("Bases Demonstrativas em 1 Clique (Foco Proteômica de Neutrófilos)")
    st.caption("Carregue imediatamente coortes de Neutrófilos (Quiescente · Primed · Ativado / Single-Cell) ou Bioestatística:")
    if st.button("Carregar Coorte Neutrófilos & Complexos Proteicos (+FASTA)", width="stretch", type="primary"):
        df_neut = exemplo_neutrofilos_complexos()
        bruto_neut = df_neut.to_csv(index=False).encode("utf-8")
        _ativar_rapido(df_neut, "proteoma_neutrofilos_nprg.csv", bruto_neut, "Coorte Neutrófilos (Quiescente · Primed PAF · Ativado fMLP)", ".", ",", None, "utf-8")
        estado["fasta_referencia"] = registros_fasta(exemplo_fasta_neutrofilos())
        estado["fasta_ref_nome"] = "referencia_neutrofilos_human.fasta"
        st.rerun()
    if st.button("Carregar Single-Cell Neutrófilos (8.000 células · CE-MS / DIA)", width="stretch"):
        df_sc = exemplo_single_cell_neutrofilos()
        bruto_sc = df_sc.to_csv(index=False).encode("utf-8")
        _ativar_rapido(df_sc, "single_cell_neutrofilos_8k.csv", bruto_sc, "Single-Cell Neutrophil Proteomics (CE-MS/DIA)", ".", ",", None, "utf-8")
        st.rerun()
    c_b1, c_b2 = st.columns(2)
    if c_b1.button("Base 100k Leucócitos (Padrão)", width="stretch"):
        df_ex, nome_ex, hash_ex = carregar_exemplo_padrao()
        _ativar_rapido(
            df_ex,
            nome_ex,
            None,
            "Exemplo Padrão (100k Células)",
            ".",
            ",",
            None,
            "utf-8",
            hash_precalculado=hash_ex,
        )
        st.rerun()
    if c_b2.button("Carregar Coorte Proteômica CKD", width="stretch"):
        df_ckd = exemplo_proteomica_ckd()
        bruto_ckd = df_ckd.to_csv(index=False).encode("utf-8")
        _ativar_rapido(df_ckd, "proteoma_ckd_4batches.csv", bruto_ckd, "Coorte Sintética Proteômica", ".", ",", None, "utf-8")
        st.rerun()

with st.expander("🧬 Upload Pareado para Proteômica (Matriz Proteínas × Amostras + Metadados + FASTA opcional)", expanded=False):
    st.caption(
        "Ideal para saídas do MaxQuant, DIA-NN ou FragPipe: envie a matriz com IDs de proteínas nas linhas e amostras nas colunas junto à planilha de metadados (`Sample_ID`, `Condição`, `Lote`, `Réplica`)."
    )
    up1, up2, up3 = st.columns(3)
    arq_mat_p = up1.file_uploader("1. Matriz (Proteínas × Amostras)", type=["csv", "tsv", "xlsx"], key="up_mat_pareado")
    arq_meta_p = up2.file_uploader("2. Metadados das Amostras", type=["csv", "tsv", "xlsx"], key="up_meta_pareado")
    arq_fasta_p = up3.file_uploader("3. FASTA de Referência (Opcional)", type=["fasta", "fa", "fna"], key="up_fasta_pareado")
    if st.button("Integrar Matriz + Metadados e Iniciar Estudo", disabled=(arq_mat_p is None or arq_meta_p is None)):
        try:
            df_comb = combinar_matriz_e_metadados(
                arq_mat_p.getvalue(), arq_mat_p.name, arq_meta_p.getvalue(), arq_meta_p.name
            )
            _ativar_rapido(df_comb, f"{arq_mat_p.name} + {arq_meta_p.name}", arq_mat_p.getvalue(), "Upload Pareado Ômico")
            if arq_fasta_p is not None:
                estado["fasta_referencia"] = registros_fasta(arq_fasta_p.getvalue())
                estado["fasta_ref_nome"] = arq_fasta_p.name
            st.rerun()
        except Exception as exc:
            st.error(f"Erro ao integrar matriz e metadados: {exc}")

# Caso um XLSX tenha múltiplas abas ou um CSV exija ajuste manual de leitura
if "pendente_upload" in estado:
    pend = estado.pendente_upload
    with st.container(border=True):
        st.subheader(f"Configurar leitura de `{pend['nome']}`")
        if "erro" in pend:
            st.warning(f"Ajuste os parâmetros de leitura abaixo ({pend['erro']}).")
        c1, c2, c3, c4 = st.columns(4)
        nome_p, bruto_p = pend["nome"], pend["bruto"]
        if nome_p.lower().endswith(".xlsx"):
            aba_esc = c1.selectbox("Selecione a aba do Excel", pend.get("abas") or abas_excel(bruto_p))
            dec_esc = c2.selectbox("Separador decimal", [".", ","], index=0)
            sep_esc, cod_esc = None, None
        else:
            opcoes_sep = {",": "Vírgula (,)", ";": "Ponto e vírgula (;)", "\t": "Tabulação", "|": "Barra (|)"}
            sep_sug = separador_sugerido(bruto_p)
            sep_esc = c1.selectbox("Separador", list(opcoes_sep), index=list(opcoes_sep).index(sep_sug), format_func=opcoes_sep.get)
            dec_esc = c2.selectbox("Decimal", [".", ","], index=int(sep_esc == ";"))
            cod_esc = c3.selectbox("Codificação", ["utf-8-sig", "cp1252"], format_func=lambda v: "UTF-8" if v == "utf-8-sig" else "Windows-1252")
            aba_esc = None
        transpor = c4.checkbox("Transpor matriz (linhas = proteínas)", value=False)
        if st.button("Confirmar e explorar", type="primary"):
            try:
                df_lido = ler_tabela(bruto_p, nome_p, sep_esc or ",", dec_esc, aba_esc or 0, cod_esc or "utf-8-sig")
                if transpor:
                    id_col = df_lido.columns[0]
                    df_t = df_lido.set_index(id_col).T.reset_index().rename(columns={"index": "ID_Amostra"})
                    df_lido = df_t
                _ativar_rapido(df_lido, nome_p, bruto_p, "Upload", dec_esc, sep_esc, aba_esc, cod_esc)
                st.rerun()
            except Exception as exc:
                st.error(f"Falha ao importar: {exc}")

# Painel ativo quando há um estudo carregado
if "estudo" in estado:
    estudo = estado.estudo
    df = estudo["bases"]["Original"]["df"]
    meta = estudo["meta"]
    medidas_atuais = meta["medidas"]

    total_cel_num = len(df) * max(1, len(medidas_atuais))
    ausentes_num = int(df[medidas_atuais].isna().sum().sum()) if medidas_atuais else 0
    completude = 100.0 * (1.0 - ausentes_num / total_cel_num)
    n_grupos = int(df[meta["grupo"]].nunique(dropna=True)) if meta.get("grupo") else 0
    n_lotes = int(df[meta["lote"]].nunique(dropna=True)) if meta.get("lote") else 0

    render_kpis(
        [
            {
                "titulo": "Registros Carregados",
                "valor": f"{len(df):,}",
                "badge": "Ativo",
                "sub": f"Arquivo: {meta['arquivo']}",
                "cor": "emerald",
            },
            {
                "titulo": "Variáveis Mapeadas",
                "valor": f"{len(medidas_atuais)} num",
                "badge": "Auto-detectado",
                "sub": f"Grupo: {meta.get('grupo') or 'Nenhum'}",
                "cor": "cyan",
            },
            {
                "titulo": "Completude Numérica",
                "valor": f"{completude:.1f}%",
                "badge": "Completa" if ausentes_num == 0 else f"{ausentes_num:,} NA",
                "sub": "Pronta p/ QC ou Descritiva",
                "cor": "emerald" if ausentes_num == 0 else "amber",
            },
            {
                "titulo": "Grupos & Lotes (Batch)",
                "valor": f"{n_grupos} grp · {n_lotes} lotes" if n_lotes else f"{n_grupos} grupos",
                "badge": "Ômica Multi-Batch" if n_lotes >= 2 else "Padrão",
                "sub": f"Batch: {meta.get('lote') or 'Não definido'}",
                "cor": "violet",
            },
        ]
    )

    # Barra horizontal compacta para refinar papéis das colunas a qualquer momento
    with st.expander("⚙ Ajustar mapeamento de Grupo, Doador (Pareamento), Lote Técnico (Batch), ID ou Unidades", expanded=False):
        todas_cols = list(df.columns)
        m1, m2, m3, m4, m5 = st.columns(5)
        op_id = [None, *todas_cols]
        novo_id = m1.selectbox(
            "Identificador da amostra",
            op_id,
            index=op_id.index(meta.get("identificador")) if meta.get("identificador") in op_id else 0,
            format_func=lambda v: v or "Sem identificador",
        )
        op_grp = [None, *[c for c in todas_cols if c != novo_id]]
        novo_grp = m2.selectbox(
            "Coluna de Grupo / Estado",
            op_grp,
            index=op_grp.index(meta.get("grupo")) if meta.get("grupo") in op_grp else 0,
            format_func=lambda v: v or "Sem agrupamento",
        )
        op_don = [None, *[c for c in todas_cols if c not in (novo_id, novo_grp)]]
        novo_don = m3.selectbox(
            "Doador / Pareamento",
            op_don,
            index=op_don.index(meta.get("doador")) if meta.get("doador") in op_don else 0,
            format_func=lambda v: v or "Não pareado",
        )
        op_lote = [None, *[c for c in todas_cols if c not in (novo_id, novo_grp, novo_don)]]
        novo_lote = m4.selectbox(
            "Lote Técnico (Batch)",
            op_lote,
            index=op_lote.index(meta.get("lote")) if meta.get("lote") in op_lote else 0,
            format_func=lambda v: v or "Nenhum lote técnico",
        )
        unid_comum = m5.text_input(
            "Unidade comum (opcional)",
            value=next(iter(meta.get("unidades", {}).values()), ""),
            placeholder="Ex.: Log2 Intensidade",
        )
        candidatas_rest = [c for c in todas_cols if c not in (novo_id, novo_grp, novo_don, novo_lote)]
        default_meds = [c for c in medidas_atuais if c in candidatas_rest] or candidatas_rest
        novas_medidas = st.multiselect("Medidas numéricas ativas", candidatas_rest, default=default_meds)

        if st.button("Salvar mapeamento atualizado", type="primary"):
            df_novo = df.copy()
            for col_m in novas_medidas:
                df_novo[col_m] = converter(df_novo[col_m], meta.get("decimal") or ".")
            estudo["bases"]["Original"]["df"] = df_novo
            meta["identificador"] = novo_id
            meta["grupo"] = novo_grp
            meta["doador"] = novo_don
            meta["lote"] = novo_lote
            meta["medidas"] = novas_medidas
            meta["unidades"] = {c: unid_comum for c in novas_medidas}
            st.success("Mapeamento atualizado!")
            st.rerun()

    gerenciar_estudo(estudo)

    aba1, aba2, aba3, aba4 = st.tabs(
        [
            "≡ Prévia da Base",
            "◈ Qualidade & Ausentes por Coluna",
            "∆ Resumo Descritivo",
            "→ Atalhos Rápidos",
        ]
    )
    with aba1:
        visao_linhas = st.radio("Trecho exibido", ["Primeiras 15 linhas", "Últimas 15 linhas"], horizontal=True)
        tab_prev = df.head(15) if visao_linhas.startswith("Primeiras") else df.tail(15)
        resultado(tab_prev, metadados(estudo, "Original", inspeção=visao_linhas), "base_previa")
    with aba2:
        tab_qual = pd.DataFrame(
            {
                "Coluna": df.columns,
                "Papel": [
                    "ID" if c == meta.get("identificador")
                    else "Grupo" if c == meta.get("grupo")
                    else "Batch (Lote)" if c == meta.get("lote")
                    else "Medida Numérica" if c in medidas_atuais
                    else "Auxiliar"
                    for c in df.columns
                ],
                "Tipo": df.dtypes.astype(str).values,
                "Ausentes": df.isna().sum().values,
                "Ausentes (%)": (df.isna().mean().values * 100.0).round(2),
                "Valores Únicos": df.nunique().values,
            }
        )
        resultado(tab_qual, metadados(estudo, "Original", inspeção="Qualidade"), "base_qualidade")
    with aba3:
        if medidas_atuais:
            tab_desc = df[medidas_atuais].describe().T.reset_index().rename(columns={"index": "Variável"})
            resultado(tab_desc, metadados(estudo, "Original", inspeção="Resumo numérico"), "base_resumo")
    with aba4:
        c_a1, c_a2, c_a3 = st.columns(3)
        with c_a1:
            link("Amostragem", "2. Amostragem Probabilística →")
            link("Inferência", "5. Inferência & Comparação de Grupos →")
        with c_a2:
            link("QC e Normalização Ômica", "6. QC, Ausentes & Normalização Ômica →")
            link("Efeito de Lote", "7. Efeito de Lote (PCA & ComBat) →")
        with c_a3:
            link("Bioinformática", "8. Abundância Diferencial & Volcano Plot →")
            link("Genômica", "9. Sequências FASTA & Peptídeos →")
