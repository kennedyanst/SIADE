from hashlib import sha256
import math
import networkx as nx
import numpy as np
import pandas as pd
import streamlit as st

from fasta import (
    EISENBERG_NORM,
    FASTA_MB,
    MAX_REGISTROS,
    carga_liquida_ph,
    composicao,
    conteudo_gc,
    digestao_triptica,
    encontrar_maior_orf,
    exemplo_fasta_apoe,
    exemplo_fasta_neutrofilos,
    momento_hidrofobico_eisenberg,
    ponto_isoeletrico,
    propriedades_proteina,
    registros_fasta,
)
from interface import (
    ajuda,
    aviso_dados,
    configurar_pagina,
    cores_tema,
    estilizar_legenda,
    nova_figura,
    render_kpis,
    resultado,
)


configurar_pagina(
    "Sequências FASTA, Peptídeos Bioativos & Digestão MS",
    subtitulo="ORFs, digestão tríptica LC-MS/MS, carga/pI, momento hidrofóbico (μH) e projeção em Roda Helicoidal",
    eixo_tag="EIXO 2 · BIOINFORMÁTICA ÔMICA",
)

c_up, c_demo = st.columns([1.35, 1.15], gap="medium")
with c_up.container(border=True):
    st.caption(f"Suporte até {FASTA_MB} MiB e {MAX_REGISTROS:,} registros por arquivo FASTA / multi-FASTA.")
    arquivo = st.file_uploader(
        "Arquivo de nucleotídeos FASTA",
        type=["fasta", "fna", "fa"],
        max_upload_size=FASTA_MB,
    )
with c_demo.container(border=True):
    st.caption("Exemplos integrados (Peptídeos de Defesa de Neutrófilos LL-37 / Grânulos ou CDS APOE):")
    if st.button("Carregar FASTA Neutrófilos (Catelicidina LL-37 / CAMP & Grânulos)", width="stretch", type="primary"):
        st.session_state["fasta_demo_bytes"] = exemplo_fasta_neutrofilos()
        st.session_state["fasta_demo_nome"] = "neutrofilos_ll37_granulos.fasta"
    if st.button("Carregar exemplo FASTA (Gene APOE — Homo sapiens)", width="stretch"):
        st.session_state["fasta_demo_bytes"] = exemplo_fasta_apoe()
        st.session_state["fasta_demo_nome"] = "apoe_cds_homo_sapiens.fasta"

bruto = None
nome_arq = ""
if arquivo is not None:
    bruto = arquivo.getvalue()
    nome_arq = arquivo.name
elif "fasta_demo_bytes" in st.session_state:
    bruto = st.session_state["fasta_demo_bytes"]
    nome_arq = st.session_state["fasta_demo_nome"]

if bruto is None:
    aviso_dados()
    st.info("Envie um arquivo FASTA acima ou clique em **Carregar FASTA Neutrófilos (Catelicidina LL-37 / CAMP & Grânulos)**.")
    st.stop()

try:
    chave = sha256(bruto).hexdigest()
    cache = st.session_state.get("leitura_fasta")
    if cache is None or cache["chave"] != chave:
        cache = {"chave": chave, "registros": registros_fasta(bruto)}
        st.session_state["leitura_fasta"] = cache
    registros = cache["registros"]
except (UnicodeError, ValueError) as erro:
    st.warning(str(erro))
    st.stop()

with st.container(border=True):
    c1, c2, c3 = st.columns([1.8, 1.3, 1.0])
    i = c1.selectbox(
        "Registro FASTA",
        range(len(registros)),
        format_func=lambda j: f"{j+1} · {registros[j][0][:75]} ({len(registros[j][1])} nt)",
    )
    quadro = c2.selectbox(
        "Quadro de tradução",
        ["Maior ORF (AUG → STOP)", "Leitura direta — Fase +1", "Leitura direta — Fase +2", "Leitura direta — Fase +3"],
    )
    cliv_perdidas = c3.selectbox("Tripsina (clivagens perdidas)", [0, 1, 2], index=1)

titulo, seq = registros[i]
gc = conteudo_gc(seq)
orf_info = encontrar_maior_orf(seq)

if quadro == "Maior ORF (AUG → STOP)":
    seq_analise = orf_info["seq_nt"]
    fase_ini = 1
    aa_letras = orf_info["aa_letras"]
    sub_orf = f"Fase +{orf_info['fase']} ({orf_info['inicio']}..{orf_info['fim']})"
else:
    fase_ini = int(quadro[-1])
    seq_analise = seq
    aa_letras = orf_info["aa_letras"]
    sub_orf = f"Início na base {fase_ini}"

props = propriedades_proteina(aa_letras)
peptideos_df = digestao_triptica(aa_letras, clivagens_perdidas=int(cliv_perdidas))
tab, viz = composicao(seq_analise, inicio_fase=fase_ini)

render_kpis(
    [
        {"titulo": "Sequência & ORF", "valor": f"{props['tamanho_aa']} aa", "badge": f"{props['massa_kda']:.2f} kDa · GC {gc:.0f}%", "sub": sub_orf, "cor": "cyan"},
        {"titulo": "Carga (pH 7,4) & pI", "valor": f"{props['carga_ph74']:+.1f}", "badge": f"pI = {props['pi']:.2f}", "sub": "Catiônico" if props["carga_ph74"] > 1 else ("Aniônico" if props["carga_ph74"] < -1 else "Neutro"), "cor": "emerald"},
        {"titulo": "Anfipaticidade (μH)", "valor": f"{props['mu_h']:.3f}", "badge": f"GRAVY {props['gravy']:+.2f}", "sub": "Eisenberg α-Hélice (100°)", "cor": "amber"},
        {"titulo": "Peptídeos Trípticos (MS)", "valor": f"{len(peptideos_df)}", "badge": "600–4000 Da", "sub": f"Até {cliv_perdidas} cliv. perdida(s)", "cor": "violet"},
    ]
)

with st.expander("Visualizar sequência (Nucleotídeos & Aminoácidos) e exportar FASTA"):
    st.caption(f"**Tradução ({len(aa_letras)} aa):** `{aa_letras[:300]}`")
    st.code(seq[:3000], wrap_lines=True)
    cab_publico = titulo if st.checkbox("Manter cabeçalho original no download") else f"registro-{i+1}"
    st.download_button(
        "Baixar registro FASTA",
        f">{cab_publico}\n{seq}\n",
        f"registro-{i+1}.fasta",
        "text/plain",
        on_click="ignore",
    )

meta = {
    "arquivo": nome_arq,
    "sha256": chave,
    "registro": i + 1,
    "cabeçalho": titulo,
    "nucleotídeos": len(seq),
    "gc_pct": round(gc, 2),
    "quadro": quadro,
}

if tab.empty:
    st.info("O registro selecionado possui menos de três bases.")
    st.stop()

modo = st.radio(
    "Resultado",
    [
        "Composição",
        "Digestão Tríptica (Proteômica MS)",
        "Roda Helicoidal α-Hélice (Anfipaticidade)",
        "Adjacência",
        "Correlação dos perfis",
    ],
    horizontal=True,
)

ct = cores_tema()

if modo == "Composição":
    totais = tab.groupby("Aminoácido")["Quantidade"].sum().sort_values()
    fig, ax = nova_figura("Composição de Aminoácidos", "Trincas observadas", "")
    ax.barh(totais.index, totais.values, color=ct["ciano"], alpha=0.85)
    resultado(tab, {**meta, "método": "Contagem por aminoácido e códon sinônimo"}, "composicao", fig)

elif modo == "Digestão Tríptica (Proteômica MS)":
    if peptideos_df.empty:
        st.info("Nenhum peptídeo tríptico encontrado na janela de massa de 600 a 4.000 Da.")
    else:
        fig_p, ax_p = nova_figura("Distribuição de Massas dos Peptídeos Trípticos [M+H]+", "Massa [M+H]+ (Da)", "Peptídeos")
        ax_p.hist(peptideos_df["Massa [M+H]+ (Da)"], bins=15, color=ct["ciano"], alpha=0.75, edgecolor=ct["borda_barra"])
        resultado(peptideos_df, {**meta, "método": "Digestão in silico com Tripsina + Biofísica"}, "peptideos_ms", fig_p)

elif modo == "Roda Helicoidal α-Hélice (Anfipaticidade)":
    seq_pep = aa_letras[1:] if (len(aa_letras) > 12 and aa_letras.startswith("M")) else aa_letras
    tam_disp = len(seq_pep)
    if tam_disp < 5:
        st.info("A projeção em Roda Helicoidal requer ao menos 5 resíduos traduzidos.")
    else:
        c_h1, c_h2 = st.columns([1.4, 1.0])
        tam_jan = min(18, tam_disp)
        ini_jan = (
            c_h1.slider("Início do segmento helicoidal (aa)", 1, max(1, tam_disp - tam_jan + 1), 1)
            if tam_disp > 18
            else 1
        )
        n_res = c_h2.slider("Comprimento projetado (máx. 18 resíduos = 5 voltas)", 5, min(24, tam_disp), tam_jan)
        trecho_h = seq_pep[ini_jan - 1 : ini_jan - 1 + n_res]
        mu_seg, vx, vy = momento_hidrofobico_eisenberg(trecho_h, 100.0)
        carga_seg = carga_liquida_ph(trecho_h, 7.4)
        pi_seg = ponto_isoeletrico(trecho_h)

        fig_w, ax_w = nova_figura(
            f"Projeção em Roda Helicoidal (100°/resíduo) · μH = {mu_seg:.3f} | Carga = {carga_seg:+.1f} | pI = {pi_seg:.2f}",
            figsize=(6.8, 6.2),
        )
        ax_w.set_aspect("equal")
        ax_w.axis("off")
        ax_w.set_xlim(-1.55, 1.55)
        ax_w.set_ylim(-1.55, 1.55)

        angulos = [math.radians(90.0 - k * 100.0) for k in range(len(trecho_h))]
        raios = [1.0 + 0.14 * (k // 18) for k in range(len(trecho_h))]
        xs = [r * math.cos(a) for r, a in zip(raios, angulos)]
        ys = [r * math.sin(a) for r, a in zip(raios, angulos)]

        circ = np.linspace(0, 2 * math.pi, 180)
        ax_w.plot(np.cos(circ), np.sin(circ), linestyle="--", color=ct["spine"], linewidth=1.1)
        ax_w.plot(xs, ys, color=ct["neutro"], linewidth=0.9, alpha=0.55, zorder=1)

        def _classe_aa(aa: str):
            if aa in ("K", "R", "H"):
                return "Básico / Catiônico (+)", ct["ciano"]
            if aa in ("D", "E"):
                return "Ácido / Aniônico (−)", ct["coral"]
            if aa in ("L", "I", "V", "F", "W", "Y", "M", "A", "C"):
                return "Apolar / Hidrofóbico", ct["ambar"]
            return "Polar Neutro / Glicina", ct["esmeralda"]

        vistos = set()
        linhas_roda = []
        for idx_r, (aa, x_r, y_r) in enumerate(zip(trecho_h, xs, ys), start=ini_jan):
            cls_nome, cor_aa = _classe_aa(aa)
            lbl = cls_nome if cls_nome not in vistos else None
            vistos.add(cls_nome)
            ax_w.scatter([x_r], [y_r], s=520, color=cor_aa, edgecolors=ct["contraste"], linewidths=1.1, zorder=3, label=lbl)
            ax_w.text(x_r, y_r, f"{aa}{idx_r}", ha="center", va="center", fontsize=8.2, fontweight="bold", color="#0f172a", zorder=4)
            linhas_roda.append(
                {
                    "Posição": idx_r,
                    "Resíduo": aa,
                    "Classe Físico-Química": cls_nome,
                    "Ângulo (°)": ((idx_r - ini_jan) * 100) % 360,
                    "Hidrofobicidade (Eisenberg)": EISENBERG_NORM.get(aa, 0.0),
                }
            )

        # Seta central do vetor Momento Hidrofóbico (alinhada ao sistema de ângulos da roda)
        sx_w = sum(EISENBERG_NORM.get(aa, 0.0) * math.cos(a) for aa, a in zip(trecho_h, angulos)) / len(trecho_h)
        sy_w = sum(EISENBERG_NORM.get(aa, 0.0) * math.sin(a) for aa, a in zip(trecho_h, angulos)) / len(trecho_h)
        if math.hypot(sx_w, sy_w) > 0.04:
            fator_seta = min(0.85, 0.85 * (mu_seg / max(0.35, mu_seg)))
            norm_v = math.hypot(sx_w, sy_w)
            ax_w.annotate(
                "",
                xy=(sx_w / norm_v * fator_seta, sy_w / norm_v * fator_seta),
                xytext=(0, 0),
                arrowprops={"arrowstyle": "-|>", "lw": 2.4, "color": ct["ambar"]},
                zorder=5,
            )
            ax_w.text(0, -0.14, f"μH = {mu_seg:.2f}", ha="center", fontsize=8.5, fontweight="bold", color=ct["texto"])

        estilizar_legenda(ax_w, fontsize=7.8, loc="lower center")
        resultado(
            pd.DataFrame(linhas_roda),
            {**meta, "método": "Projeção em Roda Helicoidal α-Hélice (inspirada no NetWheels — Mól, Castro & Fontes, LBQP/UnB)", "segmento": trecho_h, "mu_h": round(mu_seg, 4)},
            "roda_helicoidal",
            fig_w,
        )

elif viz.empty:
    st.info("O registro não contém pares de aminoácidos adjacentes válidos.")

elif modo == "Adjacência":
    fig, ax = nova_figura("Rede Dirigida de Vizinhanças Dipeptídicas")
    ax.axis("off")
    grafo = nx.from_pandas_edgelist(viz, "Anterior", "Seguinte", edge_attr="Ocorrências", create_using=nx.DiGraph)
    pos = nx.spring_layout(grafo, seed=42, weight="Ocorrências")
    pesos = [grafo[u][v]["Ocorrências"] for u, v in grafo.edges()]
    max_p = max(pesos) if pesos else 1
    larguras = [0.8 + 2.6 * (p / max_p) for p in pesos]
    cor_no = "#e0f2fe" if ct["claro"] else "#16324a"
    cor_fonte_no = "#0f172a" if ct["claro"] else "white"
    nx.draw_networkx(
        grafo,
        pos,
        ax=ax,
        labels={n: n.split(" (")[0] for n in grafo},
        node_size=620,
        node_color=cor_no,
        edgecolors=ct["ciano"],
        edge_color=ct["ciano"],
        width=larguras,
        alpha=0.9,
        font_color=cor_fonte_no,
        font_size=7.5,
        arrowsize=9,
    )
    resultado(viz, {**meta, "método": "Adjacência dirigida entre resíduos consecutivos"}, "adjacencia", fig)

else:
    matriz = viz.pivot(index="Anterior", columns="Seguinte", values="Ocorrências").fillna(0)
    nomes_aa = sorted(set(matriz.index) | set(matriz.columns))
    matriz = matriz.reindex(index=nomes_aa, columns=nomes_aa, fill_value=0)
    corr = matriz.T.corr()
    if len(nomes_aa) < 2 or not np.isfinite(corr.to_numpy()[np.triu_indices(len(nomes_aa), 1)]).any():
        st.info("Os perfis precisam de variação para calcular correlações entre resíduos distintos.")
        st.stop()
    fig, ax = nova_figura("Correlação dos Perfis de Sucessores (Pearson)")
    img = ax.imshow(corr, vmin=-1, vmax=1, cmap="coolwarm")
    curtos = [n.split(" (")[0] for n in nomes_aa]
    ax.set_xticks(range(len(nomes_aa)), curtos, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(nomes_aa)), curtos, fontsize=8)
    fig.colorbar(img, ax=ax).ax.tick_params(labelcolor=ct["tick"])
    tabela = corr.rename_axis("Aminoácido").reset_index()
    resultado(tabela, {**meta, "método": "Pearson entre perfis de sucessores"}, "perfis", fig)

ajuda(
    "A busca de ORF localiza a maior janela aberta iniciada por AUG e encerrada em UAA/UAG/UGA. A digestão tríptica cliva após K/R (exceto antes de P) reportando massa [M+H]+, carga líquida em pH 7,4, pI e momento hidrofóbico (μH — Eisenberg et al., 1984). A projeção em Roda Helicoidal (100°/resíduo, inspirada na abordagem do NetWheels — Mól, Castro & Fontes, LBQP/UnB) evidencia faces anfipáticas típicas de peptídeos antimicrobianos de neutrófilos como a Catelicidina LL-37."
)
