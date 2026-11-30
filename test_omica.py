import unittest

import numpy as np
import pandas as pd

from bioinformatica import (
    controle_qualidade_bonferroni,
    diagnosticar_histograma_p,
    higher_criticism_tukey,
    simular,
)
from complexos import (
    anotar_complexos_e_novidade,
    construir_rede_coabundancia,
    deconvoluir_faixa_p,
    detectar_comunidades,
    exportar_fasta_cluster,
    gerar_html_rede_interativa,
    pares_ppi_padrao,
)
from fasta import (
    carga_liquida_ph,
    conteudo_gc,
    digestao_triptica,
    encontrar_maior_orf,
    exemplo_fasta_apoe,
    exemplo_fasta_neutrofilos,
    momento_hidrofobico_eisenberg,
    ponto_isoeletrico,
    registros_fasta,
)
from importacao import (
    combinar_matriz_e_metadados,
    exemplo_neutrofilos_complexos,
    exemplo_proteomica_ckd,
    exemplo_single_cell_neutrofilos,
)
from omica import (
    abundancia_diferencial,
    avaliar_efeito_lote,
    corrigir_efeito_lote,
    diagnosticar_ausentes,
    envelope_permutacao_p,
    imputar_omica,
    normalizar_omica,
)


class BioinformaticaOmicaTest(unittest.TestCase):
    def setUp(self):
        self.df = exemplo_proteomica_ckd()
        self.medidas = [c for c in self.df.columns if c not in ("ID_Amostra", "Diagnostico", "Batch_MS")]

    def test_diagnostico_e_imputacao(self):
        diag = diagnosticar_ausentes(self.df, self.medidas)
        self.assertGreater(diag["pct_ausentes"], 1.0)
        self.assertIn("MNAR", diag["padrao"])

        for metodo in ("KNN", "1/2 LOD", "Gaussiana (MinProb / Perseus)", "Mediana"):
            df_imp, retidas, res = imputar_omica(self.df, self.medidas, metodo=metodo, max_ausentes_pct=60.0)
            self.assertEqual(len(retidas), len(self.medidas))
            self.assertEqual(int(df_imp[retidas].isna().sum().sum()), 0)
            self.assertGreater(res["valores_imputados"], 0)

    def test_normalizacao_vsn_quantil_loess(self):
        df_imp, retidas, _ = imputar_omica(self.df, self.medidas, metodo="KNN")
        for metodo in ("VSN (Estabilização de Variância)", "Mediana Global", "Quantil", "Loess Local (M-A)"):
            df_norm = normalizar_omica(df_imp, retidas, metodo=metodo)
            meds_amostra = df_norm[retidas].median(axis=1)
            self.assertLess(float(meds_amostra.std()), float(df_imp[retidas].median(axis=1).std()))

    def test_combat_protege_sinal_biologico_e_recupera_biomarcadores(self):
        df_imp, retidas, _ = imputar_omica(self.df, self.medidas, metodo="KNN")
        df_norm = normalizar_omica(df_imp, retidas, metodo="Mediana Global")

        antes = avaliar_efeito_lote(df_norm, retidas, "Batch_MS", "Diagnostico")
        df_combat = corrigir_efeito_lote(
            df_norm, retidas, "Batch_MS", "Diagnostico", metodo="ComBat (+Covariável Biológica)"
        )
        depois = avaliar_efeito_lote(df_combat, retidas, "Batch_MS", "Diagnostico")

        self.assertLess(depois["pvca_lote_pct"], antes["pvca_lote_pct"] * 0.25)
        self.assertGreater(depois["pvca_bio_pct"], antes["pvca_bio_pct"])

        dea = abundancia_diferencial(
            df_combat,
            retidas,
            "Diagnostico",
            "CKD",
            "Controle",
            metodo_teste="Moderado (Empirical Bayes / Limma)",
            metodo_ajuste="fdr_bh",
            alfa=0.05,
        )
        selecionadas = set(dea.loc[dea["Selecionada"], "Teste"])
        for marcador in ("B2M", "UMOD", "CST3", "EGF"):
            self.assertIn(marcador, selecionadas)

    def test_higher_criticism_bonferroni_wilcoxon_e_permutacao(self):
        # 1. Baixo poder: HC de Tukey detecta sinal coletivo sutil
        sim_bp = simular("Baixo poder (Quase lá)", 1000, 42)
        hc = higher_criticism_tukey(sim_bp["p bruto"])
        self.assertTrue(hc["sinal_coletivo"])

        # 2. Lombada intermediária: teto de Bonferroni 99,75% sinaliza anomalia fora da origem
        sim_lomb = simular("Lombada por correlação / modelo", 1000, 42)
        bonf = controle_qualidade_bonferroni(sim_lomb["p bruto"], k_classes=20, alfa_global=0.05)
        self.assertAlmostEqual(bonf["confianca_pct"], 99.75)
        self.assertTrue(bonf["tem_lombada"])
        diag_lomb = diagnosticar_histograma_p(sim_lomb["p bruto"], k_classes=20)
        self.assertEqual(diag_lomb["perfil"], "Lombada Intermediária / Direita")

        # 3. Wilcoxon em lote, pareamento por Doador (Priming PAF vs Quiescente) e permutação
        df_neut = exemplo_neutrofilos_complexos()
        meds_neut = [c for c in df_neut.columns if c not in ("Sample_ID", "Condicao", "Doador_ID", "Lote_MS")]
        dea_w = abundancia_diferencial(
            df_neut,
            meds_neut,
            "Condicao",
            "Ativado_fMLP",
            "Quiescente",
            metodo_teste="Wilcoxon / Mann-Whitney (Não-paramétrico)",
        )
        self.assertIn("CYBB", set(dea_w.loc[dea_w["Selecionada"], "Teste"]))

        # Pareamento por Doador resgata proteínas sutis de Priming (COTL1, SCIN, CLIC1, RAB27A)
        dea_nao_par = abundancia_diferencial(
            df_neut, meds_neut, "Condicao", "Primed_PAF", "Quiescente", fc_limiar=0.30, col_bloco=None
        )
        dea_pareado = abundancia_diferencial(
            df_neut, meds_neut, "Condicao", "Primed_PAF", "Quiescente", fc_limiar=0.30, col_bloco="Doador_ID"
        )
        sel_par = set(dea_pareado.loc[dea_pareado["Selecionada"], "Teste"])
        self.assertGreater(len(sel_par), int(dea_nao_par["Selecionada"].sum()))
        for prot_priming in ("COTL1", "SCIN", "CLIC1", "RAB27A"):
            self.assertIn(prot_priming, sel_par)

        dea_w_par = abundancia_diferencial(
            df_neut,
            meds_neut,
            "Condicao",
            "Primed_PAF",
            "Quiescente",
            metodo_teste="Wilcoxon / Mann-Whitney (Não-paramétrico)",
            fc_limiar=0.30,
            col_bloco="Doador_ID",
        )
        self.assertIn("COTL1", set(dea_w_par.loc[dea_w_par["Selecionada"], "Teste"]))

        df_micro = pd.concat(
            [
                df_neut[df_neut["Condicao"] == "Ativado_fMLP"].head(3),
                df_neut[df_neut["Condicao"] == "Quiescente"].head(3),
            ],
            ignore_index=True,
        )
        env_peq = envelope_permutacao_p(df_micro, meds_neut, "Condicao", "Ativado_fMLP", "Quiescente")
        self.assertFalse(env_peq["viavel"])
        self.assertEqual(env_peq["combinacoes"], 20)

        env_ok = envelope_permutacao_p(df_neut, meds_neut, "Condicao", "Ativado_fMLP", "Quiescente", n_perm=60)
        self.assertTrue(env_ok["viavel"])
        self.assertEqual(len(env_ok["teto_95"]), 20)

        # 4. Single-Cell Neutrophils (CE-MS / DIA)
        df_sc = exemplo_single_cell_neutrofilos(n_celulas=1200)
        self.assertEqual(len(df_sc), 1200)
        self.assertIn("Baixa_Densidade_LDN", set(df_sc["Subpopulacao"]))

    def test_redes_complexos_bicor_louvain_mcl_e_deconvolucao(self):
        df_neut = exemplo_neutrofilos_complexos()
        meds_neut = [c for c in df_neut.columns if c not in ("Sample_ID", "Condicao", "Doador_ID", "Lote_MS")]

        G, arestas, info = construir_rede_coabundancia(
            df_neut,
            meds_neut,
            metodo_corr="Biweight Midcorrelation (Bicor)",
            escopo="Resíduos intra-grupo (Remove efeito médio de condição)",
            col_grupo="Condicao",
            r_minimo=0.60,
            fdr_maximo=0.05,
        )
        self.assertGreater(info["arestas_retidas"], 25)
        self.assertFalse(arestas.empty)

        for metodo_cl in ("Louvain", "MCL (Markov Cluster)"):
            comunidades = detectar_comunidades(G, metodo=metodo_cl, tamanho_minimo=3)
            self.assertGreaterEqual(len(comunidades), 4)

            df_clusters, df_arestas_ppi = anotar_complexos_e_novidade(G, comunidades, pares_ppi_padrao())
            self.assertFalse(df_clusters.empty)
            self.assertIn("Compartimento Funcional", df_clusters.columns)
            self.assertIn("Candidata Nova (Inédita)", set(df_arestas_ppi["Status PPI"]))

            # Deve identificar expansão do complexo NADPH Oxidase com PXDC_NOVO1 / STIM_NOVO2 e compartimento correto
            linha_nadph = df_clusters[df_clusters["Proteínas Constituintes"].str.contains("CYBB")]
            self.assertEqual(len(linha_nadph), 1)
            self.assertIn("PXDC_NOVO1", linha_nadph["Candidatas Recrutadas / Novas"].iat[0])
            self.assertIn("NADPH Oxidase", linha_nadph["Compartimento Funcional"].iat[0])

            # Deve identificar o complexo candidato De Novo (ISQ_MOD1..4)
            linha_isq = df_clusters[df_clusters["Proteínas Constituintes"].str.contains("ISQ_MOD1")]
            self.assertEqual(len(linha_isq), 1)
            self.assertIn("Inédito", linha_isq["Classificação"].iat[0])

        # HTML5 Canvas interativo em ambos os temas + Exportação FASTA do cluster
        html_dark = gerar_html_rede_interativa(G, comunidades, tema_claro=False)
        html_light = gerar_html_rede_interativa(G, comunidades, tema_claro=True)
        self.assertIn("<canvas", html_dark)
        self.assertIn("#ffffff", html_light)

        regs = registros_fasta(exemplo_fasta_neutrofilos())
        fasta_sub = exportar_fasta_cluster(["CYBB", "PXDC_NOVO1", "CAMP"], regs)
        self.assertIn("CYBB", fasta_sub)
        self.assertIn("CAMP", fasta_sub)

        # Deconvolução reversa na faixa do Proteassoma 20S
        dea = abundancia_diferencial(df_neut, meds_neut, "Condicao", "Ativado_fMLP", "Quiescente")
        p_psma = dea.loc[dea["Teste"].str.startswith("PSM"), "p bruto"]
        deconv = deconvoluir_faixa_p(
            df_neut,
            dea,
            "Condicao",
            float(max(0.0, p_psma.min() - 0.05)),
            float(min(1.0, p_psma.max() + 0.05)),
            r_minimo=0.60,
        )
        self.assertFalse(deconv["clusters"].empty)
        self.assertIn("Co-regulação Biológica Detectada", deconv["causa_provavel"])

    def test_upload_pareado_matriz_e_metadados(self):
        bruto_mat = (
            "Protein_ID\tS1\tS2\tS3\tS4\n"
            "CYBB\t21.2\t21.5\t24.1\t24.4\n"
            "NCF1\t20.8\t21.0\t23.7\t23.9\n"
        ).encode("utf-8")
        bruto_meta = (
            "Sample_ID\tCondicao\tBatch\n"
            "S1\tControle\tB1\n"
            "S2\tControle\tB2\n"
            "S3\tAtivado\tB1\n"
            "S4\tAtivado\tB2\n"
        ).encode("utf-8")
        df_comb = combinar_matriz_e_metadados(bruto_mat, "matriz.tsv", bruto_meta, "meta.tsv")
        self.assertEqual(len(df_comb), 4)
        self.assertIn("CYBB", df_comb.columns)
        self.assertIn("Condicao", df_comb.columns)

    def test_fasta_orf_e_digestao_triptica(self):
        bruto = exemplo_fasta_apoe().decode("utf-8")
        seq = "".join(ln.strip() for ln in bruto.splitlines() if not ln.startswith(">"))
        self.assertGreater(conteudo_gc(seq), 60.0)
        orf = encontrar_maior_orf(seq)
        self.assertEqual(orf["tamanho_aa"] if "tamanho_aa" in orf else len(orf["aa_letras"]), 317)
        pep = digestao_triptica(orf["aa_letras"], clivagens_perdidas=1)
        self.assertGreater(len(pep), 15)
        self.assertTrue((pep["Massa [M+H]+ (Da)"].between(600, 4000)).all())
        self.assertIn("μH (α-Hélice)", pep.columns)

        # Peptídeo antimicrobiano humano LL-37 (CAMP — Grânulo Específico de Neutrófilos): carga +6 em pH 7,4 e anfipático
        ll37 = "LLGDFFRKSKEKIGKEFKRIVQRIKDFLRNLVPRTES"
        self.assertAlmostEqual(carga_liquida_ph(ll37, 7.4), 6.0, delta=0.25)
        self.assertGreater(ponto_isoeletrico(ll37), 10.2)
        mu_ll37, _, _ = momento_hidrofobico_eisenberg(ll37[:18], 100.0)
        self.assertGreater(mu_ll37, 0.50)
