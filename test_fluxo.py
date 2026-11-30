import unittest
from pathlib import Path

import pandas as pd
from streamlit.testing.v1 import AppTest

from interface import PAGINAS


class Percurso(unittest.TestCase):
    def setUp(self):
        self.app = AppTest.from_file(str(Path(__file__).with_name("1_BASE.py")), default_timeout=45).run()
        self.sem_erro()

    def sem_erro(self):
        self.assertFalse(list(self.app.exception), [x.message for x in self.app.exception])

    def botao(self, trecho):
        next(b for b in self.app.button if trecho in b.label).click().run()
        self.sem_erro()

    def pagina(self, nome):
        self.app.switch_page(PAGINAS[nome]).run()
        self.sem_erro()

    def test_exemplo_bioestatistica_completo(self):
        # Ao abrir a aplicação, dados_celulas_brancas_100k.csv já vem carregado como exemplo padrão
        estudo_ini = self.app.session_state["estudo"]
        self.assertEqual(estudo_ini["meta"]["arquivo"], "dados_celulas_brancas_100k.csv")
        self.assertEqual(len(estudo_ini["bases"]["Original"]["df"]), 100_000)

        self.pagina("Amostragem")
        next(s for s in self.app.selectbox if s.label == "Desenho amostral").set_value("Sistemática").run()
        self.botao("Gerar amostra")
        previa = self.app.session_state["sorteio"][1].copy()
        self.botao("Usar esta amostra no pipeline")
        estudo = self.app.session_state["estudo"]
        pd.testing.assert_frame_equal(previa, estudo["bases"][estudo["ativo"]]["df"])

        for nome in ["Frequências", "Posição e dispersão", "Distribuições", "Visualização", "Inferência"]:
            self.pagina(nome)

        self.assertAlmostEqual(self.app.dataframe[-1].value["Média"].iat[0], previa["Amostra 1"].mean())

    def test_fluxo_mestrado_proteomica_completo(self):
        self.botao("Carregar Coorte Proteômica CKD")
        estudo = self.app.session_state["estudo"]
        self.assertEqual(estudo["meta"]["grupo"], "Diagnostico")
        self.assertEqual(estudo["meta"]["lote"], "Batch_MS")

        # Etapa 1: QC, Imputação KNN e Normalização VSN
        self.pagina("QC e Normalização Ômica")
        self.botao("Salvar matriz pré-processada")
        self.assertEqual(len(estudo["bases"]), 2)
        df_qc = estudo["bases"][estudo["ativo"]]["df"]
        self.assertEqual(int(df_qc[estudo["meta"]["medidas"]].isna().sum().sum()), 0)

        # Etapa 2: Correção de Efeito de Lote (ComBat + Covariável)
        self.pagina("Efeito de Lote")
        self.botao("Salvar matriz corrigida de lote")
        self.assertEqual(len(estudo["bases"]), 3)

        # Etapa 3: Abundância Diferencial (Volcano + Breheny)
        self.pagina("Bioinformática")
        df_dea = self.app.dataframe[-1].value
        self.assertIn("Log2 FC", df_dea.columns)
        self.assertIn("B2M", df_dea.head(15)["Teste"].tolist())

        # Etapa 4: FASTA + ORF + Digestão Tríptica
        self.pagina("Genômica")
        self.botao("Carregar exemplo FASTA")
        self.app.radio[0].set_value("Digestão Tríptica (Proteômica MS)").run()
        self.sem_erro()
        self.assertGreater(len(self.app.dataframe[-1].value), 5)

    def test_fluxo_neutrofilos_e_descoberta_de_complexos(self):
        self.botao("Carregar Coorte Neutrófilos & Complexos Proteicos")
        estudo = self.app.session_state["estudo"]
        self.assertEqual(estudo["meta"]["grupo"], "Condicao")
        self.assertEqual(estudo["meta"]["doador"], "Doador_ID")
        self.assertIn("fasta_referencia", self.app.session_state)

        # Diagnóstico avançado de p-valores + pareamento automático por Doador_ID + deconvolução
        self.pagina("Bioinformática")
        self.assertTrue(len(self.app.dataframe) >= 1)

        # Página de Redes de Co-Abundância e Complexos Proteicos (Louvain, MCL e Compartimentos de Neutrófilos)
        self.pagina("Complexos Proteicos")
        tabelas = [d.value for d in self.app.dataframe]
        self.assertTrue(any("Compartimento Funcional" in t.columns for t in tabelas))

        sel_alg = next(s for s in self.app.selectbox if s.label == "Detecção de Complexos")
        sel_alg.set_value("MCL (Markov Cluster)").run()
        self.sem_erro()

        # Roda Helicoidal α-Hélice na Catelicidina LL-37 (CAMP)
        self.pagina("Genômica")
        self.botao("Carregar FASTA Neutrófilos")
        self.app.radio[0].set_value("Roda Helicoidal α-Hélice (Anfipaticidade)").run()
        self.sem_erro()

    def test_tema_claro_persiste_em_todas_as_paginas(self):
        # Ativa o Tema Claro pelo seletor no topo da barra lateral
        self.app.session_state["tema_siade"] = "Claro"
        self.app.run()
        self.sem_erro()
        self.assertEqual(self.app.session_state["tema_siade"], "Claro")

        for nome in [
            "Amostragem",
            "Frequências",
            "Distribuições",
            "Inferência",
            "Visualização",
            "QC e Normalização Ômica",
            "Bioinformática",
            "Complexos Proteicos",
        ]:
            self.pagina(nome)
            self.assertEqual(self.app.session_state["tema_siade"], "Claro")
