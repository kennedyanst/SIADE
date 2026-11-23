import unittest
from pathlib import Path

import pandas as pd
from streamlit.testing.v1 import AppTest

from interface import PAGINAS


class Percurso(unittest.TestCase):
    def setUp(self):
        self.app = AppTest.from_file(str(Path(__file__).with_name("1_BASE.py")), default_timeout=30).run()
        self.sem_erro()

    def sem_erro(self):
        self.assertFalse(list(self.app.exception), [x.message for x in self.app.exception])

    def botao(self, label):
        next(b for b in self.app.button if b.label == label).click().run()
        self.sem_erro()

    def pagina(self, nome):
        self.app.switch_page(PAGINAS[nome]).run()
        self.sem_erro()

    def exemplo(self):
        self.botao("Usar base de exemplo")
        self.botao("Confirmar e explorar")

    def test_exemplo_ate_inferencia_e_troca(self):
        self.exemplo()
        self.pagina("Amostragem")
        self.app.radio[0].set_value("Sistemática").run()
        self.botao("Gerar amostra")
        previa = self.app.session_state["sorteio"][1].copy()
        self.botao("Usar esta amostra")
        estudo = self.app.session_state["estudo"]
        pd.testing.assert_frame_equal(previa, estudo["bases"][estudo["ativo"]]["df"])
        for nome in ["Frequências", "Posição e dispersão", "Distribuições", "Visualização", "Inferência"]:
            self.pagina(nome)
        self.app.text_input[0].set_value("Participante").run()
        self.sem_erro()
        self.assertAlmostEqual(self.app.dataframe[-1].value["Média"].iat[0], previa["Amostra 1"].mean())
        self.app.selectbox[0].select("Original").run()
        self.app.radio[0].set_value("Comparar dois grupos").run()
        self.sem_erro()
        self.assertIn("Diferença A − B", self.app.dataframe[-1].value)
        self.app.radio[0].set_value("Comparar vários grupos").run()
        self.app.toggle[0].set_value(True).run()
        self.sem_erro()
        self.assertIn("p ajustado", self.app.dataframe[-1].value)
        self.pagina("Base de dados")
        self.botao("Trocar de base")
        self.app.file_uploader[0].upload("outra.csv", b"Grupo;Medida\nA;1,5\nB;2,0").run()
        self.botao("Confirmar e explorar")
        novo = self.app.session_state["estudo"]
        self.assertEqual(list(novo["bases"]), ["Original"])
        self.assertEqual(novo["bases"]["Original"]["df"]["Medida"].tolist(), [1.5, 2.0])
        self.assertNotEqual(novo["id"], estudo["id"])

    def test_tratamento_e_fasta(self):
        self.app.file_uploader[0].upload("com-vazios.csv", b"Grupo,Medida\nA,1\nB,\nA,3").run()
        self.botao("Confirmar e explorar")
        self.pagina("Frequências")
        self.botao("Criar versão tratada")
        estudo = self.app.session_state["estudo"]
        self.assertEqual(estudo["bases"][estudo["ativo"]]["df"]["Medida"].tolist(), [1.0, 2.0, 3.0])
        self.assertTrue(estudo["bases"]["Original"]["df"]["Medida"].isna().any())
        self.pagina("Genômica")
        self.app.file_uploader[0].upload("sintetico.fasta", b">a\nGCTGCCAAA\n>b\nTTT").run()
        self.sem_erro()
        self.assertEqual(self.app.dataframe[-1].value["Quantidade"].sum(), 3)
        self.app.radio[0].set_value("Adjacência").run()
        self.sem_erro()
        self.assertEqual(self.app.dataframe[-1].value["Ocorrências"].sum(), 2)
        self.app.selectbox[0].set_value(1).run()
        self.sem_erro()
        self.assertTrue(len(self.app.info) > 0)
