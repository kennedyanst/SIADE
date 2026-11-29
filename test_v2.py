import csv
import unittest
from io import BytesIO, StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook
from streamlit.testing.v1 import AppTest

from analises import comparar, ic_por_desenho
from bioinformatica import ajustar, simular
from fasta import registros_fasta
from importacao import ler_tabela
from interface import PAGINAS, csv_planilha, figura_png, nova_figura


class Publicacao(unittest.TestCase):
    def test_identificadores_excel_e_csv(self):
        df = ler_tabela(b"ID,Medida\n001,2\nNA,4\n", "dados.csv")
        self.assertEqual(df.ID.tolist(), ["001", "NA"])
        livro = Workbook()
        folha = livro.active
        folha.append(["ID", "Medida"])
        folha.append([1, 2])
        folha["A2"].number_format = "000"
        buf = BytesIO()
        livro.save(buf)
        self.assertEqual(ler_tabela(buf.getvalue(), "ex.xlsx").ID.tolist(), ["001"])

    def test_limites_de_entrada(self):
        for conteudo in [b"a,a\n1,2", b"a,b\n1"]:
            with self.assertRaises(ValueError):
                ler_tabela(conteudo, "dados.csv")
        with self.assertRaises(ValueError):
            ler_tabela(b"ab", "arquivo.txt")
        with self.assertRaises(ValueError):
            registros_fasta(b">a\nAAA\n" * 10, max_reg=5)

    def test_csv_compartilhavel_e_png_300dpi(self):
        origem = pd.DataFrame({"=coluna": [" +texto", "-rótulo"], "medida": [-2.5, 1.5]})
        saida = csv.reader(StringIO(csv_planilha(origem).decode("utf-8-sig")), delimiter=";")
        self.assertEqual(list(saida), [["'=coluna", "medida"], ["' +texto", "-2,5"], ["'-rótulo", "1,5"]])
        fig, ax = nova_figura("Teste Exportação", "X", "Y")
        ax.plot([1, 2], [3, 4])
        png_bytes = figura_png(fig)
        self.assertTrue(png_bytes.startswith(b"\x89PNG"))

    def test_ajustes_referencia_r(self):
        p = pd.DataFrame({"p": [0.001, 0.018, 0.04, 0.5]})
        for metodo, esperados in [
            ("holm", [0.004, 0.054, 0.08, 0.5]),
            ("fdr_bh", [0.004, 0.036, 0.0533333333333333, 0.5]),
        ]:
            calculo = ajustar(p, "p", 0.05, metodo)
            np.testing.assert_allclose(calculo["p ajustado"], esperados)
            np.testing.assert_array_equal(calculo["Selecionada"], np.array(esperados) <= 0.05)
        for invalido in [None, 1.2, -0.1, np.inf]:
            with self.assertRaises(ValueError):
                ajustar(pd.DataFrame({"p": [0.05, invalido]}), "p", 0.05, "holm")
        for cenario in ["Nula global", "Mistura com sinais", "Valores discretos"]:
            pd.testing.assert_frame_equal(simular(cenario, 100, 2), simular(cenario, 100, 2))

    def test_contrastes_referencia_r(self):
        a, b = pd.Series([2, 4, 7, 10, np.nan]), pd.Series([1, 3, 3, 5, 6])
        for metodo, vb, esperado in [
            (
                "Welch independente",
                b.iloc[:4],
                [1.42405511160694, 0.22356430939927, -2.49082779385519, 7.99082779385519],
            ),
            ("t pareado", b, [2.66789187539966, 0.07582649117358, -0.530390566135349, 6.03039056613535]),
        ]:
            res = comparar(a, vb, 0.95, metodo)
            np.testing.assert_allclose(
                [res[x] for x in ("Estatística", "p", "IC inferior", "IC superior")], esperado
            )
        base = pd.DataFrame({"grupo": list("AABBBCCCC"), "m": range(1, 10)})
        res = ic_por_desenho(
            base, base.iloc[:5], "m", {"método": "Por conglomerados", "coluna": "grupo"}, 0.95
        )
        np.testing.assert_allclose(
            [res["IC inferior"], res["IC superior"]], [-8.50389608721344, 13.50389608721344]
        )

    def fluxo(self, texto):
        app = AppTest.from_file(str(Path(__file__).with_name("1_BASE.py")), default_timeout=30).run()
        app.file_uploader[0].upload("didatico.csv", texto.encode()).run()
        self.assertFalse(list(app.exception), [e.message for e in app.exception])
        self.assertIn("estudo", app.session_state)
        return app

    def test_anova_e_tukey_referencia_r(self):
        app = self.fluxo(
            "Grupo,Medida\n"
            + "\n".join(
                f"{g},{x}" for g, xs in zip("ABC", [[2, 4, 7, 10], [1, 3, 3, 5], [7, 8, 9, 12]]) for x in xs
            )
        )
        app.switch_page(PAGINAS["Inferência"]).run()
        next(s for s in app.selectbox if s.label == "Pergunta de pesquisa").set_value("Comparar vários grupos").run()
        self.assertFalse(list(app.exception), [e.message for e in app.exception])
        df_anova = app.dataframe[0].value
        self.assertAlmostEqual(df_anova["p global"].iat[0], 0.027168, places=5)
        df_tukey = app.dataframe[1].value
        np.testing.assert_allclose(
            df_tukey["p ajustado"],
            [0.326286039936, 0.224142290814, 0.021961305230],
            rtol=1.0e-6,
        )

    def test_censo_unitario_e_limpeza(self):
        app = self.fluxo("ID,Medida\n001,7\n")
        self.assertEqual(app.session_state["estudo"]["bases"]["Original"]["df"].ID.iat[0], "001")
        app.switch_page(PAGINAS["Inferência"]).run()
        next(s for s in app.selectbox if s.label == "Escopo inferencial").set_value("População finita de origem").run()
        self.assertEqual(app.dataframe[-1].value["IC inferior"].iat[0], 7)
        app.switch_page(PAGINAS["Base de dados"]).run()
        next(x for x in app.button if x.label == "Encerrar estudo e limpar dados").click().run()
        self.assertNotIn("estudo", app.session_state)

    def test_modulo_bioinformatica(self):
        app = self.fluxo("ID,p\n001,0.01\n002,0.04\n003,0.8\n")
        app.switch_page(PAGINAS["Bioinformática"]).run()
        self.assertEqual(len(app.dataframe[-1].value), 1000)
        app.radio[0].set_value("Base importada (coluna de p)").run()
        next(x for x in app.selectbox if x.label == "Identificador do teste").set_value("ID").run()
        self.assertFalse(list(app.exception), [e.message for e in app.exception])
        self.assertEqual(app.dataframe[-1].value["Teste"].tolist(), ["001", "002", "003"])
        np.testing.assert_allclose(app.dataframe[-1].value["p ajustado"], [0.03, 0.06, 0.8])
