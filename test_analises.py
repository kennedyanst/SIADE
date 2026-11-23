import unittest
from io import BytesIO


import numpy as np
import pandas as pd

from analises import (
    METODOS,
    comparar,
    descrever,
    frequencias,
    ic_media,
    ic_por_desenho,
    pares_por_id,
    sortear,
)
from fasta import composicao, registros_fasta
from importacao import converter, ler_tabela, separador_sugerido


class Calculos(unittest.TestCase):
    def test_referencia_do_projeto(self):
        x = pd.Series(range(1, 51), dtype=float)
        res = ic_media(pd.concat([x, pd.Series([np.nan])]), 0.95)
        self.assertEqual(res["N"], 50)
        self.assertAlmostEqual(res["IC inferior"], 21.3571545173452)
        self.assertAlmostEqual(res["IC superior"], 29.6428454826548)
        self.assertAlmostEqual(descrever(x)["Amplitude"], 49)
        f = frequencias(x.sample(frac=1, random_state=2), 7)
        self.assertEqual(f["Acumulada"].iloc[-1], 50)
        self.assertAlmostEqual(f["Relativa (%)"].sum(), 100)
        self.assertEqual(frequencias(pd.Series([5, 5]), 4)["Frequência"].tolist(), [2])

    def test_sorteios(self):
        base = pd.DataFrame({"grupo": list("AAAAABBBCC"), "x": range(10)}, index=range(10, 20))
        for metodo in METODOS:
            n = 2 if metodo == "Por conglomerados" else 7
            x = sortear(base, metodo, n, 42, "grupo")
            pd.testing.assert_frame_equal(x, sortear(base, metodo, n, 42, "grupo"))
            self.assertTrue(x.index.is_unique)
            if metodo == "Por conglomerados":
                pd.testing.assert_frame_equal(x, base[base.grupo.isin(x.grupo.unique())])
            else:
                self.assertEqual(len(x), n)
        pd.testing.assert_frame_equal(base, sortear(base, "Sistemática", len(base), 42))

    def test_pareamento(self):
        df = pd.DataFrame(
            {"id": [1, 2, 3, 2, 1, 3, 4], "g": list("AAABBBA"), "m": [2.0, 4.0, 7.0, 3.0, 2.0, 4.0, 8.0]}
        )
        a, b = pares_por_id(df, "g", "m", "id", "A", "B")
        res = comparar(a, b, 0.95, "t pareado")
        self.assertEqual(res["N A"], 3)
        self.assertAlmostEqual(res["Diferença A − B"], 4 / 3)
        with self.assertRaises(ValueError):
            pares_por_id(pd.concat([df, df.iloc[:1]]), "g", "m", "id", "A", "B")
        with self.assertRaises(ValueError):
            comparar(pd.Series([1]), pd.Series([2]), 0.95, "Welch independente")

    def test_ic_com_desenho(self):
        base = pd.DataFrame({"grupo": list("AAAABBBB"), "m": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]})
        for metodo in ("Estratificada", "Por conglomerados"):
            desenho = {"método": metodo, "coluna": "grupo"}
            res = ic_por_desenho(base, base, "m", desenho, 0.95)
            self.assertEqual(res["IC inferior"], 4.5)
            self.assertEqual(res["IC superior"], 4.5)
        metade = base.iloc[[0, 2, 4, 6]]
        res = ic_por_desenho(base, metade, "m", {"método": "Estratificada", "coluna": "grupo"}, 0.95)
        self.assertEqual(res["Média"], 4.0)
        self.assertAlmostEqual(res["IC superior"], 6.15132636485)

    def test_csv_excel(self):
        bruto = "Condição;Massa\nA;1,5\nB;3,2\n".encode()
        self.assertEqual(separador_sugerido(bruto), ";")
        df = ler_tabela(bruto, "teste.CSV", ";", ",")
        self.assertEqual(df["Massa"].tolist(), ["1,5", "3,2"])
        self.assertEqual(converter(df["Massa"], ",").tolist(), [1.5, 3.2])
        buf = BytesIO()
        with pd.ExcelWriter(buf, engine="openpyxl") as writer:
            df.iloc[:1].to_excel(writer, sheet_name="A", index=False)
            df.to_excel(writer, sheet_name="B", index=False)
        pd.testing.assert_frame_equal(ler_tabela(buf.getvalue(), "dados.xlsx", aba="B"), df)

    def test_fasta_por_registro(self):
        registros = registros_fasta(b">teste\nGCTGCC\n>teste\nAAATAAGCCN")
        self.assertEqual(len(registros), 2)
        a, viz = composicao(registros[0][1])
        self.assertEqual(len(a), 2)  # Duas trincas sinônimas preservadas.
        self.assertEqual(viz["Ocorrências"].sum(), 1)
        b, viz = composicao(registros[1][1])
        self.assertEqual(b["Quantidade"].sum(), 3)
        self.assertTrue(viz.empty)  # A parada interrompe a vizinhança.
        with self.assertRaises(ValueError):
            registros_fasta(b">vazio\n>outro\nAAA")
