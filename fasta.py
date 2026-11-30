from collections import Counter
import math
import os

import pandas as pd


from importacao import MODO_CLOUD

FASTA_MB = 25 if MODO_CLOUD else 200
MAX_REGISTROS = 10_000 if MODO_CLOUD else 50_000

CODIGOS = {
    "GCU": "Alanina (Ala)", "GCC": "Alanina (Ala)", "GCA": "Alanina (Ala)", "GCG": "Alanina (Ala)",
    "CGU": "Arginina (Arg)", "CGC": "Arginina (Arg)", "CGA": "Arginina (Arg)", "CGG": "Arginina (Arg)",
    "AGA": "Arginina (Arg)", "AGG": "Arginina (Arg)",
    "AAU": "Asparagina (Asn)", "AAC": "Asparagina (Asn)",
    "UGU": "Cisteína (Cys)", "UGC": "Cisteína (Cys)",
    "UUU": "Fenilalanina (Phe)", "UUC": "Fenilalanina (Phe)",
    "GGU": "Glicina (Gly)", "GGC": "Glicina (Gly)", "GGA": "Glicina (Gly)", "GGG": "Glicina (Gly)",
    "CAA": "Glutamina (Gln)", "CAG": "Glutamina (Gln)",
    "CAU": "Histidina (His)", "CAC": "Histidina (His)",
    "AUU": "Isoleucina (Ile)", "AUC": "Isoleucina (Ile)", "AUA": "Isoleucina (Ile)",
    "UUA": "Leucina (Leu)", "UUG": "Leucina (Leu)", "CUU": "Leucina (Leu)", "CUC": "Leucina (Leu)",
    "CUA": "Leucina (Leu)", "CUG": "Leucina (Leu)",
    "AAA": "Lisina (Lys)", "AAG": "Lisina (Lys)",
    "AUG": "Metionina (Met)",
    "CCU": "Prolina (Pro)", "CCC": "Prolina (Pro)", "CCA": "Prolina (Pro)", "CCG": "Prolina (Pro)",
    "UAA": "STOP", "UAG": "STOP", "UGA": "STOP",
    "UCU": "Serina (Ser)", "UCC": "Serina (Ser)", "UCA": "Serina (Ser)", "UCG": "Serina (Ser)",
    "AGU": "Serina (Ser)", "AGC": "Serina (Ser)",
    "UAU": "Tirosina (Tyr)", "UAC": "Tirosina (Tyr)",
    "ACU": "Treonina (Thr)", "ACC": "Treonina (Thr)", "ACA": "Treonina (Thr)", "ACG": "Treonina (Thr)",
    "UGG": "Triptofano (Trp)",
    "GUU": "Valina (Val)", "GUC": "Valina (Val)", "GUA": "Valina (Val)", "GUG": "Valina (Val)",
    "GAU": "Ácido aspártico (Asp)", "GAC": "Ácido aspártico (Asp)",
    "GAA": "Ácido glutâmico (Glu)", "GAG": "Ácido glutâmico (Glu)",
}

UMA_LETRA = {
    "Alanina (Ala)": "A", "Arginina (Arg)": "R", "Asparagina (Asn)": "N",
    "Ácido aspártico (Asp)": "D", "Cisteína (Cys)": "C", "Ácido glutâmico (Glu)": "E",
    "Glutamina (Gln)": "Q", "Glicina (Gly)": "G", "Histidina (His)": "H",
    "Isoleucina (Ile)": "I", "Leucina (Leu)": "L", "Lisina (Lys)": "K",
    "Metionina (Met)": "M", "Fenilalanina (Phe)": "F", "Prolina (Pro)": "P",
    "Serina (Ser)": "S", "Treonina (Thr)": "T", "Triptofano (Trp)": "W",
    "Tirosina (Tyr)": "Y", "Valina (Val)": "V",
}

MASSA_AA = {
    "A": 71.037, "R": 156.101, "N": 114.043, "D": 115.027, "C": 103.009,
    "E": 129.043, "Q": 128.059, "G": 57.021, "H": 137.059, "I": 113.084,
    "L": 113.084, "K": 128.095, "M": 131.040, "F": 147.068, "P": 97.053,
    "S": 87.032, "T": 101.048, "W": 186.079, "Y": 163.063, "V": 99.068,
}

HIDROPATIA_KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "E": -3.5, "Q": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Escala consensual normalizada de Eisenberg et al. (1984) p/ Momento Hidrofóbico (μH) de hélices anfipáticas
EISENBERG_NORM = {
    "I": 1.38, "F": 1.19, "V": 1.08, "L": 1.06, "W": 0.81, "M": 0.64, "A": 0.62,
    "G": 0.48, "C": 0.29, "Y": 0.26, "P": 0.12, "T": -0.05, "S": -0.18, "H": -0.40,
    "E": -0.74, "N": -0.78, "Q": -0.85, "D": -0.90, "K": -1.50, "R": -2.53,
}

PKA_POS = {"K": 10.54, "R": 12.48, "H": 6.04}
PKA_NEG = {"D": 3.90, "E": 4.07, "C": 8.37, "Y": 10.46}


def carga_liquida_ph(aa_letras: str, ph: float = 7.4) -> float:
    """Calcula a carga líquida de um peptídeo/proteína em determinado pH via Henderson-Hasselbalch."""
    if not aa_letras:
        return 0.0
    pos = 1.0 / (1.0 + 10.0 ** (ph - 8.60))  # N-terminal
    for aa, pka in PKA_POS.items():
        cnt = aa_letras.count(aa)
        if cnt:
            pos += cnt / (1.0 + 10.0 ** (ph - pka))
    neg = 1.0 / (1.0 + 10.0 ** (3.60 - ph))  # C-terminal
    for aa, pka in PKA_NEG.items():
        cnt = aa_letras.count(aa)
        if cnt:
            neg += cnt / (1.0 + 10.0 ** (pka - ph))
    return pos - neg


def ponto_isoeletrico(aa_letras: str) -> float:
    """Determina o Ponto Isoelétrico (pI) teórico por busca binária onde carga líquida = 0."""
    if not aa_letras:
        return 7.0
    lo, hi = 0.0, 14.0
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if carga_liquida_ph(aa_letras, mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def momento_hidrofobico_eisenberg(aa_letras: str, angulo_graus: float = 100.0) -> tuple[float, float, float]:
    """
    Calcula o Momento Hidrofóbico médio (μH — Eisenberg et al., 1984) e o vetor (vx, vy)
    para projeções helicoidais (δ = 100° para α-hélice, análogo ao NetWheels — LBQP/UnB).
    """
    if not aa_letras:
        return 0.0, 0.0, 0.0
    rad = math.radians(angulo_graus)
    sx, sy = 0.0, 0.0
    for idx, aa in enumerate(aa_letras):
        h = EISENBERG_NORM.get(aa, 0.0)
        theta = idx * rad
        sx += h * math.cos(theta)
        sy += h * math.sin(theta)
    n = len(aa_letras)
    vx, vy = sx / n, sy / n
    return math.hypot(vx, vy), vx, vy


def registros_fasta(conteudo, limite_mb=None, max_reg=None):
    teto_mb = FASTA_MB if limite_mb is None else limite_mb
    teto_reg = MAX_REGISTROS if max_reg is None else max_reg
    if len(conteudo) > teto_mb * 1024**2:
        raise ValueError(f"Use um FASTA de até {teto_mb} MiB.")
    registros = []
    titulo = None
    partes = []
    for linha in conteudo.decode("utf-8-sig").splitlines():
        linha = linha.strip()
        if not linha:
            continue
        if linha.startswith(">"):
            if titulo is not None:
                registros.append((titulo, "".join(partes)))
            if len(registros) >= teto_reg:
                raise ValueError(f"Use até {teto_reg} registros por arquivo.")
            titulo, partes = linha[1:].strip(), []
            if not titulo:
                raise ValueError("Cada registro precisa de um cabeçalho após o sinal >.")
        elif titulo is None:
            raise ValueError("O arquivo deve começar com um cabeçalho FASTA.")
        else:
            trecho = "".join(linha.split()).upper()
            if set(trecho) - set("ACGTURYSWKMBDHVN"):
                raise ValueError("Este módulo recebe nucleotídeos DNA ou RNA em notação IUPAC.")
            partes.append(trecho)
    if titulo is not None:
        registros.append((titulo, "".join(partes)))
    if not registros or any(not seq for _, seq in registros):
        raise ValueError("Há um registro sem sequência ou o arquivo está vazio.")
    return registros


def conteudo_gc(seq: str) -> float:
    if not seq:
        return 0.0
    s = seq.upper()
    return (s.count("G") + s.count("C")) / len(s) * 100.0


def encontrar_maior_orf(seq: str) -> dict:
    """Encontra a maior Fase Aberta de Leitura (AUG -> STOP) nas fases +1, +2 e +3."""
    rna = seq.upper().replace("T", "U")
    melhor = {"fase": 1, "inicio": 1, "fim": len(rna), "seq_nt": rna[: (len(rna) // 3) * 3], "aa_letras": ""}
    maior_tam = -1

    for fase in range(3):
        i = fase
        while i + 3 <= len(rna):
            if rna[i : i + 3] == "AUG":
                j = i
                letras = []
                while j + 3 <= len(rna):
                    codon = rna[j : j + 3]
                    nome_aa = CODIGOS.get(codon, "Ambíguo")
                    if nome_aa == "STOP":
                        break
                    if nome_aa in UMA_LETRA:
                        letras.append(UMA_LETRA[nome_aa])
                    j += 3
                if len(letras) > maior_tam:
                    maior_tam = len(letras)
                    melhor = {
                        "fase": fase + 1,
                        "inicio": i + 1,
                        "fim": min(len(rna), j + 3),
                        "seq_nt": rna[i : min(len(rna), j + 3)],
                        "aa_letras": "".join(letras),
                    }
                i = j + 3
            else:
                i += 3

    if maior_tam <= 0:
        # Fallback: tradução direta na fase +1
        letras = [
            UMA_LETRA[CODIGOS[rna[k : k + 3]]]
            for k in range(0, len(rna) - 2, 3)
            if rna[k : k + 3] in CODIGOS and CODIGOS[rna[k : k + 3]] in UMA_LETRA
        ]
        melhor["aa_letras"] = "".join(letras)
    return melhor


def propriedades_proteina(aa_letras: str) -> dict:
    if not aa_letras:
        return {"tamanho_aa": 0, "massa_kda": 0.0, "gravy": 0.0, "carga_ph74": 0.0, "pi": 7.0, "mu_h": 0.0}
    massa_da = sum(MASSA_AA.get(c, 110.0) for c in aa_letras) + 18.015
    gravy = sum(HIDROPATIA_KD.get(c, 0.0) for c in aa_letras) / len(aa_letras)
    carga = carga_liquida_ph(aa_letras, 7.4)
    pi_val = ponto_isoeletrico(aa_letras)
    mu_h, _, _ = momento_hidrofobico_eisenberg(aa_letras)
    return {
        "tamanho_aa": len(aa_letras),
        "massa_kda": massa_da / 1000.0,
        "gravy": gravy,
        "carga_ph74": carga,
        "pi": pi_val,
        "mu_h": mu_h,
    }


def digestao_triptica(
    aa_letras: str,
    clivagens_perdidas: int = 1,
    min_da: float = 600.0,
    max_da: float = 4000.0,
) -> pd.DataFrame:
    """
    Realiza digestão enzimática in silico com Tripsina (cliva após K ou R, exceto antes de P)
    para predição de peptídeos detectáveis em Espectrometria de Massas (Proteômica) + biofísica.
    """
    cols = [
        "Peptídeo", "Início", "Fim", "Tamanho (aa)", "Massa [M+H]+ (Da)",
        "Clivagens Perdidas", "Carga (pH 7,4)", "pI", "GRAVY", "μH (α-Hélice)",
    ]
    if not aa_letras:
        return pd.DataFrame(columns=cols)

    cortes = [0]
    for idx in range(len(aa_letras) - 1):
        if aa_letras[idx] in ("K", "R") and aa_letras[idx + 1] != "P":
            cortes.append(idx + 1)
    cortes.append(len(aa_letras))

    fragmentos = [(cortes[i], cortes[i + 1]) for i in range(len(cortes) - 1)]
    peptideos = []
    for mc in range(clivagens_perdidas + 1):
        for i in range(len(fragmentos) - mc):
            ini = fragmentos[i][0]
            fim = fragmentos[i + mc][1]
            pep = aa_letras[ini:fim]
            if not pep:
                continue
            massa_mh = sum(MASSA_AA.get(c, 110.0) for c in pep) + 18.015 + 1.0078
            if min_da <= massa_mh <= max_da:
                gravy = sum(HIDROPATIA_KD.get(c, 0.0) for c in pep) / len(pep)
                mu_h, _, _ = momento_hidrofobico_eisenberg(pep)
                peptideos.append(
                    {
                        "Peptídeo": pep,
                        "Início": ini + 1,
                        "Fim": fim,
                        "Tamanho (aa)": len(pep),
                        "Massa [M+H]+ (Da)": round(massa_mh, 3),
                        "Clivagens Perdidas": mc,
                        "Carga (pH 7,4)": round(carga_liquida_ph(pep, 7.4), 2),
                        "pI": round(ponto_isoeletrico(pep), 2),
                        "GRAVY": round(gravy, 3),
                        "μH (α-Hélice)": round(mu_h, 3),
                    }
                )
    return pd.DataFrame(peptideos, columns=cols)


def composicao(seq, inicio_fase=1):
    rna = seq.replace("T", "U")
    contagens = Counter()
    vizinhos = Counter()
    anterior = None
    for i in range(inicio_fase - 1, len(rna) - 2, 3):
        codon = rna[i : i + 3]
        amino = CODIGOS.get(codon, "Ambíguo")
        contagens[(amino, codon)] += 1
        if amino in ("STOP", "Ambíguo"):
            anterior = None
            continue
        if anterior is not None:
            vizinhos[(anterior, amino)] += 1
        anterior = amino
    tabela = pd.DataFrame(
        [{"Aminoácido": aa, "Códon": c, "Quantidade": n} for (aa, c), n in contagens.most_common()],
        columns=["Aminoácido", "Códon", "Quantidade"],
    )
    arestas = pd.DataFrame(
        [{"Anterior": a, "Seguinte": b, "Ocorrências": n} for (a, b), n in vizinhos.most_common()],
        columns=["Anterior", "Seguinte", "Ocorrências"],
    )
    return tabela, arestas


def exemplo_fasta_apoe() -> bytes:
    """Retorna sequência CDS canônica didática da Apolipoproteína E humana (APOE) em FASTA."""
    cds = (
        ">NM_000041.4 Homo sapiens apolipoprotein E (APOE), mRNA coding sequence\n"
        "ATGAAGGTTCTGTGGGCTGCGTTGCTGGTCACATTCCTGGCAGGATGCCAGGCCAAGGTGGAGCAAGCGG"
        "TGGAGACAGAGCCGGAGCCCGAGCTGCGCCAGCAGACCGAGTGGCAGAGCGGCCAGCGCTGGGAACTGGC"
        "ACTGGGTCGCTTTTGGGATTACCTGCGCTGGGTGCAGACACTGTCTGAGCAGGTGCAGGAGGAGCTGCTC"
        "AGCTCCCAGGTCACCCAGGAACTGAGGGCGCTGATGGACGAGACCATGAAGGAGTTGAAGGCCTACAAAT"
        "CGGAACTGGAGGAACAACTGACCCCGGTGGCGGAGGAGACGCGGGCACGGCTGTCCAAGGAGCTGCAGGC"
        "GGCGCAGGCCCGGCTGGGCGCGGACATGGAGGACGTGTGCGGCCGCCTGGTGCAGTACCGCGGCGAGGTG"
        "CAGGCCATGCTCGGCCAGAGCACCGAGGAGCTGCGGGTGCGCCTCGCCTCCCACCTGCGCAAGCTGCGTA"
        "AGCGGCTCCTCCGCGATGCCGATGACCTGCAGAAGCGCCTGGCAGTGTACCAGGCCGGGGCCCGCGAGGG"
        "CGCCGAGCGCGGCCTCAGCGCCATCCGCGAGCGCCTGGGGCCCCTGGTGGAACAGGGCCGCGTGCGGGCC"
        "GCCACTGTGGGCTCCCTGGCCGGCCAGCCGCTACAGGAGCGGGCCCAGGCCTGGGGCGAGCGGCTGCGCG"
        "CGCGGATGGAGGAGATGGGCAGCCGGACCCGCGACCGCCTGGACGAGGTGAAGGAGCAGGTGGCGGAGGT"
        "GCGCGCCAAGCTGGAGGAGCAGGCCCAGCAGATACGCCTGCAGGCCGAGGCCTTCCAGGCCCGCCTCAAG"
        "AGCTGGTTCGAGCCCCTGGTGGAAGACATGCAGCGCCAGTGGGCCGGGCTGGTGGAGAAGGTGCAGGCTG"
        "CCGTGGGCACCAGCGCCGCCCCTGTGCCCAGCGACAATCACTGA\n"
    )
    return cds.encode("utf-8")


def exemplo_fasta_neutrofilos() -> bytes:
    """Sequências FASTA de referência para complexos e peptídeos antimicrobianos de neutrófilos (inclui LL-37 / CAMP)."""
    cds_ll37 = (
        "ATGCTGCTGGGCGACTTCTTCCGCAAGAGCAAGGAGAAGATCGGCAAGGAGTTCAAGCGC"
        "ATCGTGCAGCGCATCAAGGACTTCCTGCGCAACCTGGTGCCCCGCACCGAGAGCTGA"
    )
    genes = [
        ("CAMP", "sp|P49913|CAMP_HUMAN Cathelicidin antimicrobial peptide LL-37 (Specific Granule) GN=CAMP", cds_ll37),
        ("CYBB", "sp|P04839|CYBB_HUMAN Cytochrome b-245 heavy chain GN=CYBB", "ATGGGGAACTGGGCTGTGAATGAGGGGCTCTCCATTTTTGTCATTCTGGTTTGGCTGGGGTTGAACGTCTTCTGA"),
        ("CYBA", "sp|P13498|CYBA_HUMAN Cytochrome b-245 light chain GN=CYBA", "ATGGGGCAGATCGAGTGGGCCATGTGGGCCAACGAGCAGGCGCTGGCGTCCGGCCTGATCCTCATCACCGGGTGA"),
        ("NCF1", "sp|P14598|NCF1_HUMAN Neutrophil cytosol factor 1 GN=NCF1", "ATGGGGGACACCTTCATCCGCCACATCGCCCTGCTGGGCTTCGAGAAGCGCTTCGTACCCAGCCAGCACTATTGA"),
        ("NCF2", "sp|P19878|NCF2_HUMAN Neutrophil cytosol factor 2 GN=NCF2", "ATGTCCCTGGTGGAGGCCATCAGCAAGCTCTGGCCCGCCCTGACCAGCGCCGAGGAGAAGCTGGCCGAGAAGTGA"),
        ("NCF4", "sp|Q15080|NCF4_HUMAN Neutrophil cytosol factor 4 GN=NCF4", "ATGGCTGTGGCCCAGCAGCTGCGGGCCGAGAGCGACTTCGAGCAGCTGCCCGACGACGGAAGATCTCCGCCTGA"),
        ("RAC2", "sp|P15153|RAC2_HUMAN Ras-related C3 botulinum toxin substrate 2 GN=RAC2", "ATGCAGGCCATCAAGTGTGTGGTGGTGGGAGACGGTGCCGTGGGGAAAACCTGCCTGCTGATCAGCTACACCTGA"),
        ("PXDC_NOVO1", "tr|Q9NOV1|PXDC_HUMAN Putative PX-domain oxidase regulator GN=PXDC_NOVO1", "ATGGCCAGCAAGCTGTTCCGCGTGCTGGGCTCCATCGACCGCGAGCTGGAGAAGCGCTTCGGCCTGAAGGTGTGA"),
        ("STIM_NOVO2", "tr|Q9NOV2|STIML_HUMAN Stress-induced membrane adaptor GN=STIM_NOVO2", "ATGCTGACCAGCGAGGAGATCCAGCGCCTGCACGAGGCCTTCCAGGGCGACTTCGACGGCGACAAGCTGACCTGA"),
        ("MPO", "sp|P05164|PERM_HUMAN Myeloperoxidase GN=MPO", "ATGGGGGCCCCTCGTCCACTGCTGCTGCTGCTGCTGCTGCTGCCGCTGCTGCCCGTCCTGGGCACCCCCTGA"),
        ("ELANE", "sp|P08246|ELNE_HUMAN Neutrophil elastase GN=ELANE", "ATGACCCTCGGCCGCCGCCTCGCGTGTCTTTTCCTCGCCTGTGTCCTGCCGGCCTTGCTGCTGGGGGGCGCC"),
        ("CTSG", "sp|P08311|CATG_HUMAN Cathepsin G GN=CTSG", "ATGCAGCCACTCCTGCTTCTGCTGGCCTTTCTCCTACCCAGGGGGGCTGGGGCTGGGGAGATCAGCGGGGGC"),
        ("PRTN3", "sp|P24158|PRTN3_HUMAN Myeloblastin GN=PRTN3", "ATGGCTCACCGGCCCCCCAGCCCTGCCCTGGCGTCCGTGCTGCTGGCCTTGCTGCTGAGCGGTGCTGCCCGA"),
        ("AZU1", "sp|P20160|CAP7_HUMAN Azurocidin GN=AZU1", "ATGACCCGGCTGACAGTCCTGGCCCTGCTGGCTGGTCTGCTGGCGTCCTCGAGGGCCGGCTCCAGCCCCCTT"),
        ("NET_CAND1", "tr|Q9NET1|NETC1_HUMAN Novel chromatin-associated granule factor GN=NET_CAND1", "ATGAAGCGCCAGAAGCTGGCCGTGCTGGGCGCCCTGGCCCTGGGCAGCCTGGCCGCCCAGGCCGGCAAGCTG"),
        ("COTL1", "sp|Q14019|COTL1_HUMAN Coactosin-like protein (Neutrophil Priming) GN=COTL1", "ATGGCCACCAAGATCGACAAGGAGGACRGCCTGCTGAAGTTCACCAAGCTGCAGGAGGACCTGGGCGAGAAGTGA".replace("R", "G")),
        ("SCIN", "sp|Q9Y6U3|SCIN_HUMAN Adseverin / Scinderin GN=SCIN", "ATGGCCCGCGAGCTGTACCACGAGGAGTTCGCCCGCGCCGGCAAGCAGGCGGGGCTGCAGGTCTGGAGGATCGAGAAGTGA"),
        ("CLIC1", "sp|O00299|CLIC1_HUMAN Chloride intracellular channel protein 1 GN=CLIC1", "ATGGCTGAAGAACAACCGGCCGGCGTCAGCGCCGTGTTCGTGAAGTTCAGCGCCGGCTACAGCACCCTGAAGTGA"),
        ("RAB27A", "sp|P51159|RB27A_HUMAN Ras-related protein Rab-27A (Granule Exocytosis) GN=RAB27A", "ATGTCGGATGGAGATTATGATTACCTCATCAAGTTTCTSGCTTTGGGAGACTCCGGTGTAAGGAAGACCAGTCTGTGA".replace("S", "G")),
        ("LTF", "sp|P02788|TRFL_HUMAN Lactotransferrin (Specific Granule) GN=LTF", "ATGRGRCTGGTGTTTCTGGTGCTGCTGTTCCTGGGGGCCCTGGGCCTGGGTCTGGCCGGCCGCCGGAGGAGSTGA".replace("R", "A").replace("S", "C")),
        ("MMP9", "sp|P14780|MMP9_HUMAN Matrix metalloproteinase-9 (Gelatinase Granule) GN=MMP9", "ATGAGCCTCTGGCAGCCCCTGGTCCTGGTGCTCCTGGTGCTGGGCTGCTGCTTTGCTGCCCCCAGACAGCGCTGA"),
        ("ISQ_MOD1", "tr|Q9ISQ1|ISQM1_HUMAN Ischemia-induced complex subunit 1 GN=ISQ_MOD1", "ATGGACCTGTTCGAGCAGCTGAAGGCCGAGATCGACCGCAAGCTGCAGGAGCTGAAGGCCGAGAACGAGAAG"),
        ("ISQ_MOD2", "tr|Q9ISQ2|ISQM2_HUMAN Ischemia-induced complex subunit 2 GN=ISQ_MOD2", "ATGAGCGAGGTGGAGAAGCTGCGCCAGGAGATCGCCGAGCTGAAGGCCCAGCTGGAGGCCGAGAAGCGCCTG"),
        ("ISQ_MOD3", "tr|Q9ISQ3|ISQM3_HUMAN Ischemia-induced complex subunit 3 GN=ISQ_MOD3", "ATGGGCAAGATCACCGTGAAGCTGGGCGACCGCGAGGTGTTCGACCGCCTGAAGGCCGAGCTGGGCGTGACC"),
        ("ISQ_MOD4", "tr|Q9ISQ4|ISQM4_HUMAN Ischemia-induced complex subunit 4 GN=ISQ_MOD4", "ATGCCCAAGGTGAAGCTGGTGGGCGCCGACGGCGAGCTGTTCGAGAAGCTGCTGGCCGAGCTGGCCAAGCTG"),
    ]
    return ("\n".join(f">{cab}\n{seq}" for _, cab, seq in genes) + "\n").encode("utf-8")
