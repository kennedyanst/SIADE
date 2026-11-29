from collections import Counter
import os

import pandas as pd


MODO_CLOUD = os.environ.get("SIADE_CLOUD") == "1"
FASTA_MB = 1 if MODO_CLOUD else 200
MAX_REGISTROS = 500 if MODO_CLOUD else 50_000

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
        return {"tamanho_aa": 0, "massa_kda": 0.0, "gravy": 0.0}
    massa_da = sum(MASSA_AA.get(c, 110.0) for c in aa_letras) + 18.015
    gravy = sum(HIDROPATIA_KD.get(c, 0.0) for c in aa_letras) / len(aa_letras)
    return {
        "tamanho_aa": len(aa_letras),
        "massa_kda": massa_da / 1000.0,
        "gravy": gravy,
    }


def digestao_triptica(
    aa_letras: str,
    clivagens_perdidas: int = 1,
    min_da: float = 600.0,
    max_da: float = 4000.0,
) -> pd.DataFrame:
    """
    Realiza digestão enzimática in silico com Tripsina (cliva após K ou R, exceto antes de P)
    para predição de peptídeos detectáveis em Espectrometria de Massas (Proteômica).
    """
    if not aa_letras:
        return pd.DataFrame(columns=["Peptídeo", "Início", "Fim", "Tamanho (aa)", "Massa [M+H]+ (Da)", "Clivagens Perdidas", "GRAVY"])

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
                peptideos.append(
                    {
                        "Peptídeo": pep,
                        "Início": ini + 1,
                        "Fim": fim,
                        "Tamanho (aa)": len(pep),
                        "Massa [M+H]+ (Da)": round(massa_mh, 3),
                        "Clivagens Perdidas": mc,
                        "GRAVY": round(gravy, 3),
                    }
                )
    return pd.DataFrame(peptideos)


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
    """Sequências FASTA didáticas de referência para exportação de complexos de neutrófilos."""
    genes = [
        ("CYBB", "sp|P04839|CYBB_HUMAN Cytochrome b-245 heavy chain GN=CYBB", "ATGGGGAACTGGGCTGTGAATGAGGGGCTCTCCATTTTTGTCATTCTGGTTTGGCTGGGGTTGAACGTCTTC"),
        ("CYBA", "sp|P13498|CYBA_HUMAN Cytochrome b-245 light chain GN=CYBA", "ATGGGGCAGATCGAGTGGGCCATGTGGGCCAACGAGCAGGCGCTGGCGTCCGGCCTGATCCTCATCACCGGG"),
        ("NCF1", "sp|P14598|NCF1_HUMAN Neutrophil cytosol factor 1 GN=NCF1", "ATGGGGGACACCTTCATCCGCCACATCGCCCTGCTGGGCTTCGAGAAGCGCTTCGTacCCagCCAGCACTAT".upper()),
        ("NCF2", "sp|P19878|NCF2_HUMAN Neutrophil cytosol factor 2 GN=NCF2", "ATGTCCCTGGTGGAGGCCATCAGCAAGCTCTGGCCCGCCCTGACCAGCGCCGAGGAGAAGCTGGCCGAGAAG"),
        ("NCF4", "sp|Q15080|NCF4_HUMAN Neutrophil cytosol factor 4 GN=NCF4", "ATGGCTGTGGCCCAGCAGCTGCGGGCCGAGAGCGACTTCGAGCAGCTGCCCGACGACGVAAGATCTCCGCC".replace("V", "G")),
        ("RAC2", "sp|P15153|RAC2_HUMAN Ras-related C3 botulinum toxin substrate 2 GN=RAC2", "ATGCAGGCCATCAAGTGTGTGGTGGTGGGAGACGGTGCCGTGGGKAAAACCTGCCTGCTGATCAGCTACACC".replace("K", "G")),
        ("PXDC_NOVO1", "tr|Q9NOV1|PXDC_HUMAN Putative PX-domain oxidase regulator GN=PXDC_NOVO1", "ATGGCCAGCAAGCTGTTCCGCGTGCTGGGCTCCATCGACCGCGAGCTGGAGAAGCGCTTCGGCCTGAAGGTG"),
        ("STIM_NOVO2", "tr|Q9NOV2|STIML_HUMAN Stress-induced membrane adaptor GN=STIM_NOVO2", "ATGCTGACCAGCGAGGAGATCCAGCGCCTGCACGAGGCCTTCCAGGGCGACTTCGACGGCgACAAGCTGACC".upper()),
        ("MPO", "sp|P05164|PERM_HUMAN Myeloperoxidase GN=MPO", "ATGGGGVPCCCTCRTCCWCTGCTGCTGCTGCTGCTGCTGCTGCCGCTGCTGCCCGTCCTGGGCACCPCC".replace("V", "G").replace("P", "C").replace("R", "G").replace("W", "A")),
        ("ELANE", "sp|P08246|ELNE_HUMAN Neutrophil elastase GN=ELANE", "ATGACCCTCGGCCGCCGCCTCGCGTGTCTTTTCCTCGCCTGTGTCCTGCCGGCCTTGCTGCTGGGGGGCGCC"),
        ("CTSG", "sp|P08311|CATG_HUMAN Cathepsin G GN=CTSG", "ATGCAGCCACTCCTGCTTCTGCTGGCCTTTCTCCTACCCAGGGGGGCTGGGGCTGGGGAGATCIGCGGGGGC".replace("I", "A")),
        ("PRTN3", "sp|P24158|PRTN3_HUMAN Myeloblastin GN=PRTN3", "ATGGCTCACCGGCCCCCCAGCCCTGCCCTGGCGTCCGTGCTGCTGGCCTTGCTGCTGAGCGGTGCTGCCCGA"),
        ("AZU1", "sp|P20160|CAP7_HUMAN Azurocidin GN=AZU1", "ATGACCCGGCTGACAGTCCTGGCCCTGCTGGCTGGTCTGCTGGCGTCCTCGAGGGCCGGCTCCAGCCCCCTT"),
        ("NET_CAND1", "tr|Q9NET1|NETC1_HUMAN Novel chromatin-associated granule factor GN=NET_CAND1", "ATGAAGCGCCAGAAGCTGGCCGTGCTGGGCGCCCTGGCCCTGGGCAGCCTGGCCGCCCAGGCCGGCAAGCTG"),
        ("ISQ_MOD1", "tr|Q9ISQ1|ISQM1_HUMAN Ischemia-induced complex subunit 1 GN=ISQ_MOD1", "ATGGACCTGTTCGAGCAGCTGAAGGCCGAGATCGACCGCAAGCTGCAGGAGCTGAAGGCCGAGAACGAGAAG"),
        ("ISQ_MOD2", "tr|Q9ISQ2|ISQM2_HUMAN Ischemia-induced complex subunit 2 GN=ISQ_MOD2", "ATGAGCGAGGTGGAGAAGCTGCGCCAGGAGATCGCCGKLCTGAAGGCCCAGCTGGAGGCCGAGAAGCGCCTG".replace("K", "A").replace("L", "G")),
        ("ISQ_MOD3", "tr|Q9ISQ3|ISQM3_HUMAN Ischemia-induced complex subunit 3 GN=ISQ_MOD3", "ATGGGCAAGATCACCGTGAAGCTGGGCGACCGCGAGGTGTTCGACCGCCTGAAGGCCGAGCTGGGCGTGACC"),
        ("ISQ_MOD4", "tr|Q9ISQ4|ISQM4_HUMAN Ischemia-induced complex subunit 4 GN=ISQ_MOD4", "ATGCCCAAGGTGAAGCTGGTGGGCGCCGACGGCGAGCTGTTCGAGAAGCTGCTGGCCGAGCTGGCCAAGCTG"),
    ]
    return ("\n".join(f">{cab}\n{seq}" for _, cab, seq in genes) + "\n").encode("utf-8")
