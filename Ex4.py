#!/usr/bin/env python3
"""
Trabajo Práctico de Bioinformática - Curso K5561 (UTN.BA)
Ejercicio 4: BLAST Output Parser por Patrón + Obtención de Secuencia Original por Accession
Gen de estudio: BRCA1 (Reporte de entrada: blast_brca1.out)
"""

import re
import sys
from Bio import Entrez, SeqIO

Entrez.email = "bmarchanfiguera@frba.utn.edu.ar"


def extraer_accession(encabezado):
    """Extrae el código de accesión (SwissProt o NCBI RefSeq/GenBank) de la descripción del hit."""
    m_sp = re.match(r"^(?:SP:|sp\|)([A-Z0-9]+)", encabezado)
    if m_sp:
        return m_sp.group(1)
    m_gb = re.match(r"^([A-Z]{1,3}_?\d+(?:\.\d+)?)", encabezado)
    return m_gb.group(1) if m_gb else encabezado.split()[0]


def obtener_secuencia_completa_entrez(accession):
    """Punto extra: consulta NCBI Entrez con el ACCESSION para recuperar la secuencia original completa."""
    with Entrez.efetch(db="protein", id=accession, rettype="fasta", retmode="text") as handle:
        return SeqIO.read(handle, "fasta")


def parsear_blast_por_patron(blast_out_file="blast_brca1.out", patron="Pongo pygmaeus"):
    with open(blast_out_file, "r", encoding="utf-8") as f:
        texto = f.read()

    programa = "BLASTP (Proteínas)" if "BLASTP" in texto[:100] else "BLASTN (Nucleótidos)"
    slug = re.sub(r"[^a-zA-Z0-9]+", "_", patron.strip()).strip("_").lower()
    out_hits = f"blast_hits_{slug}.txt"
    out_fasta = f"{slug}.fasta"

    coincidencias = []
    registros_fasta = []

    lineas_rep = [
        "=" * 88,
        f"EJERCICIO 4: PARSER DE SALIDA BLAST | Patrón buscado: '{patron}'",
        "=" * 88,
        f"Archivo analizado : {blast_out_file}",
        f"Tipo de búsqueda  : {programa}",
        "-" * 88,
    ]

    for bloque in texto.split("\n>")[1:]:
        lineas_enc = []
        for ln in bloque.splitlines():
            if ln.strip().startswith("Length="):
                break
            lineas_enc.append(ln.strip())
        encabezado = " ".join(lineas_enc)

        if patron.lower() in encabezado.lower():
            acc = extraer_accession(encabezado)
            m_score = re.search(r"Score = ([\d.]+) bits \((\d+)\),\s*Expect = ([\de.-]+)", bloque)
            bits, raw, ev = m_score.groups() if m_score else ("N/A", "N/A", "N/A")
            coincidencias.append((acc, encabezado, bits, raw, ev))

            lineas_rep.append(f"[HIT IDENTIFICADO] Accession: {acc}")
            lineas_rep.append(f"  Descripción : {encabezado}")
            lineas_rep.append(f"  Estadísticos: Bit Score = {bits} | Raw Score = {raw} | E-value = {ev}")

            try:
                rec_completo = obtener_secuencia_completa_entrez(acc)
                registros_fasta.append(rec_completo)
                lineas_rep.append(
                    f"  Secuencia   : Descargada vía Bio.Entrez ({len(rec_completo.seq)} aa completos)"
                )
            except Exception:
                # Respaldo local reconstruyendo desde el alineamiento si no hay red disponible
                partes = re.findall(r"Sbjct\s+\d+\s+([A-Z-]+)\s+\d+", bloque)
                seq_local = "".join(partes).replace("-", "")
                from Bio.Seq import Seq
                from Bio.SeqRecord import SeqRecord
                registros_fasta.append(SeqRecord(Seq(seq_local), id=acc, description=encabezado))
                lineas_rep.append(f"  Secuencia   : Extraída del reporte local ({len(seq_local)} aa)")
            lineas_rep.append("-" * 88)

    lineas_rep.append(f"Total de hits coincidentes con '{patron}': {len(coincidencias)}")
    reporte_final = "\n".join(lineas_rep) + "\n"
    print(reporte_final)

    with open(out_hits, "w", encoding="utf-8") as f:
        f.write(reporte_final)

    if registros_fasta:
        SeqIO.write(registros_fasta, out_fasta, "fasta")
        print(f"[ARCHIVOS] Lista de hits guardada en '{out_hits}' y FASTA completo en '{out_fasta}'.")


if __name__ == "__main__":
    patron_entrada = sys.argv[1] if len(sys.argv) > 1 else "Pongo pygmaeus"
    archivo_blast = sys.argv[2] if len(sys.argv) > 2 else "blast_brca1.out"
    parsear_blast_por_patron(archivo_blast, patron_entrada)
