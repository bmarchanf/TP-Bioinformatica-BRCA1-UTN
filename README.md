# Trabajo Práctico de Bioinformática — Cáncer de Mama y Ovario Hereditario (`BRCA1`)

**Universidad Tecnológica Nacional — Facultad Regional Buenos Aires (UTN.BA)**  
**Asignatura:** Bioinformática — Curso K5561 (2° Cuatrimestre 2026)  
**Docente:** Dr. Patricio Yankilevich  

## Integrantes del Equipo

| Apellido y Nombre | Correo Electrónico Institucional |
| :--- | :--- |
| **Enriquez, Sylvina** | `sylvina64@frba.utn.edu.ar` |
| **Kesel, Daniel** | `dkesel@frba.utn.edu.ar` |
| **Marchan Figuera, Brisabed** | `bmarchanfiguera@frba.utn.edu.ar` |
| **Vasquez Landaeta, Carlos** | `cvasquez@frba.utn.edu.ar` |

---

## Descripción del Proyecto

En el presente repositorio se desarrolla el procesamiento y análisis bioinformático del gen supresor de tumores humano **`BRCA1`** (*BRCA1 DNA repair associated*, OMIM `*113705`, NCBI Gene ID `672`, locus `17q21.31`), cuyas variantes germinales patogénicas se asocian al **Síndrome de susceptibilidad familiar al cáncer de mama y ovario tipo 1** (OMIM `#604370`).

### Herramientas Utilizadas
* **Python 3** y biblioteca **Biopython** (`Bio.SeqIO`, `Bio.Seq`, `Bio.Blast.NCBIWWW`, `Bio.Blast.NCBIXML`, `Bio.AlignIO`, `Bio.Entrez`).
* **NCBI BLAST+ (`blastp`)** contra la base de datos curada **UniProtKB/SwissProt**.
* **Clustal Omega (EMBL-EBI)** para Alineamiento Múltiple de Secuencias (MSA).
* **EMBOSS (`transeq` / `getorf`, `pepstats`, `patmatmotifs`)** y base de datos oficial **PROSITE (`prosite.dat`)**.

---

## Organización de Scripts por Ejercicio

* **`Ex1.py` (Ejercicio 1 – Procesamiento de secuencias y ORF)**: Lee el archivo GenBank del transcripto maduro de referencia `NM_007294.4` (`NM_007294.gbk`, 7088 pb), traduce los **6 marcos de lectura posibles (`+1, +2, +3, -1, -2, -3`)**, identifica el marco codificante real en el **Marco +3** (1863 aminoácidos) y genera `brca1_6frames.fasta` y `brca1_orf.fasta`.
* **`Ex2.py` (Ejercicio 2 – Búsqueda de homología con BLAST)**: Ejecuta **BLASTp** (remoto vía `NCBIWWW.qblast` y local vía `blastp`) sobre la base de datos **SwissProt** y genera el reporte `blast_brca1.out`, `blast_brca1.xml` y la tabla resumen `blast_summary_table.txt`.
* **`Ex3.py` (Ejercicio 3 – Alineamiento Múltiple de Secuencias)**: Descarga en formato FASTA las secuencias completas de 8 mamíferos identificadas en el BLAST (*Homo sapiens*, *Pan troglodytes*, *Gorilla gorilla*, *Pongo pygmaeus*, *Macaca mulatta*, *Canis lupus familiaris*, *Bos taurus* y *Mus musculus*), ejecuta **Clustal Omega** (`msa_output.fasta`, `msa_output.aln`) y calcula la matriz de identidad porcentual pareada (`msa_identity_report.txt`).
* **`Ex4.py` (Ejercicio 4 – BLAST Output Parser + Punto Extra)**: Parsea `blast_brca1.out` filtrando los hits cuya descripción coincide con el patrón recibido por parámetro (por defecto `"Pongo pygmaeus"`), extrae su código de `ACCESSION` (`Q6J6J0`) y descarga desde NCBI mediante `Bio.Entrez` la secuencia original completa en formato FASTA (`pongo_pygmaeus.fasta` y `blast_hits_pongo_pygmaeus.txt`).
* **`Ex5.py` (Ejercicio 5 – EMBOSS y PROSITE)**: Ejecuta análisis de traducción y propiedades fisicoquímicas mediante herramientas de la suite **EMBOSS** (`emboss_transeq_brca1.fasta` y `emboss_pepstats_brca1.txt`) y escanea la proteína contra el archivo oficial `prosite.dat` de **PROSITE** (`prosite_brca1_motifs.txt`).

---

## Instrucciones de Ejecución

```bash
# 1. Instalar dependencias
pip install biopython

# 2. Parte 1 (Ejercicios 1, 2 y 3)
python3 Ex1.py NM_007294.gbk
python3 Ex2.py brca1_orf.fasta
python3 Ex3.py

# 3. Parte 2 (Ejercicios 4 y 5)
python3 Ex4.py "Pongo pygmaeus" blast_brca1.out
python3 Ex5.py
```
