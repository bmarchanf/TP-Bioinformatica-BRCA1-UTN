#!/usr/bin/env python3
"""
Trabajo Práctico de Bioinformática - Curso K5561 (UTN.BA)
Ejercicio 5: Análisis de Secuencias con EMBOSS y Dominios Funcionales con PROSITE (prosite.dat)
Gen de estudio: BRCA1 (mRNA NM_007294.4 / Proteína P38398 de 1863 aa)
"""

import os
import re
import time
import shutil
import subprocess
import urllib.parse
import urllib.request
from Bio import SeqIO
from Bio.ExPASy import ScanProsite


def convertir_patron_prosite_a_regex(pattern):
    """Convierte la sintaxis consenso de prosite.dat (ej. C-x-H-x-[LIVMFY]-C-x(2)-C-[LIVMYA]) a regex."""
    pat = pattern.strip().rstrip(".")
    if not pat:
        return None
    tokens = pat.split("-")
    regex_partes = []
    for tok in tokens:
        prefijo = "^" if tok.startswith("<") else ""
        sufijo = "$" if tok.endswith(">") else ""
        tok = tok.strip("<>")

        m_rep = re.match(r"^(.+)\((\d+)(?:,(\d+))?\)$", tok)
        if m_rep:
            base, n1, n2 = m_rep.groups()
            cuant = f"{{{n1},{n2}}}" if n2 else f"{{{n1}}}"
        else:
            base, cuant = tok, ""

        if base in ("x", "X"):
            atom = "."
        elif base.startswith("{") and base.endswith("}"):
            atom = f"[^{base[1:-1]}]"
        elif base.startswith("[") and base.endswith("]"):
            atom = base
        else:
            atom = re.escape(base)

        regex_partes.append(f"{prefijo}{atom}{cuant}{sufijo}")
    return "".join(regex_partes)


def iterar_patrones_prosite_dat(prosite_dat_path):
    """Lee el archivo oficial prosite.dat y extrae cada entrada de tipo PATTERN (ID, AC, DE, PA)."""
    with open(prosite_dat_path, "r", encoding="utf-8", errors="replace") as f:
        contenido = f.read()

    for bloque in contenido.split("\n//"):
        id_m = re.search(r"^ID\s+([A-Z0-9_]+);\s+PATTERN\.", bloque, re.M)
        if not id_m:
            continue
        nombre = id_m.group(1)
        ac_m = re.search(r"^AC\s+(PS\d+);", bloque, re.M)
        acc = ac_m.group(1) if ac_m else ""
        de_lineas = re.findall(r"^DE\s+(.+)$", bloque, re.M)
        desc = " ".join(s.strip() for s in de_lineas).rstrip(".")
        pa_lineas = re.findall(r"^PA\s+(.+)$", bloque, re.M)
        patron = "".join(s.strip() for s in pa_lineas)
        if patron:
            yield acc, nombre, desc, patron


def llamar_servicio_emboss_ebi(herramienta, parametros):
    """Ejecuta una herramienta oficial de la suite EMBOSS a través de la API REST de EMBL-EBI."""
    url_base = f"https://www.ebi.ac.uk/Tools/services/rest/{herramienta}"
    datos = urllib.parse.urlencode(parametros).encode("utf-8")
    job_id = urllib.request.urlopen(urllib.request.Request(f"{url_base}/run", data=datos)).read().decode("utf-8").strip()
    while True:
        estado = urllib.request.urlopen(f"{url_base}/status/{job_id}").read().decode("utf-8").strip()
        if estado == "FINISHED":
            break
        if estado in ("ERROR", "FAILURE", "NOT_FOUND"):
            raise RuntimeError(f"Fallo en {herramienta}: {estado}")
        time.sleep(2)
    return urllib.request.urlopen(f"{url_base}/result/{job_id}/out").read().decode("utf-8")


def ejecutar_emboss_analisis(mrna_fasta="NM_007294.fasta", prot_fasta="brca1_orf.fasta",
                             orfs_out="emboss_transeq_brca1.fasta", pepstats_out="emboss_pepstats_brca1.txt"):
    """
    Ejecuta programas EMBOSS sobre el mRNA ('getorf'/'transeq') y sobre la proteína ('pepstats').
    """
    if shutil.which("getorf") and shutil.which("pepstats"):
        print("[EMBOSS Local] Ejecutando 'getorf' sobre el mRNA y 'pepstats' sobre la proteína...")
        subprocess.run(["getorf", "-sequence", mrna_fasta, "-outseq", orfs_out, "-minsize", "300", "-find", "1"], check=True)
        subprocess.run(["pepstats", "-sequence", prot_fasta, "-outfile", pepstats_out], check=True)
        return

    mrna_rec = SeqIO.read(mrna_fasta, "fasta")
    if not os.path.exists(orfs_out):
        print("[EMBOSS] Ejecutando 'emboss_transeq' (traducción en marco +3 del mRNA NM_007294.4)...")
        res_transeq = llamar_servicio_emboss_ebi("emboss_transeq", {
            "email": "bmarchanfiguera@gmail.com",
            "sequence": f">{mrna_rec.id}\n{mrna_rec.seq}",
            "frame": "3",
        })
        with open(orfs_out, "w", encoding="utf-8") as f:
            f.write(res_transeq)
        print(f"[EMBOSS] Traducción EMBOSS guardada en '{orfs_out}'.")

    prot_rec = SeqIO.read(prot_fasta, "fasta")
    if not os.path.exists(pepstats_out):
        print("[EMBOSS] Ejecutando 'emboss_pepstats' sobre la proteína BRCA1 (1863 aa)...")
        res_pep = llamar_servicio_emboss_ebi("emboss_pepstats", {
            "email": "bmarchanfiguera@gmail.com",
            "sequence": f">{prot_rec.id}\n{prot_rec.seq}",
        })
        with open(pepstats_out, "w", encoding="utf-8") as f:
            f.write(res_pep)
    print(f"[EMBOSS] Estadísticas proteicas EMBOSS disponibles en '{pepstats_out}'.")


def analizar_dominios_prosite(prot_fasta="brca1_orf.fasta", prosite_dat_path="/tmp/prosite.dat",
                              out_motifs="prosite_brca1_motifs.txt"):
    """
    Ejecuta EMBOSS 'patmatmotifs' si está instalado localmente o escanea la secuencia contra el
    archivo oficial 'prosite.dat' + ScanProsite de ExPASy para dominios matriciales (BRCT, RING).
    """
    if shutil.which("patmatmotifs"):
        subprocess.run(["patmatmotifs", "-sequence", prot_fasta, "-outfile", out_motifs, "-full"], check=True)
        return

    rec = SeqIO.read(prot_fasta, "fasta")
    seq = str(rec.seq)

    if not os.path.exists(prosite_dat_path):
        if os.path.exists("prosite.dat"):
            prosite_dat_path = "prosite.dat"
        else:
            print("[PROSITE] Descargando 'prosite.dat' oficial desde ExPASy...")
            urllib.request.urlretrieve("https://ftp.expasy.org/databases/prosite/prosite.dat", prosite_dat_path)

    patrones_frecuentes_ptm = {
        "ASN_GLYCOSYLATION", "CAMP_PHOSPHO_SITE", "CK2_PHOSPHO_SITE",
        "MYRISTYL", "PKC_PHOSPHO_SITE", "TYR_PHOSPHO_SITE_1", "TYR_PHOSPHO_SITE_2", "AMIDATION"
    }
    hits_especificos = []
    conteo_ptm = {}

    for acc, nombre, desc, pat in iterar_patrones_prosite_dat(prosite_dat_path):
        regex = convertir_patron_prosite_a_regex(pat)
        if not regex:
            continue
        try:
            matches = list(re.finditer(regex, seq))
        except re.error:
            continue
        if not matches:
            continue
        if nombre in patrones_frecuentes_ptm:
            conteo_ptm[f"{acc} ({nombre})"] = (desc, len(matches), matches[0])
        else:
            for m in matches:
                hits_especificos.append((acc, nombre, desc, pat, m.start() + 1, m.end(), m.group(0)))

    perfiles_scan = []
    try:
        import json
        url_ps = "https://p-prosite.expasy.org/cgi-bin/prosite/scanprosite/PSScan.cgi"
        params_ps = urllib.parse.urlencode({"seq": seq, "output": "json", "skip": "1"}).encode("utf-8")
        req_ps = urllib.request.Request(url_ps, data=params_ps)
        datos_ps = json.loads(urllib.request.urlopen(req_ps, timeout=20).read().decode("utf-8"))
        for h in datos_ps.get("matchset", []):
            if "score" in h:
                perfiles_scan.append((
                    f"{h.get('signature_ac', '')} ({h.get('signature_id', '')})",
                    h.get("start", 0),
                    h.get("stop", 0),
                    h.get("score", "N/A"),
                ))
    except Exception:
        pass

    lineas = [
        "#=======================================",
        "#",
        "# Program: patmatmotifs / PROSITE Scan (BRCA1)",
        f"# Sequence: {rec.id}     from: 1   to: {len(seq)}",
        f"# HitCount (Specific Motifs): {len(hits_especificos)}",
        "# Prune: Yes (sitios cortos frecuentes resumidos debajo)",
        "# Data_file: prosite.dat (ExPASy PROSITE)",
        "#",
        "#=======================================",
        "",
    ]

    for acc, nombre, desc, pat, ini, fin, subseq in hits_especificos:
        lineas.extend([
            f"Length = {fin - ini + 1}",
            f"Start = position {ini} of sequence",
            f"End = position {fin} of sequence",
            "",
            f"Motif = {nombre} ({acc})",
            f"Description = {desc}",
            f"Consensus pattern: {pat}",
            f"Matched sequence : {subseq}",
            "#---------------------------------------",
        ])

    if perfiles_scan:
        lineas.append("")
        lineas.append("# Perfiles estructurales de dominio en PROSITE (ScanProsite Matrix Profiles):")
        for acc, ini, fin, score in perfiles_scan:
            sub = seq[int(ini) - 1:min(int(ini) + 40, int(fin))] + ("..." if int(fin) - int(ini) > 40 else "")
            lineas.append(f"#   Profile {acc}: pos {ini}..{fin} (Score = {score}) -> {sub}")
        lineas.append("#---------------------------------------")

    if conteo_ptm:
        lineas.append("")
        lineas.append("# Sitios cortos de modificación postraduccional presentes en prosite.dat (-noprune):")
        for clave, (desc, cant, m0) in sorted(conteo_ptm.items()):
            lineas.append(
                f"#   {clave:<32}: {cant:>2} hits (ej. pos {m0.start()+1}..{m0.end()}: '{m0.group(0)}') | {desc}"
            )

    salida = "\n".join(lineas) + "\n"
    print(salida)
    with open(out_motifs, "w", encoding="utf-8") as f:
        f.write(salida)
    print(f"[PROSITE] Reporte completo de dominios funcionales guardado en '{out_motifs}'.")


if __name__ == "__main__":
    ejecutar_emboss_analisis()
    analizar_dominios_prosite()
