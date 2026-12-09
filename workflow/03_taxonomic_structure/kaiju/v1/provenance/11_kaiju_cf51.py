#!/usr/bin/env python3
import csv
import fcntl
import json
import shlex
import subprocess
import sys
from datetime import datetime
from pathlib import Path

out = Path(__file__).resolve().parent
lock = (out / "run.lock").open("w")
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)

base = Path("/data/Ciencia-Frontera/Results")
trimrun = base / "02-trimmed/trim_autoadapt_20260109_225807"
trim = trimrun / "trimmed"
pilot = base / "11.kaiju_taxonomy/11_kaiju_piloto_20261116_234802"
kaiju = Path("/data/env/kaiju/bin/kaiju")
table = Path("/data/bin/kaiju2table")
db = Path("/data/BD/kaiju/refseq_ref/kaiju_db_refseq_ref.fmi")
nodes, names = pilot / "nodes.dmp", pilot / "names.dmp"

# IDs comprobados en 003_metadata_integrada_canon_51.csv.
series = (
    [f"CC{i}" for i in range(1, 7)]
    + [f"CZ{i}" for i in range(1, 7)]
    + [f"TX{i}" for i in (1, 3, 4, 5, 6)]
)
samples = [f"{s}_{d}" for s in series for d in (1, 2, 3)]
assert len(samples) == len(set(samples)) == 51

def log(message):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {message}",
          flush=True)

def require(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError(f"Archivo ausente o vacío: {path}")

for p in (kaiju, table, db, nodes, names, pilot / "CC3_2.kaiju"):
    require(p)

# Validar todas las entradas antes de clasificar la primera muestra.
expected = {}
manifest = []
for sample in samples:
    r1 = trim / f"{sample}.R1.trim.fastq.gz"
    r2 = trim / f"{sample}.R2.trim.fastq.gz"
    report = trimrun / "fastp_reports" / f"{sample}.fastp.json"
    for p in (r1, r2, report):
        require(p)

    with report.open() as fh:
        data = json.load(fh)
    reads = data["summary"]["after_filtering"]["total_reads"]
    if not isinstance(reads, int) or reads <= 0 or reads % 2:
        raise RuntimeError(f"{sample}: conteo fastp inválido: {reads}")

    # Confirmar que el reporte corresponde a estos FASTQ de salida.
    command = shlex.split(data.get("command", ""))
    for flag, target in (("-o", r1), ("-O", r2)):
        if flag not in command:
            raise RuntimeError(f"{sample}: falta {flag} en comando fastp")
        recorded = Path(command[command.index(flag) + 1])
        if recorded.resolve() != target.resolve():
            raise RuntimeError(f"{sample}: reporte fastp no coincide con {target}")

    expected[sample] = reads // 2
    manifest.append([sample, str(r1), str(r2), str(report), reads // 2])

with (out / "manifest_51.tsv").open("w") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["sample_id", "R1", "R2", "fastp_json", "expected_pairs"])
    writer.writerows(manifest)

(out / "fuente_seleccion.txt").write_text(
    "003_metadata_integrada_canon_51.csv\n"
    "Library ID: libfile_492142635af0819181e57a7fc53040c0\n"
    "51 IDs: CC1-CC6, CZ1-CZ6, TX1/TX3/TX4/TX5/TX6; sufijos 1,2,3.\n"
)

def validate(path, sample):
    classified = unclassified = 0
    with path.open("rb") as fh:
        for number, line in enumerate(fh, 1):
            fields = line.split()
            if (len(fields) < 3 or fields[0] not in (b"C", b"U")
                    or not fields[2].isdigit()):
                raise RuntimeError(f"{sample}: registro inválido en línea {number}")
            if fields[0] == b"C":
                classified += 1
            else:
                unclassified += 1
    total = classified + unclassified
    if total != expected[sample]:
        raise RuntimeError(
            f"{sample}: {total} registros; esperados {expected[sample]}"
        )
    return classified, unclassified

log("Prevalidación correcta: 51 muestras con FASTQ filtrados y reportes concordantes.")

# Reutilizar el piloto sin copiar sus 2.4 GB.
pilot_link = out / "CC3_2.kaiju"
if not pilot_link.exists():
    pilot_link.symlink_to(pilot / "CC3_2.kaiju")

for index, sample in enumerate(samples, 1):
    log(f"[{index}/51] {sample}")
    result = out / f"{sample}.kaiju"
    partial = out / f"{sample}.kaiju.partial"

    if not result.exists():
        cmd = [
            str(kaiju), "-t", str(nodes), "-f", str(db),
            "-i", str(trim / f"{sample}.R1.trim.fastq.gz"),
            "-j", str(trim / f"{sample}.R2.trim.fastq.gz"),
            "-o", str(partial),
            "-a", "greedy", "-m", "11", "-s", "65",
            "-e", "3", "-E", "0.01", "-x", "-z", "12", "-v"
        ]
        (out / f"{sample}.comando.txt").write_text(shlex.join(cmd) + "\n")
        with (out / f"{sample}.kaiju.log").open("w") as err, \
             (out / f"{sample}.stdout.log").open("w") as stdout:
            subprocess.run(cmd, stdout=stdout, stderr=err, check=True)
        classified, unclassified = validate(partial, sample)
        partial.replace(result)
    else:
        log("Salida existente: comprobando integridad.")
        classified, unclassified = validate(result, sample)

    for rank in ("phylum", "genus", "species"):
        target = out / f"{sample}.{rank}.tsv"
        if target.is_file() and target.stat().st_size:
            continue
        temporary = Path(str(target) + ".partial")
        cmd = [
            str(table), "-t", str(nodes), "-n", str(names),
            "-r", rank, "-m", "0", "-o", str(temporary), str(result)
        ]
        with (out / f"{sample}.{rank}.log").open("w") as fh:
            subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, check=True)
        require(temporary)
        temporary.replace(target)

    with (out / f"{sample}.validacion.tsv").open("w") as fh:
        fh.write("sample_id\texpected_pairs\tobserved_pairs\tclassified\tunclassified\n")
        fh.write(
            f"{sample}\t{expected[sample]}\t{classified + unclassified}"
            f"\t{classified}\t{unclassified}\n"
        )
    log(f"OK {sample}: {classified:,} clasificados; {unclassified:,} sin clasificar.")

with (out / "validacion_51.tsv").open("w") as dest:
    for index, sample in enumerate(samples):
        lines = (out / f"{sample}.validacion.tsv").read_text().splitlines(True)
        dest.writelines(lines if index == 0 else lines[1:])

log("COMPLETADO: 51 muestras validadas y 153 tablas taxonómicas.")
