#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VIRIONLAB — Alineamiento por codones interactivo (robusto a IDs/longitudes, ORF start→stop)
Autor: Noa (ChatGPT)
Versión: 2025-10-13

Novedades:
  - Evita warnings al traducir (múltiplos de 3 en 6 marcos).
  - La región extraída por secuencia se EXTIEDE para cubrir desde el codón START (M) hasta el codón STOP (*) en el mismo marco.
"""

import os
import sys
import itertools
import shutil
import subprocess
from pathlib import Path
from collections import defaultdict
from typing import Dict, List, Tuple, Optional

from Bio import SeqIO
from Bio.Seq import Seq
from Bio import pairwise2

# ===================== UTILS =====================
def which(p): return shutil.which(p)

def rc_nt(s: str) -> str:
    return str(Seq(s).reverse_complement())

def chunks3(s: str) -> List[str]:
    return [s[i:i+3] for i in range(0, len(s), 3)]

def translate_nt(nt: str, table: int = 1) -> str:
    if len(nt) % 3 != 0:
        nt = nt[: len(nt) - (len(nt) % 3)]
    return str(Seq(nt).translate(table=table))

def norm_id(s: str) -> str:
    if not s: return s
    s = s.strip()
    if " " in s: s = s.split(" ", 1)[0]
    if "|" in s: s = s.split("|", 1)[0]
    return s

def clean_path_text(p: str) -> str:
    p = p.strip()
    if (p.startswith("'") and p.endswith("'")) or (p.startswith('"') and p.endswith('"')):
        p = p[1:-1].strip()
    return p

def ask_path(prompt: str) -> Path:
    while True:
        raw = input(prompt).strip()
        raw = clean_path_text(raw)
        p = Path(raw).expanduser()
        try:
            p = p.resolve()
        except Exception:
            pass
        if p.exists():
            return p
        print(f"❌ No existe: {p}\n   Sugerencia: pega la ruta SIN comillas. Intenta nuevamente.\n")

def ensure_outdir() -> Path:
    d = Path.home() / "Desktop" / "alineamiento_por_codon_virionlab"
    d.mkdir(parents=True, exist_ok=True)
    return d

def read_fasta_norm(path: Path) -> Dict[str, Seq]:
    out = {}
    for rec in SeqIO.parse(str(path), "fasta"):
        out[norm_id(rec.id)] = rec.seq
    return out

def parse_attrs(attr_str: str) -> Dict[str,str]:
    out = {}
    for part in attr_str.strip().split(";"):
        if "=" in part:
            k,v = part.split("=",1)
            out[k]=v
    return out

# ===================== GFF3 =====================
def load_cds_from_gff3(gff3_path: Path, group_by: str="Parent"):
    """
    cds_index[gid][seqid] = [(start, end, strand, phase), ...]  (orden genómico)
    """
    cds_index = defaultdict(lambda: defaultdict(list))
    with open(gff3_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attrs = cols
            if ftype != "CDS": continue
            start, end = int(start), int(end)
            phase_i = 0 if phase == "." else int(phase)
            a = parse_attrs(attrs)
            gid = a.get(group_by) or a.get("ID")
            if not gid: continue
            cds_index[gid][norm_id(seqid)].append((start, end, strand, phase_i))
    # ordenar exones
    for gid in cds_index:
        for sid in cds_index[gid]:
            cds_index[gid][sid].sort(key=lambda x: x[0])
    return cds_index

def extract_cds_nt_from_seq(seq: Seq, exons: List[Tuple[int,int,str,int]]) -> str:
    parts = []
    for (start, end, strand, phase) in exons:
        frag = str(seq[start-1:end])
        if strand == "-":
            frag = rc_nt(frag)
        if phase in (1,2):
            frag = frag[phase:]
        parts.append(frag)
    cds = "".join(parts)
    if len(cds) % 3 != 0:
        cds = cds[: len(cds) - (len(cds) % 3)]
    return cds

def pick_best_ref_seqid(gid_dict: Dict[str, List[Tuple[int,int,str,int]]], fasta_ids: List[str]) -> Optional[str]:
    """
    Heurística: match exacto -> match por 'contains' en cualquiera de ambos sentidos -> None
    """
    gff_ids = list(gid_dict.keys())
    # exactos
    for sid in gff_ids:
        if sid in fasta_ids:
            return sid
    # contiene
    for sid in gff_ids:
        for fa in fasta_ids:
            if sid in fa or fa in sid:
                return sid
    return None

# ===================== BUSCAR REGIÓN HOMÓLOGA (AA local SW) =====================
def six_frame_translations(nt: str) -> List[Tuple[str,int,str]]:
    """
    Devuelve AA de los 6 marcos (3 en + y 3 en -), recortando cada fragmento
    a múltiplos de 3 para evitar warnings por codones incompletos.
    Retorna [(AA, frame_offset, strand)]
    """
    out = []
    # hebra +
    for off in (0,1,2):
        frag = nt[off:]
        L = len(frag) - (len(frag) % 3)
        if L >= 3:
            frag = frag[:L]
            out.append((str(Seq(frag).translate()), off, "+"))
    # hebra -
    r = rc_nt(nt)
    for off in (0,1,2):
        frag = r[off:]
        L = len(frag) - (len(frag) % 3)
        if L >= 3:
            frag = frag[:L]
            out.append((str(Seq(frag).translate()), off, "-"))
    return out

def local_align_best_hit(query_aa: str, target_aa: str):
    """
    Alineamiento local AA (Smith-Waterman) con penalización de gaps moderada.
    Retorna el mejor alineamiento (o None).
    """
    alignments = pairwise2.align.localms(query_aa, target_aa, 2, -1, -5, -1)
    if not alignments:
        return None
    return alignments[0]  # best

def find_cds_region_in_nt(query_cds_aa: str, target_nt: str, min_cov: float=0.5, min_id: float=0.3):
    """
    Busca en target_nt (ambas hebras, 3 frames) una región AA homóloga a query_cds_aa (AA).
    Retorna:
      (start_nt, end_nt, strand, frame_offset, cov, pid, aa_pos_start, aa_pos_end)
    donde aa_pos_start/aa_pos_end son índices en la TRADUCCIÓN del marco del target (exclusivo en end).
    """
    best = None
    best_score = -1e9
    qlen = len(query_cds_aa)

    frames = six_frame_translations(target_nt)
    for aa_seq, offset, strand in frames:
        aln = local_align_best_hit(query_cds_aa, aa_seq)
        if aln is None:
            continue
        q_aln, t_aln, score, q_start, q_end = aln.seqA, aln.seqB, aln.score, aln.start, aln.end

        # cobertura e identidad (evitando gaps en ambas)
        matches, comps = 0, 0
        for qa, ta in zip(q_aln, t_aln):
            if qa == "-" or ta == "-":
                continue
            comps += 1
            if qa == ta:
                matches += 1
        cov = comps / qlen if qlen else 0.0
        pid = (matches / comps) if comps else 0.0

        # Mapeo a índices de AA (target) sin gaps
        aa_idx = -1
        t_first = None
        t_last  = None
        for qa, ta in zip(q_aln, t_aln):
            if ta != "-":
                aa_idx += 1
            if qa != "-" and ta != "-":
                if t_first is None:
                    t_first = aa_idx
                t_last = aa_idx
        if t_first is None or t_last is None:
            continue

        # Mapeo AA->NT (coordenadas preliminares del hit)
        if strand == "+":
            nt_start = offset + (t_first * 3)
            nt_end   = offset + ((t_last + 1) * 3)
        else:
            L = len(target_nt)
            rc_nt_start = offset + (t_first * 3)
            rc_nt_end   = offset + ((t_last + 1) * 3)
            nt_start = L - rc_nt_end
            nt_end   = L - rc_nt_start

        # sanity
        nt_start = max(0, min(nt_start, len(target_nt)))
        nt_end   = max(0, min(nt_end,   len(target_nt)))

        if cov >= min_cov and pid >= min_id and (nt_end - nt_start) >= 3:
            if score > best_score:
                best = (nt_start, nt_end, strand, offset, cov, pid, t_first, t_last+1)
                best_score = score

    return best  # o None

# ===================== ALINEAMIENTO + BACKTRANSLATE =====================
def run_aa_alignment(seqs_aa: Dict[str,str], out_faa: Path) -> Dict[str,str]:
    tmp_in = out_faa.with_suffix(".tmp.faa")
    with open(tmp_in, "w") as fh:
        for sid, aa in seqs_aa.items():
            fh.write(f">{sid}\n{aa}\n")

    mafft = which("mafft")
    muscle = which("muscle")

    if mafft:
        cmd = [mafft, "--auto", str(tmp_in)]
        with open(out_faa, "w") as fh:
            p = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, text=True)
            if p.returncode != 0:
                raise RuntimeError(f"Error MAFFT:\n{p.stderr}")
    elif muscle:
        cmd = [muscle, "-align", str(tmp_in), "-output", str(out_faa)]
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"Error MUSCLE:\n{p.stderr}")
    else:
        raise RuntimeError("❌ No se encontró MAFFT ni MUSCLE en PATH.")

    aln = {rec.id: str(rec.seq) for rec in SeqIO.parse(str(out_faa), "fasta")}
    try:
        tmp_in.unlink(missing_ok=True)
    except Exception:
        pass
    return aln

def backtranslate(aa_aln: Dict[str,str], nt_orig: Dict[str,str]) -> Dict[str,str]:
    nt_aln = {}
    for sid, aa_seq in aa_aln.items():
        cods = chunks3(nt_orig[sid])
        i = 0
        out = []
        for aa in aa_seq:
            if aa == "-":
                out.append("---")
            else:
                out.append(cods[i] if i < len(cods) else "---")
                i += 1
        nt_aln[sid] = "".join(out)
    return nt_aln

def pairwise_identity_nt(aln_seqs: Dict[str,str]) -> float:
    ids = list(aln_seqs.keys())
    if len(ids) < 2: return 100.0
    tot, np = 0.0, 0
    for a,b in itertools.combinations(ids, 2):
        sa, sb = aln_seqs[a], aln_seqs[b]
        m, c = 0, 0
        for x,y in zip(sa, sb):
            if x == "-" or y == "-": continue
            c += 1
            if x == y: m += 1
        if c > 0:
            tot += (m/c)*100.0
            np += 1
    return (tot/np) if np else 0.0

# ===================== MAIN =====================
def main():
    print("\n+===================================================+")
    print("|          VIRIONLAB – Alineamiento por codones     |")
    print("|          (robusto a IDs/longitudes, ORF M→*)      |")
    print("+===================================================+\n")

    fasta_path = ask_path("🧬 Ruta del archivo FASTA de nucleótidos: ")
    gff3_path  = ask_path("📑 Ruta del archivo GFF3: ")

    out_root = ensure_outdir()
    print(f"\n📂 Carpeta de salida: {out_root}")

    print("\n📥 Cargando FASTA y GFF3...")
    fasta = read_fasta_norm(fasta_path)
    cds_index = load_cds_from_gff3(gff3_path)

    print(f"✅ {len(fasta)} secuencias cargadas desde FASTA (IDs normalizados)")
    print(f"✅ {len(cds_index)} transcritos (GFF3)\n")

    fasta_ids = list(fasta.keys())

    resumen_rows = []
    n_done, n_skip = 0, 0

    for gid, by_seqid in cds_index.items():
        # 1) seqid de referencia del GFF3 que esté en FASTA (o que calce por heurística)
        ref_sid = pick_best_ref_seqid(by_seqid, fasta_ids)
        if ref_sid is None or ref_sid not in fasta:
            print(f"  · {gid}: no se encontró seqid del GFF3 en FASTA (intenté heurísticas). Omitido.")
            n_skip += 1
            continue

        # 2) CDS de referencia (NT y AA)
        ref_cds_nt = extract_cds_nt_from_seq(fasta[ref_sid], by_seqid[ref_sid])
        if len(ref_cds_nt) < 3:
            print(f"  · {gid}: CDS de referencia vacío/insuficiente. Omitido.")
            n_skip += 1
            continue
        ref_cds_aa = translate_nt(ref_cds_nt)

        # 3) Para CADA secuencia del FASTA: localizar región homóloga y EXTENDER a ORF M→*
        nt_hits: Dict[str, str] = {}
        coords_rows: List[str] = []
        kept = 0

        for sid, seq in fasta.items():
            t_nt = str(seq)
            hit = find_cds_region_in_nt(ref_cds_aa, t_nt, min_cov=0.5, min_id=0.3)
            if hit is None:
                continue

            start_nt, end_nt, strand, offset, cov, pid, aa_pos_start, aa_pos_end = hit

            # Construir secuencia ORIENTADA 5'->3' según hebra y traducir marco completo
            if strand == "+":
                oriented = t_nt
                # AA de todo el marco
                frag_for_frame = oriented[offset:]
                frag_for_frame = frag_for_frame[: len(frag_for_frame) - (len(frag_for_frame) % 3)]
                aa_full = str(Seq(frag_for_frame).translate())
                # Extender a START (M) y STOP (*)
                # Buscar M más cercano ≤ aa_pos_start
                m_idx = None
                for i in range(aa_pos_start, -1, -1):
                    if aa_full[i] == "M":
                        m_idx = i
                        break
                if m_idx is None:
                    m_idx = 0  # si no hay M previo, partimos del inicio del marco

                # Buscar primer * ≥ aa_pos_end
                star_idx = None
                for i in range(aa_pos_end, len(aa_full)):
                    if aa_full[i] == "*":
                        star_idx = i
                        break
                if star_idx is None:
                    star_idx = len(aa_full)  # hasta el fin si no hay STOP

                nt_start2 = offset + (m_idx * 3)
                nt_end2   = offset + (star_idx * 3)  # exclusivo; no incluye el codón stop
                # Si quieres INCLUIR el codón STOP en NT, descomenta:
                # nt_end2 = offset + ((star_idx + 1) * 3)

                # recorte y orientación ya correcta (hebra +)
                frag_nt = oriented[nt_start2:nt_end2]

            else:
                # hebra negativa: trabajamos sobre RC para definir AA y luego mapeamos a coords originales
                oriented = rc_nt(t_nt)
                L = len(t_nt)
                frag_for_frame = oriented[offset:]
                frag_for_frame = frag_for_frame[: len(frag_for_frame) - (len(frag_for_frame) % 3)]
                aa_full = str(Seq(frag_for_frame).translate())

                # Extender a START (M) y STOP (*)
                m_idx = None
                for i in range(aa_pos_start, -1, -1):
                    if aa_full[i] == "M":
                        m_idx = i
                        break
                if m_idx is None:
                    m_idx = 0
                star_idx = None
                for i in range(aa_pos_end, len(aa_full)):
                    if aa_full[i] == "*":
                        star_idx = i
                        break
                if star_idx is None:
                    star_idx = len(aa_full)

                # Coordenadas en RC:
                rc_nt_start2 = offset + (m_idx * 3)
                rc_nt_end2   = offset + (star_idx * 3)  # exclusivo; sin el codón STOP
                # Si quieres INCLUIR STOP:
                # rc_nt_end2 = offset + ((star_idx + 1) * 3)

                # Mapeo RC -> coordenadas originales
                nt_start2 = L - rc_nt_end2
                nt_end2   = L - rc_nt_start2

                # Extraemos del original y orientamos a sentido codificante (RC)
                frag_nt = t_nt[nt_start2:nt_end2]
                frag_nt = rc_nt(frag_nt)

            # Ajuste múltiplo de 3
            frag_nt = frag_nt[: len(frag_nt) - (len(frag_nt) % 3)]
            if len(frag_nt) < 3:
                continue

            nt_hits[sid] = frag_nt
            kept += 1

            # Guardamos coordenadas del tramo en genoma original y metadatos
            coords_rows.append(
                f"{sid}\t{nt_start2+1}\t{nt_end2}\t{strand}\t{offset}\t{cov:.3f}\t{pid:.3f}\tMidx={m_idx}\tStopIdx={star_idx}"
            )

        if kept < 2:
            print(f"  · {gid}: solo {kept} secuencia(s) con ORF M→* válido -> omitido.")
            n_skip += 1
            continue

        # 4) Alinear AA y retrotraducir
        aa_by = {sid: translate_nt(nt) for sid, nt in nt_hits.items()}

        gene_dir = out_root / gid.replace("/", "_")
        gene_dir.mkdir(exist_ok=True)

        aa_aln_path = gene_dir / f"{gid}.aa.aln.fasta"
        nt_aln_path = gene_dir / f"{gid}.codon.aln.fasta"
        hits_path   = gene_dir / f"{gid}.hit_coordinates.tsv"

        print(f"🧯 Alineando proteínas para {gid}…")
        aa_aln = run_aa_alignment(aa_by, aa_aln_path)
        print(f"🔁 Retrotraducción a codones para {gid}…")
        nt_aln = backtranslate(aa_aln, nt_hits)

        # Guardar
        with open(aa_aln_path, "w") as fh:
            for sid, aaseq in aa_aln.items():
                fh.write(f">{sid}\n{aaseq}\n")
        with open(nt_aln_path, "w") as fh:
            for sid, ntseq in nt_aln.items():
                fh.write(f">{sid}\n{ntseq}\n")
        with open(hits_path, "w") as fh:
            fh.write("#seqid\tnt_start(1-based)\tnt_end(exclusive)\tstrand\tframe_offset\tAA_coverage\tAA_identity\tM_index\tStop_index\n")
            for r in coords_rows:
                fh.write(r + "\n")

        # 5) Métricas
        any_nt = next(iter(nt_aln.values()))
        aln_codons = len(any_nt) // 3
        pid_nt = pairwise_identity_nt(nt_aln)

        resumen_rows.append([
            gid, kept, aln_codons, f"{pid_nt:.2f}",
            str(aa_aln_path), str(nt_aln_path), str(hits_path)
        ])
        n_done += 1

    # 6) RESUMEN
    resumen_path = out_root / "RESUMEN.tsv"
    with open(resumen_path, "w") as fh:
        fh.write("transcript_id\tn_sequences\taligned_length_codons\tmean_pairwise_identity_nt_percent\naa_alignment\tcodon_alignment\thit_coordinates_file\n")
        for row in resumen_rows:
            fh.write("\t".join(map(str,row)) + "\n")

    print("\n🎉 Proceso completado.")
    print(f"   Transcritos alineados: {n_done}")
    print(f"   Transcritos omitidos: {n_skip}")
    print(f"📄 Resumen: {resumen_path}")
    if resumen_rows:
        print("🔎 Vista rápida:")
        for row in resumen_rows[:5]:
            gid, nseq, codlen, pid, aa_p, nt_p, hit_p = row
            print(f"  · {gid}: {nseq} secuencias | {codlen} codones | identidad NT media {pid}%")
    print(f"\n📂 Carpeta de salida: {out_root.resolve()}\n")

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"\n💥 Error: {e}")
        sys.exit(1)
