#!/usr/bin/env python3
"""
rcsb_like_relevance.py — Make local MMseqs2 hits feel like RCSB.org's ranked results.

This script ingests MMseqs2 tabular output (TSV) and OPTIONAL structure metadata,
then computes a 0–1 "relevance" score by blending:

  • Alignment strength (bit score, -log10(E), identity, coverage)
  • Structure quality (resolution, method)
  • Recency (release_date, optional)
  • Antibody chain pairing bonus (if heavy+light both map to the same entry)

The goal is NOT to reproduce RCSB's exact private scoring, but to approximate the
behavior of metadata-weighted ranking so your local mirror yields similar ordering.

Inputs
------
1) MMseqs2 results (TSV). You can produce it with, e.g.,

   mmseqs easy-search queries.fasta targets.fasta out.m8 tmpdir \
       --format-output "query,target,evalue,bits,alnlen,pident,qcov,tcov,qstart,qend,tstart,tend"

   (Adjust columns as you prefer — this script auto-detects core fields by name.)

2) OPTIONAL metadata CSV/TSV with columns:
   - entry_id               (e.g., "7LSS" or "AF-Q5VWK5-F1")
   - method                 (e.g., "X-RAY DIFFRACTION", "ELECTRON MICROSCOPY")
   - resolution             (float Å; lower is better; NaN allowed)
   - release_date           (YYYY-MM-DD; optional)
   - antibody_flag          (0/1; optional — set 1 for antibody structures)

3) OPTIONAL chain-pairing map (TSV): which query IDs represent Heavy vs Light
   for the same biological sequence pair, e.g.,

       pair_id    query_id   chain_type
       P1         HV001      H
       P1         LV001      L
       P2         HV002      H
       P2         LV002      L

   If both H and L map to the SAME target entry_id, we award a small bonus.

Output
------
A TSV with one row per (query,target) including the composite 0–1 relevance score
and a per-query rank. You can choose to keep top-k per query.

Scoring (defaults, customizable via CLI)
---------------------------------------
We combine feature terms with a logistic squashing:
  s = sigmoid( w1*bscore + w2*logE + w3*(ident*cov) + w4*quality + w5*pair_bonus )

Where:
  bscore   = min-max normalized bit score (per-query)
  logE     = min-max normalized -log10(E + 1e-200) (per-query)
  ident    = pident/100
  cov      = min(qcov, tcov) in [0,1]
  quality  = structure-quality composite in [0,1] (resolution + method + recency)
  pair_bonus ∈ {0, bonus_value} if both H and L for a pair hit the same entry

Weights default: w1=0.35, w2=0.25, w3=0.20, w4=0.15, w5=0.05

These are reasonable priors: alignment dominates, metadata nudges, pairing is a tiebreaker.

Usage
-----
python rcsb_like_relevance.py \
  --mmseqs out.m8 \
  --metadata pdb_meta.tsv \
  --pairs chain_pairs.tsv \
  --topk 25 \
  --out ranked.tsv

Author: ChatGPT (for Troy). License: MIT.
"""
from __future__ import annotations

import argparse
import csv
import dataclasses as dc
import math
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple


# --------------------------- Utilities ---------------------------


def _sigmoid(x: float) -> float:
    # Clamp for stability
    if x < -60:
        return 0.0
    if x > 60:
        return 1.0
    return 1.0 / (1.0 + math.exp(-x))


def _safe_float(x: str, default: float = float("nan")) -> float:
    try:
        return float(x)
    except Exception:
        return default


def _parse_date(d: str) -> Optional[datetime]:
    for fmt in ("%Y-%m-%d", "%Y/%m/%d", "%d-%m-%Y"):
        try:
            return datetime.strptime(d, fmt)
        except Exception:
            pass
    return None


# --------------------------- Data Models ---------------------------


@dc.dataclass
class Hit:
    query: str
    target: str
    evalue: float
    bits: float
    alnlen: Optional[float]
    pident: Optional[float]  # 0-100
    qcov: Optional[float]  # 0-100 or 0-1; we'll auto-scale
    tcov: Optional[float]  # 0-100 or 0-1; we'll auto-scale


@dc.dataclass
class Meta:
    entry_id: str
    method: Optional[str] = None
    resolution: Optional[float] = None
    release_date: Optional[datetime] = None
    antibody_flag: Optional[int] = None


# --------------------------- I/O Parsers ---------------------------

CORE_FIELDS = {
    "query": {"query", "qheader", "qseqid", "qId", "qId2"},
    "target": {"target", "theader", "sseqid", "tId", "tId2", "target_id"},
    "evalue": {"evalue", "eVal", "Evalue", "eval"},
    "bits": {"bits", "bitscore", "bitScore", "bit"},
    "alnlen": {"alnlen", "alnLen", "length"},
    "pident": {"pident", "pIdent", "ident", "identity"},
    "qcov": {"qcov", "qcovhsp", "qCov", "qcovs"},
    "tcov": {"tcov", "tcovhsp", "tCov", "tcovs"},
}


def _auto_header_index(header: List[str]) -> Dict[str, int]:
    idx: Dict[str, int] = {}
    for need, aliases in CORE_FIELDS.items():
        for i, h in enumerate(header):
            if h.strip() in aliases:
                idx[need] = i
                break
    missing = [k for k in ("query", "target", "evalue", "bits") if k not in idx]
    if missing:
        raise ValueError(f"MMseqs2 TSV missing required columns: {missing}. Got header: {header}")
    return idx


def read_mmseqs(path: Path) -> List[Hit]:
    hits: List[Hit] = []
    with path.open("r", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        idx = _auto_header_index(header)
        for row in reader:
            try:

                def g(name: str) -> Optional[str]:
                    j = idx.get(name)
                    return row[j] if j is not None else None

                hits.append(
                    Hit(
                        query=g("query") or "",
                        target=(g("target") or "").upper(),
                        evalue=_safe_float(g("evalue") or "nan"),
                        bits=_safe_float(g("bits") or "nan"),
                        alnlen=_safe_float(g("alnlen") or "nan"),
                        pident=_safe_float(g("pident") or "nan"),
                        qcov=_safe_float(g("qcov") or "nan"),
                        tcov=_safe_float(g("tcov") or "nan"),
                    )
                )
            except Exception:
                continue
    return hits


def read_metadata(path: Optional[Path]) -> Dict[str, Meta]:
    if not path:
        return {}
    meta: Dict[str, Meta] = {}
    with path.open("r", newline="") as f:
        # auto delimiter
        sample = f.read(4096)
        delim = "\t" if sample.count("\t") >= sample.count(",") else ","
        f.seek(0)
        reader = csv.DictReader(f, delimiter=delim)
        for r in reader:
            entry = (r.get("entry_id") or r.get("pdb_id") or r.get("entry") or "").upper()
            if not entry:
                continue
            m = Meta(
                entry_id=entry,
                method=r.get("method") or r.get("experimental_method"),
                resolution=_safe_float(r.get("resolution") or "nan"),
                release_date=_parse_date(r.get("release_date") or ""),
                antibody_flag=int(r["antibody_flag"]) if r.get("antibody_flag") else None,
            )
            meta[entry] = m
    return meta


def read_pairs(path: Optional[Path]) -> Dict[str, Dict[str, str]]:
    """Return mapping: pair_id -> {chain_type -> query_id}
    chain_type should be 'H' or 'L'.
    """
    if not path:
        return {}
    pairs: Dict[str, Dict[str, str]] = defaultdict(dict)
    with path.open("r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"pair_id", "query_id", "chain_type"}
        if not required.issubset({c.strip() for c in reader.fieldnames or []}):
            raise ValueError("pairs file must have columns: pair_id\tquery_id\tchain_type")
        for r in reader:
            pid = r["pair_id"].strip()
            qid = r["query_id"].strip()
            ctype = r["chain_type"].strip().upper()
            if ctype not in ("H", "L"):
                continue
            pairs[pid][ctype] = qid
    return pairs


# --------------------------- Scoring ---------------------------


@dc.dataclass
class Weights:
    w_bits: float = 0.35
    w_logE: float = 0.25
    w_identcov: float = 0.20
    w_quality: float = 0.15
    w_pair: float = 0.05


def _minmax(values: List[float]) -> Tuple[float, float]:
    vals = [v for v in values if math.isfinite(v)]
    if not vals:
        return (0.0, 1.0)
    return (min(vals), max(vals))


def _norm(value: float, vmin: float, vmax: float) -> float:
    if not math.isfinite(value):
        return 0.0
    if vmax <= vmin:
        return 0.0
    x = (value - vmin) / (vmax - vmin)
    if x < 0:
        return 0.0
    if x > 1:
        return 1.0
    return x


def _quality_score(
    meta: Optional[Meta], now: Optional[datetime], method_w: float, resolution_w: float, recency_w: float
) -> float:
    if meta is None:
        return 0.0
    score = 0.0

    # Method — gentle boost for X-ray/EM/NMR, neutral otherwise
    method = (meta.method or "").upper()
    if method:
        if "X-RAY" in method:
            score += method_w * 1.0
        elif "ELECTRON" in method:
            score += method_w * 0.9
        elif "NMR" in method:
            score += method_w * 0.7
        else:
            score += method_w * 0.5  # computed/other

    # Resolution — map 0.6–4.0 Å → 1.0–0.0 (clip)
    if meta.resolution and math.isfinite(meta.resolution):
        r = max(0.6, min(4.0, meta.resolution))
        res_norm = 1.0 - (r - 0.6) / (4.0 - 0.6)
        score += resolution_w * res_norm

    # Recency — newer gets slight boost over 15 years window
    if now and meta.release_date:
        years = max(0.0, (now - meta.release_date).days / 365.25)
        # 0 yrs → 1.0, 15+ yrs → 0.0
        rec_norm = max(0.0, 1.0 - min(15.0, years) / 15.0)
        score += recency_w * rec_norm

    return max(0.0, min(1.0, score))


def compute_scores(
    hits: List[Hit],
    meta_map: Dict[str, Meta],
    weights: Weights,
    pair_bonus: float = 0.15,
    method_w: float = 0.34,
    resolution_w: float = 0.33,
    recency_w: float = 0.33,
    pairs: Optional[Dict[str, Dict[str, str]]] = None,
    topk: Optional[int] = None,
) -> List[Dict[str, object]]:
    """Return per-hit dicts with composite score and per-query rank."""
    now = datetime.utcnow()
    # group by query
    by_q: Dict[str, List[Hit]] = defaultdict(list)
    for h in hits:
        by_q[h.query].append(h)

    # Precompute pair co-hits: (pair_id -> set of entry_ids that both H&L hit)
    pair_shared: Dict[str, set] = defaultdict(set)
    q_to_pair: Dict[str, str] = {}
    if pairs:
        for pid, m in pairs.items():
            for _, qid in m.items():
                q_to_pair[qid] = pid

    rows: List[Dict[str, object]] = []

    for q, hs in by_q.items():
        # normalize bit scores and -log10(E) within this query
        bits = [h.bits for h in hs]
        lEs = [(-math.log10(h.evalue + 1e-200)) if math.isfinite(h.evalue) else float("nan") for h in hs]
        bmin, bmax = _minmax(bits)
        emin, emax = _minmax(lEs)

        # compute provisional rows (without pair bonus yet)
        tmp: List[Dict[str, object]] = []
        for h, lE in zip(hs, lEs):
            b = _norm(h.bits, bmin, bmax)
            e = _norm(lE, emin, emax)

            ident = (h.pident or 0.0) / 100.0
            qcov = h.qcov or 0.0
            tcov = h.tcov or 0.0
            # Auto-scale coverage if it looks like percentages
            if qcov > 1.0 or tcov > 1.0:
                qcov *= 0.01
                tcov *= 0.01
            cov = min(max(qcov, 0.0), max(tcov, 0.0))  # conservative min; change to max if desired

            quality = _quality_score(meta_map.get(h.target), now, method_w, resolution_w, recency_w)

            linear = (
                weights.w_bits * b
                + weights.w_logE * e
                + weights.w_identcov * (ident * cov)
                + weights.w_quality * quality
            )

            tmp.append(
                {
                    "query": h.query,
                    "target": h.target,
                    "evalue": h.evalue,
                    "bits": h.bits,
                    "pident": h.pident,
                    "qcov": qcov,
                    "tcov": tcov,
                    "quality": quality,
                    "linear": linear,
                    "pair_bonus": 0.0,
                }
            )

        # Optionally compute pair bonus if this query belongs to a pair
        pid = q_to_pair.get(q)
        if pid and pairs and len(pairs.get(pid, {})) == 2:
            # build maps from target->whichQueryHits
            Hq = pairs[pid].get("H")
            Lq = pairs[pid].get("L")
            if Hq and Lq:
                targets_H = {r["target"] for r in tmp if r["query"] == Hq}
                targets_L = {r["target"] for r in tmp if r["query"] == Lq}
                shared = targets_H.intersection(targets_L)
                pair_shared[pid] = shared
                if shared:
                    for r in tmp:
                        if r["target"] in shared:
                            r["pair_bonus"] = pair_bonus

        # finalize with sigmoid and rank
        for r in tmp:
            score = _sigmoid(r["linear"] + weights.w_pair * r["pair_bonus"])
            r["score"] = score

        tmp.sort(key=lambda d: d["score"], reverse=True)
        if topk is not None:
            tmp = tmp[:topk]
        for i, r in enumerate(tmp, start=1):
            r["rank"] = i
        rows.extend(tmp)

    return rows


# --------------------------- CLI ---------------------------


def main():
    ap = argparse.ArgumentParser(description="Approximate RCSB-like relevance for local MMseqs2 results")
    ap.add_argument("--mmseqs", required=True, type=Path, help="MMseqs2 TSV with header")
    ap.add_argument("--metadata", type=Path, default=None, help="Metadata CSV/TSV (optional)")
    ap.add_argument("--pairs", type=Path, default=None, help="Heavy/Light pairing TSV (optional)")
    ap.add_argument("--topk", type=int, default=None, help="Keep top-k per query")
    ap.add_argument("--out", type=Path, required=True, help="Output TSV path")
    ap.add_argument(
        "--weights", type=str, default="0.35,0.25,0.20,0.15,0.05", help="w_bits,w_logE,w_identcov,w_quality,w_pair"
    )
    ap.add_argument(
        "--pair_bonus", type=float, default=0.15, help="Bonus added before sigmoid when both H&L hit same entry"
    )
    ap.add_argument(
        "--quality_weights", type=str, default="0.34,0.33,0.33", help="method,resolution,recency weights (sum≈1)"
    )

    args = ap.parse_args()

    w_bits, w_logE, w_identcov, w_quality, w_pair = [float(x) for x in args.weights.split(",")]
    method_w, resolution_w, recency_w = [float(x) for x in args.quality_weights.split(",")]

    weights = Weights(w_bits, w_logE, w_identcov, w_quality, w_pair)

    hits = read_mmseqs(args.mmseqs)
    meta = read_metadata(args.metadata)
    pairs = read_pairs(args.pairs)

    rows = compute_scores(
        hits,
        meta_map=meta,
        weights=weights,
        pair_bonus=args.pair_bonus,
        method_w=method_w,
        resolution_w=resolution_w,
        recency_w=recency_w,
        pairs=pairs,
        topk=args.topk,
    )

    # write output
    with args.out.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            ["query", "target", "rank", "score", "evalue", "bits", "pident", "qcov", "tcov", "quality", "pair_bonus"]
        )
        for r in rows:
            w.writerow(
                [
                    r.get("query"),
                    r.get("target"),
                    r.get("rank"),
                    f"{r.get('score'):.6f}",
                    r.get("evalue"),
                    r.get("bits"),
                    r.get("pident"),
                    r.get("qcov"),
                    r.get("tcov"),
                    f"{r.get('quality'):.3f}",
                    f"{r.get('pair_bonus'):.3f}",
                ]
            )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
