#!/usr/bin/env python3
"""Evidence-graded, multi-ontology evaluation of disease/phenotype predictions.

Primary matching tiers:
  strict              Level 1: same concept / explicit equivalence
  ontology_expanded   Levels 1-2: plus ontology hierarchy and directional mappings
  evidence_expanded   Levels 1-3: plus documented curated biological relationships

Level 4 relationships are candidate-only and never contribute to TP/FP/FN.

Inputs:
  * accepted.txt containing ACCEPTED RESULT log lines, OR a CSV/TSV with rsID
    and disease/phenotype columns.
  * recursively discovered disease_summary.json files. Folder names must end
    in an rsID (e.g. chr2-...-SPI1-rs10173538).
  * MONDO/EFO/HPO/CL ontology files readable by Pronto (OBO or OWL).
  * optional curated relationship TSV and cross-ontology mapping TSV.

Curated TSV required columns:
  known_disease, predicted_disease, relationship
Optional columns: source, evidence, reviewer, date
Each row is a reviewed, evidence-supported relationship (Level 3).

Cross-ontology TSV required columns:
  known_id, predicted_id, relationship
Optional columns: source, evidence, confidence
relationship values: equivalent, known_broader, known_narrower, related
The direction is always expressed from the known term to the predicted term.

Dependencies: pandas, pronto. Python >= 3.9.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
import unicodedata
from collections import defaultdict, deque
from difflib import SequenceMatcher
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

import pandas as pd
import pronto

SCRIPT_VERSION = "2.1.0"

# Evidence levels are deliberately not interchangeable.
LEVELS = {
    "strict": 1,
    "ontology_expanded": 2,
    "evidence_expanded": 3,
}
RELATION_LEVEL = {
    "exact_text": 1,
    "ontology_equivalent": 1,
    "exact_synonym": 1,
    "crosswalk_equivalent": 1,
    "hierarchical_predicted_more_specific": 2,
    "hierarchical_predicted_broader": 2,
    "synonym_predicted_more_specific": 2,
    "synonym_predicted_broader": 2,
    "crosswalk_predicted_more_specific": 2,
    "crosswalk_predicted_broader": 2,
    "crosswalk_close": 3,
    "curated_biological_relationship": 3,
}


def normalize_term(value: Any) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    value = unicodedata.normalize("NFKD", str(value))
    value = value.encode("ascii", "ignore").decode("ascii").lower()
    value = re.sub(r"[^a-z0-9]+", " ", value)
    return " ".join(value.split())


def safe_float(value: Any, default: float = float("nan")) -> float:
    try:
        result = float(value)
        return result if math.isfinite(result) else default
    except (TypeError, ValueError):
        return default


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def synonym_scope(synonym: Any) -> str:
    scope = getattr(synonym, "scope", "RELATED")
    if scope is None:
        return "RELATED"
    return str(scope).split(".")[-1].upper()


class OntologyMatcher:
    """Index one ontology, retaining synonym scope and shortest is_a paths."""

    def __init__(self, ontology_file: str | Path, ontology_name: str):
        self.name = ontology_name.upper()
        self.path = Path(ontology_file)
        if not self.path.is_file():
            raise FileNotFoundError(self.path)

        print(f"\nLoading {self.name} ontology from {self.path}...")
        self.ontology = pronto.Ontology(str(self.path))
        self.terms: Dict[str, Any] = {}
        self.labels: Dict[str, Set[str]] = defaultdict(set)
        self.synonyms: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
        self.alt_id_to_primary: Dict[str, str] = {}
        self.parents: Dict[str, Set[str]] = defaultdict(set)
        self.ancestor_distances: Dict[str, Dict[str, int]] = {}
        self.term_names: Dict[str, str] = {}

        for term in self.ontology.terms():
            if getattr(term, "obsolete", False):
                continue
            tid = str(term.id)
            self.terms[tid] = term
            self.term_names[tid] = str(term.name or "")
            label = normalize_term(term.name)
            if label:
                self.labels[label].add(tid)
            for syn in getattr(term, "synonyms", []):
                description = str(getattr(syn, "description", "") or "")
                norm = normalize_term(description)
                if norm:
                    scope = synonym_scope(syn)
                    self.synonyms[norm].append((tid, scope))
            alt_ids = getattr(term, "alt_ids", None)
            if alt_ids is None:
                alt_ids = getattr(term, "alternate_ids", [])
            for alt_id in alt_ids or []:
                self.alt_id_to_primary[str(alt_id)] = tid

        # Pronto's distance=1 returns direct asserted superclasses. If a Pronto
        # release does not accept this argument, fail clearly rather than
        # silently converting transitive closure into an invented path length.
        for tid, term in self.terms.items():
            try:
                direct = term.superclasses(distance=1, with_self=False)
            except TypeError as exc:
                raise RuntimeError(
                    "This script requires a Pronto version supporting "
                    "Term.superclasses(distance=1, with_self=False). "
                    "Please upgrade Pronto (e.g. pip install -U pronto)."
                ) from exc
            for parent in direct:
                if not getattr(parent, "obsolete", False):
                    pid = str(parent.id)
                    if pid in self.terms and pid != tid:
                        self.parents[tid].add(pid)

        # BFS from each term gives shortest asserted is_a path lengths.
        for start in self.terms:
            distances: Dict[str, int] = {}
            queue = deque((p, 1) for p in self.parents.get(start, set()))
            while queue:
                node, distance = queue.popleft()
                if node == start:
                    continue
                if node in distances and distances[node] <= distance:
                    continue
                distances[node] = distance
                for parent in self.parents.get(node, set()):
                    if parent not in distances or distances[parent] > distance + 1:
                        queue.append((parent, distance + 1))
            self.ancestor_distances[start] = distances

        n_syn = sum(len(v) for v in self.synonyms.values())
        print(
            f"Loaded {len(self.terms):,} {self.name} terms; "
            f"{len(self.labels):,} labels; {n_syn:,} scoped synonym entries"
        )

    def canonical_id(self, term_id: str) -> str:
        return self.alt_id_to_primary.get(str(term_id), str(term_id))

    def resolve_labels(self, value: str) -> Set[str]:
        return set(self.labels.get(normalize_term(value), set()))

    def resolve_exact_synonyms(self, value: str) -> Set[str]:
        return {
            self.canonical_id(tid)
            for tid, scope in self.synonyms.get(normalize_term(value), [])
            if scope == "EXACT"
        }

    def scoped_synonym_candidates(self, known: str, predicted: str) -> List[dict]:
        """Directional BROAD/NARROW synonym evidence; not treated as exact."""
        kn = normalize_term(known)
        pn = normalize_term(predicted)
        out = []
        # Predicted phrase is a scoped synonym of the known concept.
        for tid, scope in self.synonyms.get(pn, []):
            if tid in self.resolve_labels(known):
                if scope == "BROAD":
                    out.append({"relation": "synonym_predicted_broader", "term_id": tid})
                elif scope == "NARROW":
                    out.append({"relation": "synonym_predicted_more_specific", "term_id": tid})
        # Known phrase is a scoped synonym of the predicted concept.
        for tid, scope in self.synonyms.get(kn, []):
            if tid in self.resolve_labels(predicted):
                if scope == "BROAD":
                    out.append({"relation": "synonym_predicted_more_specific", "term_id": tid})
                elif scope == "NARROW":
                    out.append({"relation": "synonym_predicted_broader", "term_id": tid})
        return out

    def hierarchy_candidates(self, known: str, predicted: str) -> List[dict]:
        known_ids = self.resolve_labels(known) | self.resolve_exact_synonyms(known)
        predicted_ids = self.resolve_labels(predicted) | self.resolve_exact_synonyms(predicted)
        out = []
        for kid in sorted(known_ids):
            for pid in sorted(predicted_ids):
                if kid == pid:
                    continue
                p_anc = self.ancestor_distances.get(pid, {})
                k_anc = self.ancestor_distances.get(kid, {})
                if kid in p_anc:
                    out.append({
                        "relation": "hierarchical_predicted_more_specific",
                        "known_id": kid, "predicted_id": pid,
                        "path_length": p_anc[kid],
                        "path_direction": f"{pid} -> ... -> {kid}",
                    })
                if pid in k_anc:
                    out.append({
                        "relation": "hierarchical_predicted_broader",
                        "known_id": kid, "predicted_id": pid,
                        "path_length": k_anc[pid],
                        "path_direction": f"{kid} -> ... -> {pid}",
                    })
        return out

    def shared_ancestor_candidates(self, known: str, predicted: str, max_total_distance: int) -> List[dict]:
        known_ids = self.resolve_labels(known) | self.resolve_exact_synonyms(known)
        predicted_ids = self.resolve_labels(predicted) | self.resolve_exact_synonyms(predicted)
        best = None
        for kid in known_ids:
            kd = self.ancestor_distances.get(kid, {})
            for pid in predicted_ids:
                pdist = self.ancestor_distances.get(pid, {})
                common = set(kd).intersection(pdist)
                for ancestor in common:
                    total = kd[ancestor] + pdist[ancestor]
                    if total == 0 or total > max_total_distance:
                        continue
                    item = (total, ancestor, kid, pid, kd[ancestor], pdist[ancestor])
                    if best is None or item < best:
                        best = item
        if best is None:
            return []
        total, ancestor, kid, pid, kd, pdist = best
        return [{
            "relation": "candidate_shared_ancestor",
            "ontology": self.name,
            "known_id": kid,
            "predicted_id": pid,
            "common_ancestor_id": ancestor,
            "common_ancestor_name": self.term_names.get(ancestor, ""),
            "known_to_ancestor_distance": kd,
            "predicted_to_ancestor_distance": pdist,
            "total_path_length": total,
        }]


# Controlled lexical components are used ONLY to generate review candidates.
# They never establish a Level 1-3 match or contribute to performance metrics.
BIOLOGICAL_ENTITIES = {
    "neutrophil": ("neutrophil", "neutrophils"),
    "eosinophil": ("eosinophil", "eosinophils"),
    "lymphocyte": ("lymphocyte", "lymphocytes"),
    "monocyte": ("monocyte", "monocytes"),
    "basophil": ("basophil", "basophils"),
    "leukocyte": ("leukocyte", "leukocytes", "white blood cell", "white blood cells"),
    "platelet": ("platelet", "platelets", "thrombocyte", "thrombocytes"),
    "erythrocyte": ("erythrocyte", "erythrocytes", "red blood cell", "red blood cells"),
    "hemoglobin": ("hemoglobin", "haemoglobin"),
}
MEASUREMENT_TERMS = {
    "count": ("count", "number"),
    "percentage": ("percentage", "percent", "%"),
    "concentration": ("concentration",),
    "level": ("level",),
    "ratio": ("ratio",),
    "volume": ("volume",),
    "activity": ("activity",),
    "expression": ("expression",),
}


def detected_components(term: str) -> Tuple[Set[str], Set[str]]:
    normalized = f" {normalize_term(term)} "
    entities = {entity for entity, aliases in BIOLOGICAL_ENTITIES.items()
                if any(f" {normalize_term(alias)} " in normalized for alias in aliases)}
    measurements = {measurement for measurement, aliases in MEASUREMENT_TERMS.items()
                    if any(f" {normalize_term(alias)} " in normalized for alias in aliases)}
    return entities, measurements


class MultiOntologyMatcher:
    def __init__(self, paths: Dict[str, Optional[str]]):
        self.matchers: Dict[str, OntologyMatcher] = {}
        for name, path in paths.items():
            if not path:
                continue
            p = Path(path)
            if not p.is_file():
                print(f"WARNING: {name} ontology not found at {p}; skipping")
                continue
            self.matchers[name.upper()] = OntologyMatcher(p, name)
        if not self.matchers:
            raise RuntimeError("No ontology loaded. Supply at least one valid ontology.")

    def evidence(self, known: str, predicted: str) -> List[dict]:
        evidence: List[dict] = []
        kn, pn = normalize_term(known), normalize_term(predicted)
        if kn and kn == pn:
            evidence.append({
                "level": 1, "relation": "exact_text", "ontology": "name",
                "source": "normalized_label_equality", "evidence": "Normalized strings are identical.",
                "path_length": 0,
            })

        for name, matcher in self.matchers.items():
            # Exact ontology labels and exact-scope synonyms.
            k_labels = matcher.resolve_labels(known)
            p_labels = matcher.resolve_labels(predicted)
            k_exact_syn = matcher.resolve_exact_synonyms(known)
            p_exact_syn = matcher.resolve_exact_synonyms(predicted)
            k_all = k_labels | k_exact_syn
            p_all = p_labels | p_exact_syn
            common = sorted(k_all.intersection(p_all))
            for tid in common:
                evidence.append({
                    "level": 1,
                    "relation": "exact_synonym" if (tid in k_exact_syn or tid in p_exact_syn) else "ontology_equivalent",
                    "ontology": name, "source": "ontology_label_or_exact_synonym",
                    "known_id": tid, "predicted_id": tid,
                    "term_name": matcher.term_names.get(tid, ""),
                    "evidence": "Both terms resolve to the same canonical ontology concept.",
                    "path_length": 0,
                })

            for item in matcher.hierarchy_candidates(known, predicted):
                evidence.append({
                    "level": 2, "ontology": name,
                    "source": "asserted_is_a_hierarchy",
                    "evidence": "Directional subclass relationship in the ontology.",
                    **item,
                })
            for item in matcher.scoped_synonym_candidates(known, predicted):
                evidence.append({
                    "level": 2, "ontology": name,
                    "source": "obo_scoped_synonym",
                    "evidence": "Directional BROAD/NARROW synonym scope.",
                    "path_length": None,
                    **item,
                })
        return deduplicate_evidence(evidence)

    def candidates(self, known: str, predicted: str, max_shared_distance: int = 4) -> List[dict]:
        out = []
        # Ambiguity alone provides no evidence that the labels are related.
        # Shared biological entity with differing measurement type is a useful
        # phenotype-review cue (e.g. absolute count vs percentage), not a match.
        known_entities, known_measures = detected_components(known)
        predicted_entities, predicted_measures = detected_components(predicted)
        shared_entities = known_entities & predicted_entities
        if shared_entities and known_measures and predicted_measures and known_measures != predicted_measures:
            out.append({"relation": "candidate_related_measurement", "ontology": "component_heuristic",
                        "shared_biological_entities": ";".join(sorted(shared_entities)),
                        "known_measurements": ";".join(sorted(known_measures)),
                        "predicted_measurements": ";".join(sorted(predicted_measures)),
                        "evidence": "Same recognized biological entity but differing measurement descriptors; manual review required."})
        for name, matcher in self.matchers.items():
            out.extend(matcher.shared_ancestor_candidates(known, predicted, max_shared_distance))
            # RELATED synonyms are explicitly candidate-only.
            kn = normalize_term(known)
            pn = normalize_term(predicted)
            for tid, scope in matcher.synonyms.get(pn, []):
                if scope == "RELATED" and tid in matcher.resolve_labels(known):
                    out.append({"relation": "candidate_related_synonym", "ontology": name,
                                "known_id": tid, "predicted_id": tid,
                                "evidence": "OBO RELATED synonym; not an equivalence assertion."})
            for tid, scope in matcher.synonyms.get(kn, []):
                if scope == "RELATED" and tid in matcher.resolve_labels(predicted):
                    out.append({"relation": "candidate_related_synonym", "ontology": name,
                                "known_id": tid, "predicted_id": tid,
                                "evidence": "OBO RELATED synonym; not an equivalence assertion."})
        return out


def deduplicate_evidence(items: List[dict]) -> List[dict]:
    seen = set()
    out = []
    for item in items:
        key = tuple((k, str(item.get(k, ""))) for k in
                    ("level", "relation", "ontology", "source", "known_id", "predicted_id", "path_length"))
        if key not in seen:
            seen.add(key)
            out.append(item)
    return out


def load_curated_relationships(path: Optional[str]) -> Dict[Tuple[str, str], List[dict]]:
    mappings: Dict[Tuple[str, str], List[dict]] = defaultdict(list)
    if not path or not Path(path).is_file():
        print("No curated relationship TSV supplied (optional).")
        return mappings
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    required = {"known_disease", "predicted_disease", "relationship"}
    if not required.issubset(df.columns):
        raise ValueError(f"Curated TSV must contain columns {sorted(required)}")
    for _, row in df.iterrows():
        k, p = normalize_term(row["known_disease"]), normalize_term(row["predicted_disease"])
        if not k or not p:
            continue
        mappings[(k, p)].append({
            "level": 3, "relation": "curated_biological_relationship",
            "relationship_detail": str(row["relationship"]).strip(),
            "ontology": "curated", "source": str(row.get("source", "") or "curated_tsv"),
            "evidence": str(row.get("evidence", "") or ""),
            "reviewer": str(row.get("reviewer", "") or ""),
            "date": str(row.get("date", "") or ""),
        })
    print(f"Loaded {sum(map(len, mappings.values()))} curated relationship rows")
    return mappings


def load_crosswalk(path: Optional[str]) -> Dict[Tuple[str, str], List[dict]]:
    mappings: Dict[Tuple[str, str], List[dict]] = defaultdict(list)
    if not path or not Path(path).is_file():
        print("No cross-ontology mapping TSV supplied (optional).")
        return mappings
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    required = {"known_id", "predicted_id", "relationship"}
    if not required.issubset(df.columns):
        raise ValueError(f"Crosswalk TSV must contain columns {sorted(required)}")
    rel_map = {
        "equivalent": (1, "crosswalk_equivalent"),
        "known_broader": (2, "crosswalk_predicted_more_specific"),
        "known_narrower": (2, "crosswalk_predicted_broader"),
        "related": (3, "crosswalk_close"),
    }
    for _, row in df.iterrows():
        rel = str(row["relationship"]).strip().lower()
        if rel not in rel_map:
            raise ValueError(f"Unsupported crosswalk relationship {rel!r}; use {sorted(rel_map)}")
        level, relation = rel_map[rel]
        key = (str(row["known_id"]).strip(), str(row["predicted_id"]).strip())
        mappings[key].append({
            "level": level, "relation": relation, "ontology": "cross_ontology",
            "source": str(row.get("source", "") or "crosswalk_tsv"),
            "evidence": str(row.get("evidence", "") or ""),
            "confidence": str(row.get("confidence", "") or ""),
        })
    print(f"Loaded {sum(map(len, mappings.values()))} cross-ontology mapping rows")
    return mappings


def extract_id_candidates(name: str, ontologies: MultiOntologyMatcher) -> Set[str]:
    ids = set()
    for matcher in ontologies.matchers.values():
        ids.update(matcher.resolve_labels(name))
        ids.update(matcher.resolve_exact_synonyms(name))
    return ids


def all_pair_evidence(known: str, predicted: str, ontologies: MultiOntologyMatcher,
                      curated: dict, crosswalk: dict) -> List[dict]:
    evidence = ontologies.evidence(known, predicted)
    k_norm, p_norm = normalize_term(known), normalize_term(predicted)
    evidence.extend(curated.get((k_norm, p_norm), []))
    known_ids = extract_id_candidates(known, ontologies)
    predicted_ids = extract_id_candidates(predicted, ontologies)
    for kid in known_ids:
        for pid in predicted_ids:
            evidence.extend(crosswalk.get((kid, pid), []))
    return deduplicate_evidence(evidence)


# ------------------------------ Input parsing ------------------------------

LOG_PATTERN = re.compile(
    r"rsID\s*=\s*(rs\d+).*?disease/phenotype\s*=\s*(.*?)\s*(?:\||$)", re.IGNORECASE
)


def load_ground_truth(path: str | Path, input_format: str = "auto") -> Dict[str, Set[str]]:
    path = Path(path)
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    result: Dict[str, Set[str]] = defaultdict(set)
    lines = text.splitlines()

    if input_format in ("auto", "log"):
        log_pattern = re.compile(
            r"ACCEPTED RESULT.*?rsID=(rs\d+).*?disease/phenotype=([^|]+)",
            re.IGNORECASE,
        )
        for line in lines:
            match = log_pattern.search(line)
            if match and match.group(2).strip():
                result[match.group(1).lower()].add(match.group(2).strip())

        if result or input_format == "log":
            if not result:
                raise ValueError(f"No ACCEPTED RESULT records parsed from {path}")
            return result

    # CSV/TSV path: infer delimiter, then resolve likely named columns.
    sample = "\n".join(lines[:10])
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
        delimiter = dialect.delimiter
    except csv.Error:
        delimiter = "\t" if "\t" in sample else ","
    reader = csv.DictReader(text.splitlines(), delimiter=delimiter)
    if not reader.fieldnames:
        raise ValueError(f"Could not identify a header row in {path}")
    normalized_headers = {normalize_term(h): h for h in reader.fieldnames if h}
    rsid_col = next((normalized_headers[k] for k in
                     ("rsid", "snp id", "variant id", "variant") if k in normalized_headers), None)
    disease_col = next((normalized_headers[k] for k in
                        ("disease phenotype", "disease", "phenotype", "trait", "reported trait")
                        if k in normalized_headers), None)
    if not rsid_col or not disease_col:
        raise ValueError(
            "CSV/TSV ground truth needs recognizable rsID and disease/phenotype columns. "
            f"Found headers: {reader.fieldnames}"
        )
    for row in reader:
        rsid = str(row.get(rsid_col, "") or "").strip().lower()
        disease = str(row.get(disease_col, "") or "").strip()
        match = re.search(r"rs\d+", rsid, re.IGNORECASE)
        if match and disease:
            result[match.group(0).lower()].add(disease)
    if not result:
        raise ValueError(f"No ground-truth records parsed from {path}")
    return result


def prediction_entries(data: Any) -> List[dict]:
    if isinstance(data, dict):
        if isinstance(data.get("results"), list):
            data = data["results"]
        elif isinstance(data.get("terms"), list):
            data = data["terms"]
        else:
            data = [data]
    return data if isinstance(data, list) else []


def load_predictions(enrichment_dir: str | Path):
    # Keep one prediction node per normalized term and rsID, but preserve every
    # library/source record. Do not choose the smallest adjusted p-value across
    # different enrichment libraries.
    combined: Dict[str, Dict[str, dict]] = defaultdict(dict)
    per_directory = []
    json_files = sorted(Path(enrichment_dir).rglob("disease_summary.json"))
    print(f"\nFound {len(json_files)} disease_summary.json files")
    for json_file in json_files:
        folder = json_file.parent.name
        match = re.search(r"(rs\d+)$", folder, re.IGNORECASE)
        if not match:
            print(f"WARNING: Cannot extract rsID from folder {folder}; skipping")
            continue
        rsid = match.group(1).lower()
        try:
            with json_file.open(encoding="utf-8") as handle:
                entries = prediction_entries(json.load(handle))
        except (OSError, json.JSONDecodeError) as exc:
            print(f"WARNING: Could not read {json_file}: {exc}")
            continue

        directory_terms: Dict[str, dict] = {}
        for entry in entries:
            if not isinstance(entry, dict) or not entry.get("term"):
                continue
            term = str(entry["term"]).strip()
            key = normalize_term(term)
            if not key:
                continue
            source = {
                "adjusted_p_value": safe_float(entry.get("adjusted_p_value")),
                "combined_score": safe_float(entry.get("combined_score"), 0.0),
                "library": str(entry.get("library", "") or ""),
                "direction": str(entry.get("direction", "") or ""),
                "folder": folder,
                "json_file": str(json_file),
            }
            for container in (directory_terms, combined[rsid]):
                if key not in container:
                    container[key] = {"disease": term, "normalized": key, "sources": []}
                container[key]["sources"].append(source)
        per_directory.append({"rsid": rsid, "folder": folder, "predictions": directory_terms})

    # Deduplicate identical source records while retaining multiple libraries.
    for terms in combined.values():
        for record in terms.values():
            seen, unique = set(), []
            for source in record["sources"]:
                signature = (source["library"], source["direction"], source["folder"],
                             source["adjusted_p_value"], source["combined_score"])
                if signature not in seen:
                    seen.add(signature)
                    unique.append(source)
            record["sources"] = unique
    return combined, per_directory


def significant_predictions(records: Dict[str, dict], threshold: float) -> Dict[str, dict]:
    result = {}
    for key, record in records.items():
        sources = [s for s in record["sources"]
                   if math.isfinite(s["adjusted_p_value"]) and s["adjusted_p_value"] < threshold]
        if sources:
            result[key] = {**record, "significant_sources": sources}
    return result


def source_summary(record: dict) -> dict:
    sources = record.get("significant_sources", record.get("sources", []))
    libraries = sorted({s["library"] for s in sources if s["library"]})
    p_by_library = {}
    for source in sources:
        lib = source["library"] or "unspecified"
        p = source["adjusted_p_value"]
        if math.isfinite(p):
            p_by_library.setdefault(lib, []).append(p)
    return {
        "libraries": ";".join(libraries),
        "adjusted_p_values_by_library": json.dumps(
            {k: min(v) for k, v in sorted(p_by_library.items())}, sort_keys=True
        ),
        "directions": ";".join(sorted({s["direction"] for s in sources if s["direction"]})),
        "source_folders": ";".join(sorted({s["folder"] for s in sources if s["folder"]})),
        "n_source_records": len(sources),
    }


# -------------------------- Evidence and matching --------------------------

def candidate_pairs(known: List[str], predicted: Dict[str, dict], ontologies: MultiOntologyMatcher,
                    curated: dict, crosswalk: dict) -> Dict[Tuple[int, str], List[dict]]:
    result = {}
    for i, known_term in enumerate(known):
        for pred_key, record in predicted.items():
            ev = all_pair_evidence(known_term, record["disease"], ontologies, curated, crosswalk)
            if ev:
                result[(i, pred_key)] = ev
    return result


def best_evidence(evidence: List[dict]) -> dict:
    # Strongest evidence first; then shortest path; stable lexical tie-break.
    return min(evidence, key=lambda e: (
        int(e.get("level", 99)),
        int(e.get("path_length") or 999999),
        str(e.get("ontology", "")),
        str(e.get("relation", "")),
        str(e.get("source", "")),
    ))


def min_cost_maximum_matching(known_count: int, predicted_keys: List[str],
                              edges: Dict[Tuple[int, str], dict], max_level: int) -> List[dict]:
    """Maximum-cardinality, minimum-evidence-cost bipartite matching.

    Successive shortest augmenting paths use Bellman-Ford because reverse
    residual edges have negative costs. No p-values are used as cross-library
    tie-breakers.
    """
    p_index = {key: i for i, key in enumerate(sorted(predicted_keys))}
    n_k, n_p = known_count, len(p_index)
    source = 0
    k0 = 1
    p0 = k0 + n_k
    sink = p0 + n_p
    n_nodes = sink + 1
    graph: List[List[list]] = [[] for _ in range(n_nodes)]

    def add_edge(u, v, cap, cost, payload=None):
        forward = [v, len(graph[v]), cap, cost, payload]
        backward = [u, len(graph[u]), 0, -cost, None]
        graph[u].append(forward)
        graph[v].append(backward)

    for i in range(n_k):
        add_edge(source, k0 + i, 1, 0)
    for j in range(n_p):
        add_edge(p0 + j, sink, 1, 0)

    for (ki, pk), evidence in edges.items():
        eligible = [e for e in evidence if int(e.get("level", 99)) <= max_level]
        if not eligible:
            continue
        selected = best_evidence(eligible)
        j = p_index[pk]
        level = int(selected["level"])
        path = selected.get("path_length")
        path_cost = min(int(path), 999) if path is not None else 0
        # Level dominates path length; stable ordering resolves remaining ties.
        cost = level * 1_000_000 + path_cost * 100 + j
        add_edge(k0 + ki, p0 + j, 1, cost, {"known_index": ki, "predicted_key": pk,
                                            "selected_evidence": selected})

    # Bellman-Ford shortest augmenting path until no source-sink path remains.
    while True:
        dist = [float("inf")] * n_nodes
        prev = [None] * n_nodes
        dist[source] = 0
        for _ in range(n_nodes - 1):
            changed = False
            for u in range(n_nodes):
                if dist[u] == float("inf"):
                    continue
                for ei, edge in enumerate(graph[u]):
                    v, _, cap, cost, _ = edge
                    if cap > 0 and dist[v] > dist[u] + cost:
                        dist[v] = dist[u] + cost
                        prev[v] = (u, ei)
                        changed = True
            if not changed:
                break
        if prev[sink] is None:
            break
        node = sink
        while node != source:
            u, ei = prev[node]
            edge = graph[u][ei]
            edge[2] -= 1
            graph[node][edge[1]][2] += 1
            node = u

    selected_matches = []
    for ki in range(n_k):
        node = k0 + ki
        for edge in graph[node]:
            v, reverse_index, cap, cost, payload = edge
            if p0 <= v < sink and cap == 0 and payload is not None:
                selected_matches.append(payload)
    selected_matches.sort(key=lambda x: (x["known_index"], x["predicted_key"]))
    return selected_matches


def evaluate_one_variant(rsid: str, known_set: Set[str], predicted_all: Dict[str, dict],
                         threshold: float, ontologies: MultiOntologyMatcher,
                         curated: dict, crosswalk: dict, candidate_max_distance: int,
                         candidate_limit: int):
    known = sorted(known_set, key=lambda x: (normalize_term(x), x))
    predicted = significant_predictions(predicted_all, threshold)
    edges = candidate_pairs(known, predicted, ontologies, curated, crosswalk)

    # Evidence audit: every pair with Level 1-3 evidence, whether selected or not.
    evidence_rows = []
    for (ki, pk), evs in edges.items():
        for ev in evs:
            evidence_rows.append({"rsid": rsid, "known_index": ki, "known_disease": known[ki],
                                  "predicted_key": pk, "predicted_disease": predicted[pk]["disease"],
                                  **ev})

    tier_results = {}
    all_match_rows, all_unmatched_known, all_unmatched_pred = [], [], []
    for tier, max_level in LEVELS.items():
        matches = min_cost_maximum_matching(len(known), list(predicted), edges, max_level)
        matched_k = set()
        matched_p = set()
        match_rows = []
        for item in matches:
            ki, pk, ev = item["known_index"], item["predicted_key"], item["selected_evidence"]
            matched_k.add(ki)
            matched_p.add(pk)
            record = predicted[pk]
            row = {
                "rsid": rsid, "evaluation_tier": tier,
                "known_index": ki, "known_disease": known[ki],
                "predicted_key": pk, "predicted_disease": record["disease"],
                "relationship_level": ev["level"], "relation": ev["relation"],
                "ontology": ev.get("ontology", ""), "evidence_source": ev.get("source", ""),
                "path_length": ev.get("path_length"),
                "known_id": ev.get("known_id", ""), "predicted_id": ev.get("predicted_id", ""),
                "evidence_description": ev.get("evidence", ""),
                **source_summary(record),
            }
            match_rows.append(row)
            all_match_rows.append(row)
        unmatched_k = [d for i, d in enumerate(known) if i not in matched_k]
        unmatched_p = [r["disease"] for k, r in predicted.items() if k not in matched_p]
        for d in unmatched_k:
            all_unmatched_known.append({"rsid": rsid, "evaluation_tier": tier, "known_disease": d})
        for d in unmatched_p:
            all_unmatched_pred.append({"rsid": rsid, "evaluation_tier": tier, "predicted_disease": d})
        tp, fp, fn = len(matches), len(predicted) - len(matches), len(known) - len(matches)
        precision = tp / (tp + fp) if tp + fp else 0.0
        recall = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        tier_results[tier] = {
            f"{tier}_tp": tp, f"{tier}_unmatched_predictions": fp,
            f"{tier}_unrecovered_reference": fn,
            f"{tier}_precision": precision, f"{tier}_recall": recall,
            f"{tier}_f1": f1, f"{tier}_jaccard": tp / (tp + fp + fn) if tp + fp + fn else 0.0,
            f"{tier}_recovered_any": int(tp > 0),
        }

    # Level-4 candidate generation only for pairs not accepted at Level 1-3.
    accepted_pairs = set(edges)
    candidate_rows = []
    for ki, known_term in enumerate(known):
        candidates_for_known = []
        for pk, record in predicted.items():
            if (ki, pk) in accepted_pairs:
                continue
            candidate_evidence = ontologies.candidates(known_term, record["disease"], candidate_max_distance)
            if not candidate_evidence:
                # Conservative lexical candidate: review queue only, never a TP.
                ratio = SequenceMatcher(None, normalize_term(known_term), normalize_term(record["disease"])).ratio()
                if ratio >= 0.88:
                    candidate_evidence = [{"relation": "candidate_lexical_similarity", "ontology": "none",
                                           "evidence": "High normalized-string similarity; manual review required.",
                                           "similarity": round(ratio, 4)}]
            for ev in candidate_evidence:
                candidates_for_known.append({
                    "rsid": rsid, "known_index": ki, "known_disease": known_term,
                    "predicted_key": pk, "predicted_disease": record["disease"],
                    **ev, **source_summary(record),
                })
        # Bound candidate output per known term; deterministic evidence order.
        candidates_for_known.sort(key=lambda r: (r.get("total_path_length", 999999),
                                                  r.get("relation", ""), r.get("predicted_disease", "")))
        candidate_rows.extend(candidates_for_known[:candidate_limit])

    candidate_known = {row["known_index"] for row in candidate_rows}
    summary = {
        "rsid": rsid, "has_predictions": bool(predicted_all),
        "n_known": len(known), "n_predicted_all": len(predicted_all),
        "n_predicted_significant": len(predicted),
        "n_unrecovered_reference_with_review_candidate": len(candidate_known - matched_k),
        "n_prediction_source_records": sum(len(r.get("sources", [])) for r in predicted_all.values()),
        **{k: v for tier in tier_results.values() for k, v in tier.items()},
    }
    return summary, all_match_rows, evidence_rows, all_unmatched_known, all_unmatched_pred, candidate_rows


def calculate_basic(tp: int, fp: int, fn: int) -> dict:
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    return {"tp": tp, "unmatched_predictions": fp, "unrecovered_reference": fn,
            "apparent_precision": p, "recall": r,
            "f1": 2 * p * r / (p + r) if p + r else 0.0,
            "jaccard": tp / (tp + fp + fn) if tp + fp + fn else 0.0}


def aggregate_metrics(variant_df: pd.DataFrame, ground_truth: dict, predictions: dict, threshold: float) -> dict:
    out = {
        "n_ground_truth_rsids": len(ground_truth),
        "n_rsids_with_prediction_files": len(set(predictions) & set(ground_truth)),
        "prediction_coverage": len(set(predictions) & set(ground_truth)) / len(ground_truth) if ground_truth else 0.0,
        "n_ground_truth_associations": sum(len(v) for v in ground_truth.values()),
        "n_unrecovered_reference_with_review_candidate": int(
            variant_df["n_unrecovered_reference_with_review_candidate"].sum()
        ),
        "threshold": threshold,
    }
    for tier in LEVELS:
        tp = int(variant_df[f"{tier}_tp"].sum())
        fp = int(variant_df[f"{tier}_unmatched_predictions"].sum())
        fn = int(variant_df[f"{tier}_unrecovered_reference"].sum())
        vals = calculate_basic(tp, fp, fn)
        for key, value in vals.items():
            out[f"micro_{tier}_{key}"] = value
        out[f"macro_all_rsids_{tier}_recall"] = variant_df[f"{tier}_recall"].mean() if len(variant_df) else 0.0
        evaluated = variant_df[variant_df["has_predictions"]]
        out[f"macro_evaluated_rsids_{tier}_recall"] = evaluated[f"{tier}_recall"].mean() if len(evaluated) else 0.0
        out[f"rsid_recovery_all_{tier}"] = variant_df[f"{tier}_recovered_any"].mean() if len(variant_df) else 0.0
        out[f"rsid_recovery_evaluated_{tier}"] = evaluated[f"{tier}_recovered_any"].mean() if len(evaluated) else 0.0
    return out


def library_specific_metrics(ground_truth: dict, predictions: dict, threshold: float,
                             ontologies: MultiOntologyMatcher, curated: dict, crosswalk: dict) -> pd.DataFrame:
    """Evaluate each enrichment library separately; never compare its p-values to another library."""
    rows = []
    libraries = sorted({s["library"] or "unspecified" for terms in predictions.values()
                        for rec in terms.values() for s in rec["sources"]})
    for library in libraries:
        tier_counts = {tier: [0, 0, 0] for tier in LEVELS}  # TP, unmatched predictions, unrecovered ref
        n_rsids = 0
        for rsid, known_set in ground_truth.items():
            library_terms = {}
            for key, rec in predictions.get(rsid, {}).items():
                src = [s for s in rec["sources"] if (s["library"] or "unspecified") == library
                       and math.isfinite(s["adjusted_p_value"]) and s["adjusted_p_value"] < threshold]
                if src:
                    library_terms[key] = {**rec, "sources": src, "significant_sources": src}
            if not library_terms:
                continue
            n_rsids += 1
            known = sorted(known_set, key=lambda x: normalize_term(x))
            edges = candidate_pairs(known, library_terms, ontologies, curated, crosswalk)
            for tier, max_level in LEVELS.items():
                matches = min_cost_maximum_matching(len(known), list(library_terms), edges, max_level)
                tp = len(matches)
                tier_counts[tier][0] += tp
                tier_counts[tier][1] += len(library_terms) - tp
                tier_counts[tier][2] += len(known) - tp
        row = {"library": library, "rsids_with_significant_predictions": n_rsids}
        for tier, (tp, fp, fn) in tier_counts.items():
            vals = calculate_basic(tp, fp, fn)
            for metric, value in vals.items():
                row[f"{tier}_{metric}"] = value
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description="Evidence-graded ontology evaluation of disease/phenotype predictions.")
    parser.add_argument("--accepted", default="accepted.txt", help="Ground-truth log or CSV/TSV")
    parser.add_argument("--ground-truth-format", choices=["auto", "log", "csv"], default="auto")
    parser.add_argument("--enrichment", default="Output_SPI1Baldors/enrichment")
    parser.add_argument("--mondo", default="ontologies/mondo.obo")
    parser.add_argument("--efo", default="ontologies/efo.owl")
    parser.add_argument("--hpo", default="ontologies/hp.obo")
    parser.add_argument("--cl", default="ontologies/cl.owl")
    parser.add_argument("--related", default="related_diseases.tsv", help="Optional reviewed curated relationship TSV")
    parser.add_argument("--crosswalk", default=None, help="Optional cross-ontology mapping TSV")
    parser.add_argument("--output", default="disease_evaluation_v2")
    parser.add_argument("--threshold", type=float, default=0.05)
    parser.add_argument("--candidate-max-distance", type=int, default=4)
    parser.add_argument("--candidate-limit", type=int, default=20)
    args = parser.parse_args()

    if not (0 < args.threshold <= 1):
        parser.error("--threshold must be > 0 and <= 1")
    if args.candidate_max_distance < 1 or args.candidate_limit < 1:
        parser.error("Candidate distance and limit must be positive")

    outdir = Path(args.output)
    outdir.mkdir(parents=True, exist_ok=True)

    print("\nLoading ground truth...")
    ground_truth = load_ground_truth(args.accepted, args.ground_truth_format)
    print(f"Found {len(ground_truth):,} unique rsIDs and "
          f"{sum(len(v) for v in ground_truth.values()):,} unique rsID-phenotype associations")

    ontologies = MultiOntologyMatcher({"MONDO": args.mondo, "EFO": args.efo, "HPO": args.hpo, "CL": args.cl})
    curated = load_curated_relationships(args.related)
    crosswalk = load_crosswalk(args.crosswalk)

    predictions, directories = load_predictions(args.enrichment)
    print(f"Predictions found for {len(predictions):,} rsIDs")
    predicted_ground_truth_rsids = set(predictions) & set(ground_truth)
    print(f"Prediction coverage: {len(predicted_ground_truth_rsids):,}/{len(ground_truth):,} ground-truth rsIDs")

    variant_rows, match_rows, evidence_rows = [], [], []
    unmatched_known_rows, unmatched_predicted_rows, candidate_rows = [], [], []

    # Include every ground-truth rsID. Variants without predictions contribute
    # unrecovered reference associations and remain visible in coverage/macro summaries.
    for rsid in sorted(ground_truth):
        result = evaluate_one_variant(
            rsid, ground_truth[rsid], predictions.get(rsid, {}), args.threshold,
            ontologies, curated, crosswalk, args.candidate_max_distance, args.candidate_limit
        )
        summary, matches, evidence, un_k, un_p, candidates = result
        variant_rows.append(summary)
        match_rows.extend(matches)
        evidence_rows.extend(evidence)
        unmatched_known_rows.extend(un_k)
        unmatched_predicted_rows.extend(un_p)
        candidate_rows.extend(candidates)

    variant_df = pd.DataFrame(variant_rows)
    overall = aggregate_metrics(variant_df, ground_truth, predictions, args.threshold)
    overall_df = pd.DataFrame([overall])

    # Per-folder evaluation is retained for diagnosis, but does not replace
    # variant-level aggregation and does not pool p-values across libraries.
    directory_rows = []
    for item in directories:
        rsid = item["rsid"]
        if rsid not in ground_truth:
            continue
        summary, matches, _, _, _, _ = evaluate_one_variant(
            rsid, ground_truth[rsid], item["predictions"], args.threshold,
            ontologies, curated, crosswalk, args.candidate_max_distance, args.candidate_limit
        )
        directory_rows.append({"rsid": rsid, "folder": item["folder"], **summary})

    library_df = library_specific_metrics(ground_truth, predictions, args.threshold,
                                          ontologies, curated, crosswalk)

    # Ontology metadata/checksums support exact reproduction.
    ontology_rows = []
    for name, matcher in ontologies.matchers.items():
        ontology_rows.append({"ontology": name, "path": str(matcher.path.resolve()),
                              "sha256": sha256_file(matcher.path), "n_active_terms": len(matcher.terms),
                              "n_labels": len(matcher.labels),
                              "n_synonym_strings": len(matcher.synonyms)})

    outputs = {
        "variant_metrics.tsv": variant_df,
        "overall_metrics.tsv": overall_df,
        "directory_metrics.tsv": pd.DataFrame(directory_rows),
        "disease_matches.tsv": pd.DataFrame(match_rows),
        "match_evidence.tsv": pd.DataFrame(evidence_rows),
        "unmatched_known.tsv": pd.DataFrame(unmatched_known_rows),
        "unmatched_predicted.tsv": pd.DataFrame(unmatched_predicted_rows),
        "relationship_candidates.tsv": pd.DataFrame(candidate_rows),
        "library_metrics.tsv": library_df,
        "ontology_summary.tsv": pd.DataFrame(ontology_rows),
    }
    for filename, frame in outputs.items():
        frame.to_csv(outdir / filename, sep="\t", index=False)

    manifest = {
        "script_version": SCRIPT_VERSION,
        "python_version": sys.version,
        "pandas_version": pd.__version__,
        "pronto_version": getattr(pronto, "__version__", "unknown"),
        "accepted_file": str(Path(args.accepted).resolve()),
        "accepted_file_sha256": sha256_file(Path(args.accepted)),
        "enrichment_directory": str(Path(args.enrichment).resolve()),
        "threshold_adjusted_p_value_strictly_less_than": args.threshold,
        "matching_tiers": LEVELS,
        "candidate_only_max_shared_ancestor_path_sum": args.candidate_max_distance,
        "candidate_only_max_rows_per_known_term_per_rsid": args.candidate_limit,
        "ontology_files": {name: {"path": str(m.path.resolve()), "sha256": sha256_file(m.path)}
                            for name, m in ontologies.matchers.items()},
        "curated_relationship_file": str(Path(args.related).resolve()) if args.related else None,
        "crosswalk_file": str(Path(args.crosswalk).resolve()) if args.crosswalk else None,
        "notes": [
            "Unmatched predictions are not necessarily biological false positives; apparent precision is relative to the supplied reference set.",
            "Adjusted p-values are thresholded within their source records; p-values are not compared across enrichment libraries.",
            "Level 4 candidates do not contribute to any TP/FP/FN metric.",
            "Variant-level terms are deduplicated by normalized label while retaining all contributing source records.",
        ],
    }
    (outdir / "evaluation_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    print("\n" + "=" * 72)
    print("EVIDENCE-GRADED DISEASE/PHENOTYPE EVALUATION")
    print("=" * 72)
    print(f"Ground-truth rsIDs: {len(ground_truth):,}")
    print(f"rsIDs with predictions: {len(predicted_ground_truth_rsids):,}")
    print(f"Coverage: {overall['prediction_coverage']:.3%}")
    print(
        "Unrecovered reference associations with a review candidate: "
        f"{overall['n_unrecovered_reference_with_review_candidate']:,}"
    )
    for tier in LEVELS:
        print(f"\n{tier.upper()}")
        print(f"  TP: {overall[f'micro_{tier}_tp']}")
        print(f"  Unmatched predictions: {overall[f'micro_{tier}_unmatched_predictions']}")
        print(f"  Unrecovered reference associations: {overall[f'micro_{tier}_unrecovered_reference']}")
        print(f"  Apparent precision: {overall[f'micro_{tier}_apparent_precision']:.4f}")
        print(f"  Recall: {overall[f'micro_{tier}_recall']:.4f}")
        print(f"  F1: {overall[f'micro_{tier}_f1']:.4f}")
    print(f"\nOutputs written to: {outdir.resolve()}")
    for name in outputs:
        print(f"  {name}")
    print("  evaluation_manifest.json")


if __name__ == "__main__":
    main()
