"""Optional, content-addressed JSON cache for bundled reference lineages."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from .preflight import LINEAGE


def _fingerprint(paths):
    digest = hashlib.sha256(b"vectreeid-lineages-v1")
    for path in paths:
        digest.update(path.name.encode())
        with path.open("rb") as stream:
            digest.update(hashlib.file_digest(stream, "sha256").digest())
    return digest.hexdigest()


def _checksum(key, records):
    payload = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(key.encode() + payload).hexdigest()


def _load_cache(path, key):
    try:
        with path.open(encoding="utf-8") as stream:
            data = json.load(stream)
        records = data["lineages"]
        if isinstance(records, dict) and data["sha256"] == _checksum(key, records):
            # JSON arrays must become hashable tuples before lineage intersection.
            return {k: [tuple(row) for row in lineage] for k, lineage in records.items()}
    except (FileNotFoundError, ValueError, KeyError, TypeError):
        pass
    return None


def _publish(path, key, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as folder:
        tmp = Path(folder) / path.name
        data = {"sha256": _checksum(key, records), "lineages": records}
        tmp.write_text(json.dumps(data, separators=(",", ":")), encoding="utf-8")
        tmp.replace(path)


def bundled_lineages(references: Path, cache: Path | None):
    """Load the original dictionary or cache full lineages for both bundled markers."""
    from .stages import LineageReader, taxid

    archive = references / "taxonomy.zip"
    if cache is not None:
        sources = [references / f"{marker}.reference.{ext}"
                   for marker in ("COX1", "ITS2") for ext in ("msa", "fasta")]
        sources = [path for path in sources if path.is_file()]
        key = _fingerprint([archive, *sources])
        path = cache / f"lineages-{key}.json"
        hit = _load_cache(path, key)
        if hit is not None:
            return hit

    with ZipFile(archive) as bundle, bundle.open(LINEAGE) as stream:
        taxonomy = LineageReader(stream).load()
    if not isinstance(taxonomy, dict):
        raise ValueError("Expected a taxonomy dictionary")
    if cache is None:
        return taxonomy

    ids = set()
    for source in sources:
        with source.open(encoding="utf-8-sig") as stream:
            ids.update(taxid(line[1:].strip()) for line in stream if line.startswith(">"))
    # Unknown IDs must stay absent so callers still report missing dictionary entries.
    subset = {k: taxonomy[k] for k in ids if k in taxonomy}
    _publish(path, key, subset)
    return subset
