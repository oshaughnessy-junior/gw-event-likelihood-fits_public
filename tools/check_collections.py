#!/usr/bin/env python3
"""Read-only checks of exact collection artifacts and all-pair evidence."""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from collection_registry import Collection, discover
from native_9d_extension import Native9DExtension, SCHEMA as NATIVE_9D_SCHEMA
from o4b_recovery import _inside

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--root", type=Path, default=ROOT)
parser.add_argument("--collection", action="append")
args = parser.parse_args()
ids = args.collection or discover(args.root)
results, errors = [], []
for identity in ids:
    try:
        manifest = _inside(args.root / 'collections', identity) / 'manifest.json'
        if json.loads(manifest.read_text())['schema'] == NATIVE_9D_SCHEMA:
            archive = Native9DExtension(args.root, collection='collections/' + identity)
            for event in archive.events:
                archive.artifact(event)
            results.append(dict(collection_id=identity, analyses=len(archive.events),
                                events=len(archive.events), schema=NATIVE_9D_SCHEMA))
        else:
            results.append(Collection(args.root, identity).verify())
    except Exception as exc:
        errors.append({"collection_id": identity, "error": str(exc)})
print(json.dumps({"collections": results, "errors": errors}, indent=2))
raise SystemExit(bool(errors))
