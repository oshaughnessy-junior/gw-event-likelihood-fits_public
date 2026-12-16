#!/usr/bin/env python3
"""Rebuild the native distance-prior grids from their released analytic prior definitions."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from native_9d_extension import Native9DExtension
from native_9d_runtime.distance_grids import distance_grid
from o4b_recovery import _inside


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    archive = Native9DExtension(ROOT)
    for event in archive.events:
        candidate = archive.artifact(event)
        expected = candidate['distance_grid']
        path = _inside(args.out, expected['path'])
        raw = (json.dumps(distance_grid(candidate['fit']), indent=2, allow_nan=False)+'\n').encode()
        if hashlib.sha256(raw).hexdigest() != expected['sha256']:
            raise ValueError(f'Distance grid differs for {event}; use the exact companion grid archive')
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        archive.restore_model(event, args.out, allow_exploratory=True)
    print(f'{len(archive.events)} exact distance-prior grids rebuilt')


if __name__ == '__main__':
    main()
