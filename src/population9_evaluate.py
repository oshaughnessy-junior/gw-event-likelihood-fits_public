"""Evaluate the public 267-event catalog with its verified distance companion."""
import argparse
import hashlib
from importlib import import_module
import json
from multiprocessing import get_context
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

import numpy as np

from collection_registry import Collection
from geometric4_archive import reconcile_distance_endpoints
from o4b_recovery import CORRECTED_COLLECTION, O4bRecoveryArchive, _inside, restore_external_distance_grid

SCHEMA = "population9-evaluation-v1"
INDEX_SHA256 = "d88c2f53cc207eff0361df902900223638d45def8cff89a064026fe0c34a89a2"
VALIDATION_SHA256 = "347e6944d2809f5a9adf6e40d5f52c3613844c425ccf59d630c288f85e30aa07"
OLD_COLLECTION = CORRECTED_COLLECTION.removeprefix("collections/")
MODEL_POLICY = dict(allow_candidate=True, acknowledge_source_issues=True)
SCOPED_POLICY = dict(allow_scoped=True, acknowledge_source_issues=True)


def checked_bytes(path, expected):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"Checksum mismatch: {path}")
    return raw


def worker(task):
    root, bundle, event, row, mode, values = task
    collection_id = row["collection"]
    legacy = collection_id == OLD_COLLECTION
    if legacy:
        archive = O4bRecoveryArchive(root, collection=CORRECTED_COLLECTION)
        artifact = archive.artifact(event, **MODEL_POLICY)
        directory = _inside(bundle / "legacy", row["legacy_family"])
        manifest = checked_bytes(directory / "modules.json", row["legacy_manifest_sha256"])
        modules = json.loads(manifest)["modules"]
        for name, record in modules.items():
            if not name.startswith("__"):
                if not name.isidentifier() or record["is_package"]:
                    raise ValueError(f"Invalid evaluator module: {name}")
                checked_bytes(directory / f"{name}.py", record["sha256"])
    else:
        collection = Collection(root, collection_id)
        artifact = collection.artifact(event)
        directory = collection.directory / "producer"
        for name, expected in collection.manifest["runtime"]["modules"].items():
            checked_bytes(_inside(directory, f"{name}.py"), expected)
    if artifact["event"] != event or artifact["upstream_fit_sha256"] != row["fit_sha256"]:
        raise ValueError(f"Companion and catalog refer to different fits: {event}")

    # Each worker evaluates one event, so historical absolute imports stay isolated.
    sys.path.insert(0, str(directory))
    asset = artifact["external_distance_grid"]
    source = _inside(bundle / "grids", asset["sha256"] + ".json")
    with TemporaryDirectory() as temp:
        grid_directory = Path(temp)
        shutil.copyfile(source, _inside(grid_directory, asset["filename"]))
        if legacy:
            model = restore_external_distance_grid(artifact, grid_directory)
            runtime = import_module("geometric_density_v4")
            model = reconcile_distance_endpoints(model, runtime.native.z_to_dl)
            evaluate = runtime.WrappedDensity(model).loglikelihood
        else:
            model = collection.fit(event, grid_directory=grid_directory, **SCOPED_POLICY)
            family = collection.manifest["runtime"].get("producer_family", "geometric-v4")
            runtime = import_module("geometric_density_v4" if family == "geometric-v4" else "geometric_density")

            def evaluate(points):
                return collection.log_likelihood(event, points, grid_directory=grid_directory, **SCOPED_POLICY)

        if mode == "generate":
            # Configure any producer-specific chart before drawing from its fitted proposal.
            evaluate(np.empty((0, 9)))
            draws = runtime.draw_unconditioned(model, 256, 593)
            supported = draws[runtime.support(draws, model)][:3]
            if len(supported) != 3:
                raise ValueError(f"Too few supported synthetic queries: {event}")
            outside = supported[0].copy()
            outside[-1] = 0.0
            endpoints = []
            lo, hi = model["z_min"], model["z_max"]
            for redshift in (np.nextafter(lo, hi), np.nextafter(hi, lo),
                             np.nextafter(lo, -np.inf), np.nextafter(hi, np.inf)):
                point = supported[0].copy()
                point[0] *= (1 + point[-1]) / (1 + redshift)
                point[-1] = redshift
                endpoints.append(point)
            points = np.vstack((supported, outside, endpoints))
        else:
            points = np.asarray(values, dtype=float)
            if points.ndim != 2 or points.shape[1] != 9 or not np.isfinite(points).all():
                raise ValueError(f"Expected finite nine-coordinate query rows: {event}")
        result = evaluate(points)
    if np.isnan(result).any() or np.isposinf(result).any():
        raise ValueError(f"Unexpected nonfinite log likelihood: {event}")
    encoded = [None if np.isneginf(value) else float(value) for value in result]
    if mode == "generate":
        if (None in encoded[:3] or encoded[3] is not None or None in encoded[4:6]
                or any(value is not None for value in encoded[6:])):
            raise ValueError(f"Unexpected support for synthetic queries: {event}")
        return event, {"points": points.tolist(), "log_likelihood": encoded}
    return event, encoded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("evaluate", "check", "generate"))
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--queries", type=Path, help="JSON mapping event IDs to physical query rows")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--acknowledge-native-scope", action="store_true")
    args = parser.parse_args()
    if not args.acknowledge_native_scope:
        parser.error("Pass --acknowledge-native-scope to accept the native prior and source limitations")
    if (args.mode == "evaluate") != (args.queries is not None) or args.jobs < 1:
        parser.error("Use --queries with evaluate; --jobs must be positive")
    root, bundle = args.root.resolve(), args.bundle.resolve()
    index = json.loads(checked_bytes(bundle / "index.json", INDEX_SHA256))
    if index["schema"] != SCHEMA:
        raise ValueError("Unknown population evaluation companion")
    events = index["events"]
    expected = {}
    if args.mode == "evaluate":
        queries = json.loads(args.queries.read_bytes())
    elif args.mode == "check":
        expected = json.loads(checked_bytes(bundle / "validation.json", VALIDATION_SHA256))
        if set(expected) != set(events):
            raise ValueError("Validation queries do not cover the companion roster")
        queries = {event: reference["points"] for event, reference in expected.items()}
    else:
        queries = dict.fromkeys(events)
    tasks = [(root, bundle, event, events[event], args.mode, points) for event, points in queries.items()]
    with get_context("spawn").Pool(args.jobs, maxtasksperchild=1) as pool:
        results = dict(pool.imap_unordered(worker, tasks, chunksize=1))
    if args.mode == "check":
        for event, values in results.items():
            baseline = expected[event]["log_likelihood"]
            if len(values) != len(baseline) or any(
                (old is None) != (new is None)
                or (old is not None and not np.isclose(old, new, rtol=0, atol=1e-7))
                for old, new in zip(baseline, values)
            ):
                raise ValueError(f"Archived likelihood query disagrees: {event}")
        print(f"Verified {sum(map(len, results.values()))} likelihood evaluations for {len(results)} events")
    else:
        print(json.dumps(results, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
