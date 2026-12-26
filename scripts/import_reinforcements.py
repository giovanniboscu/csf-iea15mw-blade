"""Extract the original WindIO blade reinforcement data without interpolation."""
from pathlib import Path
import argparse
import hashlib

import yaml


ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SOURCE = ROOT / "source" / "IEA-15-240-RWT.yaml"
DEFAULT_OUTPUT = ROOT / "reinforcements.yaml"


def names(items, category):
    result = [item["name"] for item in items]
    if len(result) != len(set(result)):
        raise ValueError(f"Duplicate names in {category}")
    return set(result)


def extract_reinforcements(source):
    """Return original webs, layers, anchors and materials, with their values intact."""
    blade = source["components"]["blade"]
    structure = blade["structure"]

    # Keep every original entry, its ordering, nested references and numeric
    # values; do not evaluate grids, convert units or infer missing geometry.
    data = {
        "windIO_version": source["windIO_version"],
        "name": source["name"],
        "components": {
            "blade": {
                "structure": {
                    key: structure[key] for key in ("webs", "layers", "anchors")
                }
            }
        },
        "materials": source["materials"],
    }

    webs = names(structure["webs"], "webs")
    names(structure["anchors"], "anchors")
    names(structure["layers"], "layers")
    materials = names(source["materials"], "materials")

    for layer in structure["layers"]:
        if layer["material"] not in materials:
            raise ValueError(f"Unknown material in {layer['name']}")
        if "web" in layer and layer["web"] not in webs:
            raise ValueError(f"Unknown web in {layer['name']}")

    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    raw = args.source.read_bytes()
    source = yaml.safe_load(raw)
    data = extract_reinforcements(source)
    exported = yaml.safe_dump(data, sort_keys=False, allow_unicode=True)

    # Verify a lossless YAML round trip at the parsed-data level before writing.
    if yaml.safe_load(exported) != data:
        raise RuntimeError("Export would alter the original data")

    if args.source.resolve() == args.output.resolve():
        raise ValueError("The original WindIO file must not be overwritten")
    if args.output.exists() and args.output.read_text(encoding="utf-8") != exported:
        raise FileExistsError(f"Output already exists and differs: {args.output}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(exported, encoding="utf-8")

    original = source["components"]["blade"]["structure"]
    result = yaml.safe_load(args.output.read_text(encoding="utf-8"))
    extracted = result["components"]["blade"]["structure"]
    for key in ("webs", "layers", "anchors"):
        if extracted[key] != original[key]:
            raise RuntimeError(f"Extracted {key} differ from source")
    if result["materials"] != source["materials"]:
        raise RuntimeError("Extracted materials differ from source")

    print(f"Source SHA256: {hashlib.sha256(raw).hexdigest()}")
    print(f"Webs: {len(extracted['webs'])}")
    print(f"Layers: {len(extracted['layers'])}")
    print(f"Anchors: {len(extracted['anchors'])}")
    print(f"Material definitions: {len(result['materials'])}")
    print("All extracted data match the source (parsed YAML equality).")
    print(f"Output: {args.output}")
    print("No interpolation, geometry generation or structural analysis performed.")


if __name__ == "__main__":
    main()
