"""Rebuild the supplied data layout in a fresh repository checkout using Python 3."""
import csv
import gzip
import hashlib
import io
import lzma
from pathlib import Path
import zipfile

root = Path(__file__).resolve().parent
archive = root / "research_archive"
derived = root / "derived"

def checked(data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("SHA-256 mismatch for " + digest)
    return data

def put(name, data):
    path = (root / name).resolve()
    if root not in path.parents:
        raise ValueError(name)
    if path.exists():
        if path.read_bytes() != data:
            raise FileExistsError("Different file already present at " + str(name))
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)

def read_data(path):
    if path.suffix == ".gz":
        raw = path.read_bytes() if path.exists() else b"".join(
            part.read_bytes() for part in sorted(path.parent.glob(path.name + ".part*")))
        return gzip.decompress(raw)
    if path.suffix == ".xz":
        return lzma.decompress(path.read_bytes())
    return path.read_bytes()

def unpack(path, folder=""):
    with zipfile.ZipFile(path) as z:
        for item in z.namelist():
            if not item.endswith("/"):
                put(Path(folder) / item, z.read(item))

def main():
    with (root / "inputs_public/inventory.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    restored = 0
    for row in rows:
        source = row["location_or_disposition"]
        if not source.startswith(("inputs_public/", "research_archive/")):
            continue
        name = row["original_name"]
        data = checked(read_data(root / source), row["sha256"])
        folder = "chat_files/source" if name in ("expression_normalized.tsv","immune gene list.txt") else "raw"
        put(Path(folder) / name, data)
        restored += 1
    print("Source files verified", restored)
    digest, name = (derived / "mixture.sha256").read_text().split()
    put("admet_cibersortx/" + name, checked(read_data(derived / (name + ".gz")), digest))
    for path in sorted(derived.glob("*.zip")):
        unpack(path)
    unpack(archive / "historical_supplement.zip", "original/supp")
    unpack(archive / "historical_figures.zip", "original/supp")
    unpack(archive / "historical_extension.zip", "extension")
    for filename in ("additional_tables.zip", "differential_expression.zip", "sensitivity.zip"):
        unpack(archive / filename, "correction")
    put("extension/inputs/meta_DE.tsv", (root / "original/supp/Supplementary_Tables/S3_meta_DE.tsv").read_bytes())
    payload = io.BytesIO()
    with zipfile.ZipFile(payload, "w", compression=zipfile.ZIP_DEFLATED) as out:
        for name in ("docking_runs.zip", "docking_extras.zip"):
            with zipfile.ZipFile(archive / name) as z:
                for item in z.namelist():
                    out.writestr(zipfile.ZipInfo("3 Dockings July/" + item), z.read(item), compress_type=zipfile.ZIP_DEFLATED)
    put("raw/3 Dockings July.zip", payload.getvalue())
    unpack(archive / "docking_report_tables.zip", "raw/docking_report")
    print("Restored coded inputs, tables, figures and docking files")

if __name__ == "__main__":
    main()
