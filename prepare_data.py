"""Stage the paper inputs from an authorized supplement, never its Python code."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
MANIFEST = json.loads((ROOT / "docs/manifest.json").read_text(encoding="utf-8"))


def stage(source, with_results=False):
    expected = dict(MANIFEST["inputs"])
    if with_results:
        expected.update(MANIFEST["results"])
    files = {}
    if source.is_dir():
        base = source if (source / "input").is_dir() else source / "Reproduction"
        for name in expected:
            files[name] = (base / name).read_bytes()
    else:
        with ZipFile(source) as archive:
            prefix = "" if "input/profiles.csv" in archive.namelist() else "Reproduction/"
            for name in expected:
                files[name] = archive.read(prefix + name)

    # Validate the complete selection before creating any file.
    for name, digest in expected.items():
        if hashlib.sha256(files[name]).hexdigest() != digest:
            raise ValueError(f"Unexpected contents in {name}. Use the unmodified supplement.")
        dest = ROOT / name
        if dest.exists() and dest.read_bytes() != files[name]:
            raise ValueError(f"Local changes in {name}. Use a fresh checkout or move your results.")
    for name, contents in files.items():
        dest = ROOT / name
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            with dest.open("xb") as target:
                target.write(contents)
    print(f"Verified {len(files)} files. Data and results are ignored by Git.")


if __name__ == "__main__":
    import zipfile
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Reproduction directory or Reproduction.zip")
    parser.add_argument("--with-results", action="store_true", help="Also copy 66 archived result files.")
    args = parser.parse_args()
    try:
        stage(args.source, args.with_results)
    except (OSError, KeyError, ValueError, zipfile.BadZipFile) as exc:
        parser.error(str(exc))
