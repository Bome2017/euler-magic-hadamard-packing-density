"""Rebuild the flat TeX source archive and the self-contained reproducibility supplement."""
import argparse
import gzip
import hashlib
import io
from pathlib import Path
import tarfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent.parent
STEM = "hadamard-euler-packing-density"
BUNDLE_README = """# Universal Packing Bounds and Rational Density for Hadamard–Euler Matrices

Sanjit Singh Mehat · Independent Researcher · Public archival release v1.0.0 · 12 December 2026

[Manuscript PDF](artifacts/hadamard-euler-packing-density.pdf) · [Complete LaTeX source](manuscript/main.tex) · [Reproduction instructions](supplement/README.md) · [Independent review](supplement/review/REVIEW.md) · [Provenance](PROVENANCE.md) · [Contributions](AI_USE.md) · [Licenses](LICENSE.md)

From this directory, check the file manifest with `shasum -a 256 -c SHA256SUMS`, then run `python3 -B supplement/replay.py all` using Python 3.10 or later with assertions enabled. The supplement includes the full original and refined block streams, both arithmetic and geometry checkers, the generalized-double block, the order-20 tangent and the independent review controls.
"""

def source_archive(target, tex):
    with target.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w", format=tarfile.USTAR_FORMAT) as archive:
            for p in tex:
                data = p.read_bytes()
                info = tarfile.TarInfo(p.name)
                info.size = len(data)
                info.mode = 0o644
                archive.addfile(info, io.BytesIO(data))

def supplement_archive(target, tex):
    supplement = ROOT / "supplement"
    manifest = supplement / "INPUTS.sha256"
    paths = list(tex)
    paths.extend(ROOT / name for name in (
        "CITATION.cff", "AI_USE.md", "PROVENANCE.md", "LICENSE.md", "THIRD_PARTY_NOTICES.md",
        f"artifacts/{STEM}.pdf"))
    paths.extend((ROOT / "LICENSES").glob("*.txt"))
    paths.extend(supplement / name for name in ("README.md", "REPLAY.txt", "package.py", "replay.py"))
    paths.append(manifest)
    for line in manifest.read_text().splitlines():
        checksum, name = line.split("  ", 1)
        path = supplement / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Evidence hash mismatch: {name}")
        paths.append(path)
    data = {p.relative_to(ROOT).as_posix(): p.read_bytes() for p in paths}
    if "supplement/review/REVIEW.md" not in data:
        data["supplement/review/REVIEW.md"] = (supplement / "review/REVIEW.md").read_bytes()
    data["README.md"] = BUNDLE_README.encode()
    data["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data[k]).hexdigest()}  {k}\n" for k in sorted(data)).encode()
    with ZipFile(target, "w") as archive:
        for name, value in sorted(data.items()):
            info = ZipInfo(name, (2026, 12, 12, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, value, compress_type=ZIP_DEFLATED, compresslevel=9)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path)
    output = parser.parse_args().outdir
    output.mkdir(parents=True, exist_ok=True)
    tex = sorted((ROOT / "manuscript").glob("*.tex"))
    source_archive(output / f"{STEM}-source.tar.gz", tex)
    supplement_archive(output / f"{STEM}-supplement-v1.0.0.zip", tex)
