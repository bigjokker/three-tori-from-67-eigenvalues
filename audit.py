"""Check the file list and SHA-256 payloads without trusting the other programs."""
from hashlib import sha256
from pathlib import Path
import re

here = Path(__file__).resolve().parent


def verify():
    seen = set()
    for line in (here/"SHA256SUMS").read_text("ascii").splitlines():
        h, name = line.split("  ", 1)
        if not re.fullmatch(r"[0-9a-f]{64}", h) or name in seen:
            raise ValueError("Malformed digest or repeated entry")
        if not re.fullmatch(r"(?:LICENSES/|data/register_deltas/)?[A-Za-z0-9.][A-Za-z0-9._-]*", name):
            raise ValueError("Malformed package path")
        obj = here/name
        if not obj.is_file() or not obj.resolve().is_relative_to(here):
            raise ValueError("Missing or invalid file " + name)
        if sha256(obj.read_bytes()).hexdigest() != h:
            raise ValueError("Changed file " + name)
        seen.add(name)
    required = set("""
    audit.py check.py .gitattributes early.py
    exceptional.py hearing.py indices.py placements.py
    register.py short.py paper.tex paper.pdf
    placing.tex placing.pdf LICENSE.md LICENSES/CC-BY-4.0.txt
    LICENSES/MIT.txt README.md SOURCES.md CITATION.cff
    VERIFY.md
    data/register_deltas/01_r161_base.json
    data/register_deltas/02_r161_centres.json
    data/register_deltas/03_r162_final.json
    data/register_deltas/04_r163.json
    data/register_deltas/05_r164.json
    data/register_deltas/06_r165.json
    data/register_deltas/07_r166.json
    data/register_deltas/08_r168.json
    data/register_deltas/09_r173.json
    data/register_deltas/10_r174.json
    """.split())
    if seen != required:
        raise ValueError("Incomplete or unexpected file list")
    print("PASS", len(seen), "file hashes")


if __name__ == "__main__":
    verify()
