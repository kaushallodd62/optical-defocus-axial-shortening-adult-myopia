"""Fetch the pinned Feel++ geometry used by the mechanics scripts."""

from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

URL = (
    "https://raw.githubusercontent.com/feelpp/mesh.eye/"
    "984627af0c5dfda6c3832a5fc36f10d84d2e52ab/Eye.step"
)
SHA256 = "3d78bae7591b0224170c722e6a300ba47d3955e0c7413257016e625529abfcc8"
DESTINATION = Path(__file__).resolve().parents[1] / "data/raw/feelpp-eye/Eye.step"


def main():
    if DESTINATION.is_file():
        if sha256(DESTINATION.read_bytes()).hexdigest() != SHA256:
            raise SystemExit(f"Unexpected SHA-256 for existing file: {DESTINATION}")
        return

    with urlopen(URL, timeout=30) as response:
        contents = response.read()
    if sha256(contents).hexdigest() != SHA256:
        raise SystemExit(f"Unexpected SHA-256 for geometry downloaded from: {URL}")

    DESTINATION.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=DESTINATION.parent, delete=False) as staged:
        temporary_path = Path(staged.name)
        try:
            staged.write(contents)
            staged.close()
            temporary_path.replace(DESTINATION)
        finally:
            temporary_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
