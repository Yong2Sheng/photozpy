"""Build English and Simplified Chinese documentation into one HTML site."""

import argparse
from pathlib import Path
import subprocess
import sys


def main():
    """Build both languages with independent Sphinx caches and strict warnings."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Combined HTML output directory")
    args = parser.parse_args()
    source = Path(__file__).resolve().parent
    output = args.output.resolve()
    for language, destination in (("en", output), ("zh_CN", output / "zh_CN")):
        subprocess.run(
            [
                sys.executable, "-m", "sphinx", "-W", "-b", "html",
                "-D", f"language={language}",
                "-d", str(output.parent / "doctrees" / language),
                str(source), str(destination),
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
