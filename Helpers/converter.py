#!/usr/bin/env python3
"""
Recursively convert every .svg file in a folder (and all subfolders) to .pdf.
Originals are kept
"""

import argparse
import ctypes
import os
import shutil
import subprocess
import sys
from pathlib import Path


# --- Try to make libcairo loadable on macOS (Homebrew installs it off-path) ---

def _preload_cairo() -> None:
    candidates = [
        "/opt/homebrew/lib/libcairo.2.dylib",  # Apple Silicon
        "/usr/local/lib/libcairo.2.dylib",     # Intel mac
        "/opt/homebrew/lib/libcairo.dylib",
        "/usr/local/lib/libcairo.dylib",
    ]
    for path in candidates:
        if os.path.exists(path):
            try:
                ctypes.CDLL(path)
                return
            except OSError:
                pass


# --- Backends: each returns (convert_fn, name) or None if unavailable ---------

def _try_rsvg():
    exe = shutil.which("rsvg-convert")
    if not exe:
        return None

    def convert(svg: Path, pdf: Path) -> None:
        subprocess.run(
            [exe, "-f", "pdf", "-o", str(pdf), str(svg)],
            check=True, capture_output=True,
        )

    return convert, "rsvg-convert"


def _try_inkscape():
    exe = shutil.which("inkscape")
    if not exe:
        return None

    def convert(svg: Path, pdf: Path) -> None:
        subprocess.run(
            [exe, str(svg), "--export-type=pdf",
             f"--export-filename={pdf}"],
            check=True, capture_output=True,
        )

    return convert, "inkscape"


def _try_cairosvg():
    _preload_cairo()
    try:
        import cairosvg
    except Exception:
        return None

    def convert(svg: Path, pdf: Path) -> None:
        cairosvg.svg2pdf(url=str(svg), write_to=str(pdf))

    return convert, "cairosvg"


def _try_svglib():
    try:
        from svglib.svglib import svg2rlg
        from reportlab.graphics import renderPDF
    except ImportError:
        return None

    def convert(svg: Path, pdf: Path) -> None:
        drawing = svg2rlg(str(svg))
        if drawing is None:
            raise ValueError("could not parse SVG")
        renderPDF.drawToFile(drawing, str(pdf))

    return convert, "svglib"


_BACKENDS = {
    "rsvg-convert": _try_rsvg,
    "inkscape": _try_inkscape,
    "cairosvg": _try_cairosvg,
    "svglib": _try_svglib,
}
_ORDER = ["rsvg-convert", "inkscape", "cairosvg", "svglib"]


def _get_converter(forced: str | None):
    if forced:
        result = _BACKENDS[forced]()
        if result is None:
            sys.exit(f"Backend '{forced}' is not available / not installed.")
        return result

    for name in _ORDER:
        result = _BACKENDS[name]()
        if result is not None:
            return result

    sys.exit(
        "No SVG->PDF backend found. Install one of:\n"
        "    brew install librsvg            (best, recommended)\n"
        "    brew install --cask inkscape\n"
        "    pip install cairosvg            (+ brew install cairo)\n"
        "    pip install svglib reportlab"
    )


# --- Main ---------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Recursively convert all SVG files in a folder to PDF."
    )
    parser.add_argument("folder", nargs="?", default=".",
                        help="Root folder to search (default: current dir).")
    parser.add_argument("--backend", choices=_ORDER, default=None,
                        help="Force a specific backend instead of auto-detect.")
    args = parser.parse_args()

    root = Path(args.folder).expanduser().resolve()
    if not root.is_dir():
        sys.exit(f"Not a folder: {root}")

    convert, backend = _get_converter(args.backend)
    print(f"Using backend: {backend}")
    if backend == "svglib":
        print("WARNING: svglib often drops gradients/filters/fonts. "
              "Install librsvg or Inkscape for accurate output.")
    print(f"Searching: {root}\n")

    svg_files = sorted(root.rglob("*.svg")) + sorted(root.rglob("*.SVG"))
    seen = set()
    svg_files = [p for p in svg_files if not (p in seen or seen.add(p))]

    if not svg_files:
        print("No SVG files found.")
        return

    converted = failed = 0
    for svg in svg_files:
        pdf = svg.with_suffix(".pdf")
        try:
            convert(svg, pdf)
            print(f"[ok]    {svg.relative_to(root)} -> {pdf.name}")
            converted += 1
        except subprocess.CalledProcessError as e:
            msg = (e.stderr or b"").decode(errors="replace").strip() or e
            print(f"[fail]  {svg.relative_to(root)}: {msg}")
            failed += 1
        except Exception as e:  # noqa: BLE001
            print(f"[fail]  {svg.relative_to(root)}: {e}")
            failed += 1

    print(f"\nDone. {converted} converted, {failed} failed "
          f"({len(svg_files)} SVG files total).")


if __name__ == "__main__":
    main()