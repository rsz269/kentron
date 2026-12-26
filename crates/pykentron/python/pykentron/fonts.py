"""Finding font files, for text: by path, or by family name and style among the system's
fonts (fontconfig's `fc-match` where there is one, else the usual font directories): a
family not installed replaced by fontconfig's choice, and characters a font lacks set in
other fonts that have them."""

from __future__ import annotations

import functools
import os
import shutil
import subprocess
import sys
from typing import List, Optional

# The font files kentron can read: TrueType and OpenType (and collections of them).
_EXTENSIONS = (".ttf", ".otf", ".ttc", ".otc")

_STYLES = {"regular": "Regular", "bold": "Bold", "italic": "Italic"}

# The kinds as fontconfig patterns (italic one way or the other, a family's "Oblique" too).
_PATTERNS = {"regular": "style=Regular", "bold": "bold", "italic": "italic"}


def font_file(font: str = "Arial", fontPath: Optional[str] = None, kind: str = "regular") -> str:
    """The font file to set text in: `fontPath` if it names a font file, else the system's
    font best matching the family `font` in the style `kind` (`regular`, `bold`, `italic`),
    else any font the system has. Raises `ValueError` if it has none."""
    if kind not in _STYLES:
        raise ValueError(f"unknown font kind {kind!r}: regular, bold or italic")
    if fontPath and os.path.isfile(fontPath) and fontPath.lower().endswith(_EXTENSIONS):
        return fontPath
    found = _by_name(font, kind)
    if found is None:
        raise ValueError(f"no font found for {font!r} ({kind}), nor any other")
    return found


def _fc_match(fc: str, font: str, kind: str) -> List[tuple]:
    """fontconfig's matches for a family in a kind of style, best first: each one's family
    names (lower case) and file."""
    try:
        out = subprocess.run(
            [fc, "-s", "--format=%{family}|%{file}\\n", f"{font}:{_PATTERNS[kind]}"],
            capture_output=True, text=True, timeout=10,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return []
    found = []
    for line in out.splitlines():
        families, _, path = line.partition("|")
        if path.lower().endswith(_EXTENSIONS) and os.path.isfile(path):
            names = {f.strip().lower() for f in families.split(",")}
            found.append((names, path))
    return found


def fallback_fonts(text: str, primary: str, kind: str = "regular") -> List[tuple]:
    """Fonts for the characters of `text` that the font file `primary` lacks: (font file, face
    index) each, as `native.text` takes them."""
    from ._kentron import missing_characters

    found = []
    missing = missing_characters(text, primary)
    while missing:
        c, *missing = missing
        font = _font_with(c, kind)
        if font:
            found.append(font)
            # (One font for as many of them as it has.)
            try:
                missing = missing_characters("".join(missing), *font)
            except ValueError:  # (not a font kentron can read)
                found.pop()
    return found


@functools.lru_cache(maxsize=None)
def _font_with(c: str, kind: str) -> Optional[tuple]:
    """fontconfig's best font that has the character `c`: its file and the face's index in it."""
    from ._kentron import missing_characters

    fc = shutil.which("fc-list")
    match = shutil.which("fc-match")
    if not fc or not match:
        # Without fontconfig: a common sans serif, if it has the character.
        path = _by_name("Arial", kind)
        try:
            return (path, 0) if path and not missing_characters(c, path) else None
        except ValueError:
            return None
    pattern = f":charset={ord(c):x}"
    try:
        # fc-match ranks the fonts, those without the character too; fc-list names those with it.
        having = subprocess.run([fc, "--format=%{file}|%{index}\n", pattern], capture_output=True, text=True, timeout=10).stdout
        ranked = subprocess.run([match, "-s", "--format=%{file}|%{index}\n", f"{pattern}:{_PATTERNS[kind]}"], capture_output=True, text=True, timeout=10).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    having = set(having.splitlines())
    for line in ranked.splitlines():
        path, _, index = line.rpartition("|")
        if line in having and path.lower().endswith(_EXTENSIONS):
            return (path, int(index or 0) & 0xFFFF)  # (above: a variable font's named instance)
    return None


@functools.lru_cache(maxsize=None)
def _by_name(font: str, kind: str) -> Optional[str]:
    fc = shutil.which("fc-match")
    if fc:
        # The family where it is installed, else fontconfig's best match for it (the first
        # of its candidates kentron can read).
        matches = _fc_match(fc, font, kind)
        if matches:
            return matches[0][1]
    # Else the files in the usual directories, by name: the family's in the style, the
    # family's, a sans serif's, any.
    files = _font_files()
    if not files:
        return None
    family = font.lower().replace(" ", "")
    wanted = {"regular": ("regular", "book", ""), "bold": ("bold",), "italic": ("italic", "oblique")}[kind]

    def stem(path: str) -> str:
        return os.path.splitext(os.path.basename(path))[0].lower().replace(" ", "").replace("-", "").replace("_", "")

    def styled(path: str) -> bool:
        s = stem(path)
        if kind == "regular":
            return not any(w in s for w in ("bold", "italic", "oblique", "light", "thin", "black", "condensed"))
        return any(w in s for w in wanted)

    for choose in (
        lambda p: stem(p).startswith(family) and styled(p),
        lambda p: stem(p).startswith(family),
        lambda p: ("dejavusans" in stem(p) or "liberationsans" in stem(p) or "arial" in stem(p)) and styled(p),
        styled,
        lambda p: True,
    ):
        matches = sorted((p for p in files if choose(p)), key=lambda p: (len(stem(p)), p))
        if matches:
            return matches[0]
    return None


@functools.lru_cache(maxsize=None)
def _font_files() -> List[str]:
    if sys.platform == "win32":
        dirs = [os.path.join(os.environ.get("WINDIR", "C:\\Windows"), "Fonts")]
    elif sys.platform == "darwin":
        dirs = ["/System/Library/Fonts", "/Library/Fonts", os.path.expanduser("~/Library/Fonts")]
    else:
        dirs = ["/usr/share/fonts", "/usr/local/share/fonts", os.path.expanduser("~/.local/share/fonts"), os.path.expanduser("~/.fonts")]
    found = []
    for d in dirs:
        for root, _, names in os.walk(d):
            found.extend(os.path.join(root, n) for n in names if n.lower().endswith(_EXTENSIONS))
    return found
