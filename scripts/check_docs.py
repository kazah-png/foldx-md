#!/usr/bin/env python3
"""Offline check of local Markdown links and existing SVG XML resources."""

from pathlib import Path
import re
import stat
import sys
from urllib.parse import unquote, urlsplit
from xml.etree import ElementTree


ROOT = Path(__file__).resolve().parents[1]
# The repository uses inline Markdown links and quoted HTML image attributes.
# This intentionally is not a full Markdown or external-link validator.
INLINE = re.compile(r'\]\((?:<([^>]+)>|([^\s)]+))(?:\s+"[^"]*")?\)')
HTML = re.compile(r'\b(?:src|href)\s*=\s*(["\'])(.*?)\1', re.IGNORECASE)
FENCE = re.compile(r"^\s{0,3}(`{3,}|~{3,})(.*)$")
SVG = "{http://www.w3.org/2000/svg}svg"
BAD_ESCAPE = re.compile(r"%(?![0-9a-fA-F]{2})")


def destinations(text):
    """Yield line number and local-link candidates outside fenced code."""
    fence = None
    for number, line in enumerate(text.splitlines(), 1):
        m = FENCE.match(line)
        if m:
            marker, rest = m.groups()
            if fence is None:
                fence = marker
                continue
            if marker[0] == fence[0] and len(marker) >= len(fence) and not rest.strip():
                fence = None
                continue
        if fence is not None:
            continue
        for match in INLINE.finditer(line):
            yield number, match.group(1) or match.group(2)
        for match in HTML.finditer(line):
            yield number, match.group(2)


def resolve_local(root, document, destination):
    """Return a checked path, or None for URLs and fragment-only links."""
    # urlsplit removes some control characters before returning the path.
    # Reject those spellings before they can become a different name.
    if any(ord(char) < 32 or ord(char) == 127 for char in destination):
        raise ValueError("control character in destination")
    if re.match(r"^[A-Za-z]:[/\\]", destination):
        raise ValueError("absolute local path")
    url = urlsplit(destination)
    if url.scheme or url.netloc or not url.path:
        return None
    if BAD_ESCAPE.search(url.path):
        raise ValueError("malformed percent escape")
    decoded = unquote(url.path, errors="strict")
    if any(ord(char) < 32 or ord(char) == 127 for char in decoded):
        raise ValueError("control character in local path")
    if decoded.startswith("/") or re.match(r"^[A-Za-z]:", decoded):
        raise ValueError("absolute local path")
    if "\\" in decoded:
        raise ValueError("backslash in local path")
    path = (document.parent / decoded).resolve()
    if not path.is_relative_to(root):
        raise ValueError("path leaves repository")
    try:
        mode = path.stat().st_mode
    except FileNotFoundError:
        raise ValueError("missing target") from None
    if not (stat.S_ISREG(mode) or stat.S_ISDIR(mode)):
        raise ValueError("target is not a regular file or directory")
    return path


def check(root):
    root = root.resolve()
    documents = sorted(root.glob("*.md")) + sorted((root / "docs").rglob("*.md"))
    svgs = set((root / "assets").rglob("*.svg")) | set((root / "docs").rglob("*.svg"))
    errors = []
    links = 0
    for doc in documents:
        try:
            if not doc.resolve().is_relative_to(root):
                raise ValueError("document leaves repository")
            if not stat.S_ISREG(doc.stat().st_mode):
                raise ValueError("document is not a regular file")
            text = doc.read_text(encoding="utf-8")
        except (OSError, UnicodeError, ValueError, RuntimeError) as exc:
            errors.append(f"{doc.relative_to(root)}: {exc}")
            continue
        for number, destination in destinations(text):
            try:
                target = resolve_local(root, doc, destination)
                if target is None:
                    continue
                links += 1
                if target.suffix.lower() == ".svg":
                    svgs.add(target)
            except (OSError, UnicodeError, ValueError, RuntimeError) as exc:
                errors.append(f"{doc.relative_to(root)}:{number}: {destination}: {exc}")
    for path in sorted(svgs):
        try:
            if not path.resolve().is_relative_to(root):
                raise ValueError("SVG leaves repository")
            if not stat.S_ISREG(path.stat().st_mode):
                raise ValueError("SVG is not a regular file")
            if ElementTree.parse(path).getroot().tag != SVG:
                raise ValueError("root is not an SVG element")
        except (OSError, ValueError, ElementTree.ParseError, RuntimeError) as exc:
            errors.append(f"{path.relative_to(root)}: {exc}")
    return len(documents), links, len(svgs), errors


def main():
    documents, links, images, errors = check(ROOT)
    for error in errors:
        print(error, file=sys.stderr)
    print(f"{documents} Markdown files, {links} local links, {images} SVG resources checked.")
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
