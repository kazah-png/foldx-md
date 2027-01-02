#!/usr/bin/env python3
"""Offline check of local inline/reference links and existing SVG XML resources."""

import argparse
import json
import os
from pathlib import Path
import re
import stat
import sys
from urllib.parse import unquote, urlsplit
from xml.etree import ElementTree


ROOT = Path(__file__).resolve().parents[1]
# Check inline links, single-line reference declarations and quoted HTML
# attributes. This is intentionally not a full Markdown or external-link parser.
INLINE = re.compile(r'\]\((?:<([^>]+)>|([^\s)]+))(?:\s+"[^"]*")?\)')
# A definition is checked once at its declaration, regardless of how many
# references use it. Titles are optional and not local-path candidates.
REFERENCE = re.compile(
    r'^ {0,3}\[(?!\^)(?:\\.|[^\]\\])+\]:[ \t]*(?:<([^>]+)>|([^\s<>]+))'
    r'(?:[ \t]+(?:"[^"]*"|\'[^\']*\'|\([^)]*\)))?[ \t]*$'
)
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
        reference = REFERENCE.match(line)
        if reference:
            yield number, reference.group(1) or reference.group(2)
            # Do not interpret links or HTML embedded in a reference title.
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


def signature(info):
    # Exclude atime because the check itself may update it.
    return (info.st_dev, info.st_ino, info.st_mode, info.st_size,
            info.st_mtime_ns, info.st_ctime_ns)


def read_resource(root, path, label):
    """Read an observed regular resource via one descriptor.

    Existing links to paths inside the checkout remain accepted. Check
    resolution and metadata before and after the read; this is a best-effort
    consistency check, not an atomic filesystem snapshot.
    """
    resolved = path.resolve(strict=True)
    if not resolved.is_relative_to(root):
        raise ValueError(f"{label} leaves repository")
    initial = resolved.lstat()
    if not stat.S_ISREG(initial.st_mode):
        raise ValueError(f"{label} is not a regular file")
    observed = signature(initial)
    flags = os.O_RDONLY
    for name in ("O_BINARY", "O_CLOEXEC", "O_NONBLOCK", "O_NOFOLLOW"):
        flags |= getattr(os, name, 0)
    fd = os.open(resolved, flags)
    try:
        if signature(os.fstat(fd)) != observed:
            raise ValueError(f"{label} changed before read")
        # Bound reads by the observed extent plus one byte to detect growth.
        data = bytearray()
        while len(data) <= initial.st_size:
            chunk = os.read(fd, min(65536, initial.st_size + 1 - len(data)))
            if not chunk:
                break
            data.extend(chunk)
        if (len(data) != initial.st_size
                or signature(os.fstat(fd)) != observed
                or path.resolve(strict=True) != resolved
                or signature(resolved.lstat()) != observed):
            raise ValueError(f"{label} changed during read")
        return bytes(data)
    finally:
        os.close(fd)


def check(root):
    root = root.resolve()
    documents = sorted(root.glob("*.md")) + sorted((root / "docs").rglob("*.md"))
    svgs = set((root / "assets").rglob("*.svg")) | set((root / "docs").rglob("*.svg"))
    errors = []
    links = 0
    for doc in documents:
        try:
            text = read_resource(root, doc, "document").decode("utf-8")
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
            if ElementTree.fromstring(read_resource(root, path, "SVG")).tag != SVG:
                raise ValueError("root is not an SVG element")
        except (OSError, ValueError, ElementTree.ParseError, RuntimeError) as exc:
            errors.append(f"{path.relative_to(root)}: {exc}")
    return len(documents), links, len(svgs), errors


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true",
                        help="report successful offline check counts as JSON")
    args = parser.parse_args(argv)
    documents, links, images, errors = check(ROOT)
    for error in errors:
        print(error, file=sys.stderr)
    if args.json:
        # A partial inventory is not a successful check. Preserve diagnostics
        # on stderr and publish no JSON on failure.
        if not errors:
            print(json.dumps({"schema": 1, "markdown_files": documents,
                              "local_links": links, "svg_resources": images}))
    else:
        print(f"{documents} Markdown files, {links} local links, {images} SVG resources checked.")
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
