"""Portable document-checker tests using inert text and SVG fixtures."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from check_docs import check, read_resource, resolve_local

SVG = '<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1"/>'


class DocumentationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "repo"
        self.root.mkdir()
        (self.root / "docs").mkdir()
        (self.root / "assets").mkdir()

    def write(self, name, data):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(data, encoding="utf-8")

    def run_cli(self, *args):
        # Exercise the actual entry point against only the inert fixture root.
        source = Path(__file__).with_name("check_docs.py")
        target = self.root / "scripts" / source.name
        target.parent.mkdir(exist_ok=True)
        target.write_bytes(source.read_bytes())
        return subprocess.run([sys.executable, "-B", str(target), *args],
                              capture_output=True, text=True, timeout=5)

    def test_cli_json_success_and_legacy_summary(self):
        self.write("README.md", "[A](docs/a.md) [Again][page]\n"
                   "[page]: docs/a.md\n![Image](assets/icon.svg)")
        self.write("docs/a.md", "[Home](../README.md)")
        self.write("assets/icon.svg", SVG)
        expected = {"schema": 1, "markdown_files": 2, "local_links": 4,
                    "svg_resources": 1}
        # Repeated runs have the same schema and ordering.
        first = self.run_cli("--json")
        second = self.run_cli("--json")
        self.assertEqual((first.returncode, second.returncode), (0, 0))
        self.assertEqual(first.stderr + second.stderr, "")
        self.assertEqual(first.stdout, second.stdout)
        self.assertEqual(json.loads(first.stdout), expected)
        legacy = self.run_cli()
        self.assertEqual((legacy.returncode, legacy.stderr), (0, ""))
        self.assertEqual(legacy.stdout,
                         "2 Markdown files, 4 local links, 1 SVG resources checked.\n")

    def test_cli_json_has_no_partial_report_on_failure(self):
        self.write("README.md", "[Valid](docs/a.md) [Absent](missing.md)")
        self.write("docs/a.md", "fixture")
        self.write("assets/z.svg", "<document/>")
        report = self.run_cli("--json")
        self.assertEqual((report.returncode, report.stdout), (1, ""))
        self.assertIn("missing target", report.stderr)
        self.assertIn("root is not an SVG element", report.stderr)
        legacy = self.run_cli()
        self.assertEqual(legacy.returncode, 1)
        self.assertEqual(legacy.stderr, report.stderr)
        self.assertEqual(legacy.stdout,
                         "2 Markdown files, 1 local links, 1 SVG resources checked.\n")

    def test_cli_empty_checkout_and_invalid_arguments(self):
        empty = self.run_cli("--json")
        self.assertEqual((empty.returncode, empty.stderr), (0, ""))
        self.assertEqual(json.loads(empty.stdout),
                         {"schema": 1, "markdown_files": 0, "local_links": 0,
                          "svg_resources": 0})
        invalid = self.run_cli("--json", "--unknown")
        self.assertEqual((invalid.returncode, invalid.stdout), (2, ""))
        self.assertIn("unrecognized arguments", invalid.stderr)

    def test_existing_relative_links_and_svg(self):
        self.write("README.md", '[Doc](docs/a.md#heading)\n<img src="assets/a.svg">')
        self.write("docs/a.md", '[Home](../README.md "readme")\n![image](<../assets/a space.svg>)')
        self.write("assets/a.svg", SVG)
        self.write("assets/a space.svg", SVG)
        self.assertEqual(check(self.root), (2, 4, 2, []))

    def test_nonlocal_and_code_examples_are_not_checked(self):
        self.write("README.md", '[Web](https://example.invalid/x)\n[Anchor](#heading)\n'
                   '[Protocol](//example.invalid/a)\n~~~md\n[Example](missing)\n~~~\n'
                   '```\n<img src="missing">\n```\n[Mail](mailto:test@example.invalid)')
        self.assertEqual(check(self.root), (1, 0, 0, []))

    def test_reference_declarations_count_once_and_discover_svg(self):
        self.write("README.md", "[Intro][page] [Again][page] ![Figure][art]\n"
                   '[page]: docs/a.md#heading "Page"\n'
                   " [art]: <figures/a space.svg> 'Figure'\n"
                   "  [unused]: docs/ (Directory)\n"
                   "   [escaped\\] label]: docs/a.md\n"
                   "[remote]: https://example.invalid/a\n"
                   "[anchor]: #heading\n"
                   "[external]: //example.invalid/a\n"
                   "[^1]: ordinary footnote text")
        self.write("docs/a.md", "[back]: ../README.md\n"
                   "[title]: ../README.md 'literal [example](missing)'")
        self.write("figures/a space.svg", SVG)
        self.assertEqual(check(self.root), (2, 6, 1, []))

    def test_invalid_reference_paths_report_declaration_lines(self):
        self.write("README.md", "[one][a] [two][a]\n"
                   "[a]: docs/missing.md\n"
                   "[b]: ../escape.txt\n"
                   "[c]: %FF.txt\n"
                   "[d]: /absolute.txt\n"
                   "[e]: assets/bad.svg\n"
                   "[f]: <assets/bad space.svg>\n"
                   "[g]: docs/\n"
                   "~~~md\n[ignored]: no-file\n~~~\n"
                   "```\n[ignored]: another-file\n```\n"
                   "    [indented]: not-checked\n"
                   "[^note]: not-a-link")
        self.write("assets/bad.svg", "<root/>")
        self.write("assets/bad space.svg", "<svg")
        docs, links, images, errors = check(self.root)
        self.assertEqual((docs, links, images), (1, 3, 2))
        self.assertEqual(len(errors), 6)
        for line, reason in ((2, "missing target"), (3, "path leaves repository"),
                             (4, "decode"), (5, "absolute local path")):
            self.assertTrue(any(f"README.md:{line}:" in error and reason in error
                                for error in errors), errors)
        self.assertTrue(any("assets/bad.svg: root is not an SVG element" in error
                            for error in errors))
        self.assertTrue(any("assets/bad space.svg:" in error for error in errors))

    def test_encoded_paths_and_html_quotes(self):
        self.write("assets/a b.svg", SVG)
        self.write("README.md", "![a](assets/a%20b.svg)\n<img src='assets/a b.svg'>")
        self.assertEqual(check(self.root), (1, 2, 1, []))

    def test_missing_and_external_path_fail(self):
        self.write("README.md", "[Missing](docs/missing.md)\n[Escape](../outside.txt)\n[Absolute](/missing)")
        documents, links, images, errors = check(self.root)
        self.assertEqual((documents, links, images), (1, 0, 0))
        self.assertEqual(len(errors), 3)
        self.assertIn("missing target", errors[0])
        self.assertIn("path leaves repository", errors[1])
        self.assertIn("absolute local path", errors[2])

    def test_invalid_svg_and_wrong_root_fail_without_mutation(self):
        bad = "<svg"
        self.write("assets/bad.svg", bad)
        self.write("docs/wrong.svg", "<document/>")
        _, _, images, errors = check(self.root)
        self.assertEqual(images, 2)
        self.assertEqual(len(errors), 2)
        self.assertIn("root is not an SVG element", errors[1])
        self.assertEqual((self.root / "assets/bad.svg").read_text(), bad)

    def test_non_utf8_document_fails(self):
        (self.root / "README.md").write_bytes(b"\xff")
        self.assertEqual(len(check(self.root)[-1]), 1)

    def test_strict_percent_paths_without_double_decode(self):
        for filename in ("literal%.txt", "literal%20.txt", "a b.txt", "ñ.txt"):
            self.write(filename, "fixture")
        self.write("README.md", "[One](literal%25.txt) [Two](literal%2520.txt) "
                   "[Space](a%20b.txt) [UTF8](%C3%B1.txt) [Directory](docs/)")
        self.assertEqual(check(self.root), (1, 5, 0, []))
        doc = self.root / "README.md"
        for destination in ("literal%.txt", "literal%2.txt", "literal%GG.txt",
                            "%FF.txt", "a%00b.txt", "a%09b.txt", "a%7Fb.txt",
                            "%2Fmissing", "%43%3A/foo", "C:/foo", r"C:\foo",
                            "docs%5Cfile", "a\tb.txt"):
            with self.subTest(destination=destination):
                with self.assertRaises((UnicodeError, ValueError)):
                    resolve_local(self.root.resolve(), doc, destination)

    def test_document_and_resource_symlinks_stay_inside_checkout(self):
        self.write("docs/inside.md", "fixture")
        self.write("assets/inside.svg", SVG)
        outside = Path(self.temp.name) / "outside.md"
        outside.write_text("fixture", encoding="utf-8")
        root = self.root
        try:
            (root / "inside.md").symlink_to(root / "docs/inside.md")
            (root / "outside.md").symlink_to(outside)
            (root / "docs/cycle.md").symlink_to("cycle.md")
            (root / "assets/cycle.svg").symlink_to("cycle.svg")
        except (NotImplementedError, OSError):
            self.skipTest("symlinks unavailable")
        self.write("README.md", "[Inside](inside.md) [Outside](outside.md) "
                   "[Cycle](docs/cycle.md) [SVG](assets/inside.svg)")
        docs, links, images, errors = check(root)
        self.assertEqual((docs, links, images), (5, 2, 2))
        self.assertEqual(len(errors), 5)
        self.assertTrue(any("document leaves repository" in error for error in errors))
        self.assertTrue(any("path leaves repository" in error for error in errors))
        self.assertTrue(any("assets/cycle.svg:" in error for error in errors))

    @unittest.skipUnless(hasattr(os, "mkfifo"), "named pipes unavailable")
    def test_nonregular_files_are_rejected_without_opening(self):
        os.mkfifo(self.root / "docs/pipe.md")
        os.mkfifo(self.root / "assets/pipe.svg")
        os.mkfifo(self.root / "pipe.txt")
        self.write("README.md", "[Pipe](pipe.txt)")
        docs, links, images, errors = check(self.root)
        self.assertEqual((docs, links, images), (2, 0, 1))
        self.assertEqual(len(errors), 3)
        self.assertTrue(any("document is not a regular file" in error for error in errors))
        self.assertTrue(any("SVG is not a regular file" in error for error in errors))
        self.assertTrue(any("target is not a regular file or directory" in error for error in errors))

    def test_partial_reads_clean_eof_and_closed_descriptor(self):
        for raw in (b"", b"fixture", b"fixture" * 10000):
            path = self.root / "README.md"
            path.write_bytes(raw)
            real_read = os.read
            seen = []
            def fragmented(fd, count):
                seen.append(fd)
                return real_read(fd, min(count, 7))
            with patch("check_docs.os.read", side_effect=fragmented):
                self.assertEqual(read_resource(self.root, path, "document"), raw)
            self.assertTrue(seen)
            with self.assertRaises(OSError):
                os.fstat(seen[0])
            self.assertEqual(path.read_bytes(), raw)

    def test_replacement_before_open_rejects_even_identical_bytes(self):
        self.write("README.md", "fixture")
        path = self.root / "README.md"
        replacement = self.root / "replacement"
        replacement.write_bytes(path.read_bytes())
        real_open = os.open
        seen = []
        def substitute(name, flags):
            os.replace(replacement, path)
            fd = real_open(name, flags)
            seen.append(fd)
            return fd
        with patch("check_docs.os.open", side_effect=substitute):
            self.assertEqual(len(check(self.root)[-1]), 1)
        self.assertEqual(path.read_bytes(), b"fixture")
        with self.assertRaises(OSError):
            os.fstat(seen[0])

    @unittest.skipUnless(hasattr(os, "mkfifo") and hasattr(os, "O_NONBLOCK"),
                         "nonblocking named pipes unavailable")
    def test_fifo_substitution_before_open_does_not_block(self):
        self.write("README.md", "fixture")
        script = """
import os
from pathlib import Path
import sys
from unittest.mock import patch
from check_docs import check
root = Path(sys.argv[1])
real_open = os.open
def substitute(name, flags):
    name.unlink()
    os.mkfifo(name)
    return real_open(name, flags)
with patch("check_docs.os.open", side_effect=substitute):
    errors = check(root)[-1]
assert len(errors) == 1 and "changed before read" in errors[0], errors
"""
        result = subprocess.run(
            [sys.executable, "-c", script, str(self.root)],
            cwd=Path(__file__).resolve().parent, timeout=5,
            capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    @unittest.skipUnless(os.name == "posix", "open-file mutation fixture requires POSIX")
    def test_mid_read_growth_truncation_unlink_and_replacement(self):
        real_read = os.read
        for action in ("grow", "truncate", "unlink", "replace"):
            for name in ("README.md", "assets/fixture.svg"):
                with self.subTest(action=action, name=name):
                    self.write(name, SVG if name.endswith(".svg") else "fixture")
                    path = self.root / name
                    raw = path.read_bytes()
                    opened = []
                    def mutate(fd, count):
                        value = real_read(fd, min(count, 1))
                        if not opened:
                            opened.append(fd)
                            if action == "grow":
                                with path.open("ab") as out:
                                    out.write(b"!")
                            elif action == "truncate":
                                path.write_bytes(raw[:1])
                            elif action == "unlink":
                                path.unlink()
                            else:
                                replacement = self.root / "replacement"
                                replacement.write_bytes(raw)
                                os.replace(replacement, path)
                        return value
                    with patch("check_docs.os.read", side_effect=mutate):
                        with self.assertRaises((ValueError, FileNotFoundError)):
                            read_resource(self.root, path, "resource")
                    with self.assertRaises(OSError):
                        os.fstat(opened[0])
                    path.unlink(missing_ok=True)

    def test_symlink_retargeting_during_read_is_diagnosed(self):
        self.write("docs/a.md", "first")
        self.write("docs/b.md", "other")
        link = self.root / "README.md"
        try:
            link.symlink_to(self.root / "docs/a.md")
        except (NotImplementedError, OSError):
            self.skipTest("symlinks unavailable")
        real_read = os.read
        started = []
        def retarget(fd, count):
            if not started:
                started.append(fd)
                link.unlink()
                link.symlink_to(self.root / "docs/b.md")
            return real_read(fd, count)
        with patch("check_docs.os.read", side_effect=retarget):
            with self.assertRaisesRegex(ValueError, "changed during read"):
                read_resource(self.root, link, "document")
        with self.assertRaises(OSError):
            os.fstat(started[0])
        self.assertEqual(link.read_text(), "other")
        self.assertEqual((self.root / "docs/a.md").read_text(), "first")


if __name__ == "__main__":
    unittest.main()
