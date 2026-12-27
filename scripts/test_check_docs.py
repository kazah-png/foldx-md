"""Portable document-checker tests using inert text and SVG fixtures."""

from pathlib import Path
import tempfile
import unittest

from check_docs import check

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


if __name__ == "__main__":
    unittest.main()
