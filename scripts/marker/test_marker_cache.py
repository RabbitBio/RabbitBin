"""Only validated assembly features can be reused by the bin command."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from marker_cache import cache_path, cached_extraction


class MarkerCacheTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.assembly = self.root / "input.fa"
        self.assembly.write_bytes(b">test\nACGT\n")
        self.cache = self.root / "cache"
        self.output = self.root / "result" / "markers.tsv"
        self.calls = 0

    def extract(self):
        self.calls += 1
        self.output.write_text("test\t3\t7\n")
        return {"marker_contigs": 1}

    def compute(self, strict=False):
        return cached_extraction(self.cache, self.assembly, self.output, strict, self.extract)

    def test_repeat_and_strict_mode(self):
        first = self.compute()
        self.assertFalse(first["cache_hit"])
        self.output.unlink()
        self.assertTrue(self.compute()["cache_hit"])
        self.assertEqual(self.output.read_text(), "test\t3\t7\n")
        self.assertFalse(self.compute(strict=True)["cache_hit"])
        self.assertEqual(self.calls, 2)
        record = json.loads(Path(first["cache_path"]).read_text())
        self.assertEqual(set(record), {"key", "assembly_sha256", "table_sha256", "table"})

    def test_full_digest_required_even_if_metadata_match(self):
        with patch("marker_cache.stamp", return_value=[1, 1, 12, 1, 1]):
            self.compute()
            self.assembly.write_bytes(b">test\nACGA\n")
            self.assertFalse(self.compute()["cache_hit"])
            self.assertEqual(self.calls, 2)

    def test_invalid_table_and_truncated_cache_are_replaced(self):
        path = Path(self.compute()["cache_path"])
        record = json.loads(path.read_text())
        record["table"] = "test\t11\n"
        for broken in (json.dumps(record), "{"):
            path.write_text(broken)
            self.assertFalse(self.compute()["cache_hit"])
            self.assertEqual(self.output.read_text(), "test\t3\t7\n")
            self.assertTrue(self.compute()["cache_hit"])
        self.assertEqual(self.calls, 3)

    def test_versioned_reference_and_implementation(self):
        key = cache_path(self.cache, self.assembly, False)
        with patch("marker_cache.DIGESTS", {"marker.py": "changed"}):
            self.assertNotEqual(key, cache_path(self.cache, self.assembly, False))
        with patch("marker_cache.sha256", return_value="changed"):
            self.assertNotEqual(key, cache_path(self.cache, self.assembly, False))

    def test_changing_input_does_not_publish_a_table(self):
        def change_assembly():
            self.assembly.write_bytes(b">changed\nTATA\n")
            return self.extract()

        with self.assertRaisesRegex(RuntimeError, "assembly changed"):
            cached_extraction(self.cache, self.assembly, self.output, False, change_assembly)
        self.assertFalse(self.cache.exists())


if __name__ == "__main__":
    unittest.main()
