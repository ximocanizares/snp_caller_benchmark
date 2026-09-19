import tempfile
import unittest
from pathlib import Path

from snp_pipeline.config_loader import load_config
from snp_pipeline.errors import InputValidationError

# The loader is generic tooling, so its test declares its own fixture rather
# than reading a project configuration: a test that asserts against production
# config breaks whenever that config legitimately changes, and says nothing
# about the loader.
FIXTURE = """\
pipeline:
  name: snp_pipeline
normalization:
  enabled: true
matching:
  strategy: normalized_allele_aware
filters:
  min_qual: 0.0
runtime:
  log_level: INFO
"""


class ConfigLoaderTests(unittest.TestCase):
    def setUp(self) -> None:
        self._dir = tempfile.TemporaryDirectory()
        self.addCleanup(self._dir.cleanup)
        self.defaults_path = Path(self._dir.name) / "defaults.yaml"
        self.defaults_path.write_text(FIXTURE, encoding="utf-8")

    def test_loads_a_configuration_file(self) -> None:
        config = load_config(self.defaults_path)

        self.assertEqual(config["pipeline"]["name"], "snp_pipeline")
        self.assertTrue(config["normalization"]["enabled"])
        self.assertEqual(config["runtime"]["log_level"], "INFO")

    def test_applies_cli_overrides_with_dotted_paths(self) -> None:
        config = load_config(
            self.defaults_path,
            overrides={
                "runtime.log_level": "DEBUG",
                "filters.min_qual": 30.0,
                "matching.strategy": "allele_aware",
            },
        )

        self.assertEqual(config["runtime"]["log_level"], "DEBUG")
        self.assertEqual(config["filters"]["min_qual"], 30.0)
        self.assertEqual(config["matching"]["strategy"], "allele_aware")

    def test_rejects_unknown_override_path(self) -> None:
        with self.assertRaises(InputValidationError) as raised:
            load_config(
                self.defaults_path,
                overrides={"runtime.non_existing_key": "value"},
            )
        self.assertEqual(raised.exception.code, "CONFIG_OVERRIDE_UNKNOWN")

    def test_reports_missing_configuration_file(self) -> None:
        with self.assertRaises(InputValidationError) as raised:
            load_config(self.defaults_path.parent / "missing.yaml")

        self.assertEqual(raised.exception.code, "CONFIG_FILE_MISSING")

    def test_reports_invalid_yaml(self) -> None:
        invalid_path = self.defaults_path.parent / "invalid-test.yaml"
        try:
            invalid_path.write_text("runtime: [\n", encoding="utf-8")
            with self.assertRaises(InputValidationError) as raised:
                load_config(invalid_path)
        finally:
            invalid_path.unlink(missing_ok=True)

        self.assertEqual(raised.exception.code, "CONFIG_YAML_INVALID")


if __name__ == "__main__":
    unittest.main()
