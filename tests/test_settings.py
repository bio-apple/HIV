import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from hiv_assemble.options import AnalysisOptions
from hiv_assemble.settings import save_analysis_params, save_settings


class SaveAnalysisParamsTests(unittest.TestCase):
    def test_save_analysis_params_keeps_output_and_batch_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "settings.json"
            with patch("hiv_assemble.settings.settings_path", return_value=path):
                save_settings("/input", "/output", AnalysisOptions(max_unique=20000), batch_name="batch-a")
                save_analysis_params(AnalysisOptions(max_unique=1234, min_cluster_count=8))
                payload = json.loads(path.read_text(encoding="utf-8"))

        self.assertEqual(payload["input_dir"], "/input")
        self.assertEqual(payload["output_dir"], "/output")
        self.assertEqual(payload["batch_name"], "batch-a")
        self.assertEqual(payload["max_unique"], 1234)
        self.assertEqual(payload["min_cluster_count"], 8)
