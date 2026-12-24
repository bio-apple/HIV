import unittest

from hiv_assemble.gui import header_status_text, pair_status_text
from hiv_assemble.input_dialog import _macos_open_panel_script


class GuiHelperTests(unittest.TestCase):
    def test_pair_status_text_uses_chinese_labels(self):
        self.assertEqual(pair_status_text("PASS"), "通过")
        self.assertEqual(pair_status_text("WARNING"), "警告")
        self.assertEqual(pair_status_text("ERROR"), "错误")

    def test_header_status_text(self):
        self.assertEqual(header_status_text("idle"), "就绪")
        self.assertEqual(header_status_text("running"), "运行中")
        self.assertEqual(header_status_text("ok"), "完成")
        self.assertEqual(header_status_text("error"), "失败")

    def test_macos_open_panel_script_orders_dialog_front(self):
        script = _macos_open_panel_script(
            choose_files=True,
            choose_directories=True,
            multiple=True,
            message="选择一个输入文件夹，或一组 FASTQ 文件",
        )
        self.assertIn("activateIgnoringOtherApps(true)", script)
        self.assertIn("NSModalPanelWindowLevel", script)
        self.assertIn("makeKeyAndOrderFront(null)", script)
