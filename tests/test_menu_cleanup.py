"""Menu-only regression for v0.1.62; no legacy scripts are executed."""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.interface import menu


class MenuCleanupTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.project=Project(Path(self.temp.name),WorkflowConfig())

    def test_main_menu_removes_ten_only(self):
        output=io.StringIO()
        with patch.object(menu,'auto_prepare_project'),patch.object(menu,'print_header'), \
             patch.object(menu,'read_menu_choice',return_value='0'),contextlib.redirect_stdout(output):
            menu.main_menu(self.project,interactive_setup=False)
        text=output.getvalue()
        self.assertNotIn('Legacy Tools',text)
        for label in ('Bulk Workflow','Surface Slab Workflow','Adsorption Structure Generation',
                      'Surface Symmetry / Wallpaper Group','Cluster Workflow','VASP Job Management','Result Analysis'):
            self.assertIn(label,text)

    def test_result_entries_and_summary_dispatch(self):
        captured=[]
        with patch.object(menu,'run_loop',side_effect=lambda p,t,items,c:captured.extend(items)):
            menu.results_menu(self.project,None)
        self.assertEqual([i.code for i in captured],['01','05','07'])
        self.assertEqual(captured[1].label,'Analyze adsorption and surface energies')
        with patch.object(menu,'summarize_results',return_value={'count':1}) as summarize,patch.object(menu,'print_payload'):
            captured[0].action()
        summarize.assert_called_once_with(self.project)

    def test_legacy_implementation_and_resources_still_available(self):
        from surface_workflow.legacy import runtime_resource_root, LEGACY_SCRIPTS, inventory
        self.assertTrue(callable(menu.legacy_menu))
        root=runtime_resource_root()
        for key in ('surface_symmetry','adsorption_generate','cluster_generate'):
            self.assertTrue((root/LEGACY_SCRIPTS[key]).is_file())
        self.assertTrue(inventory(root))


if __name__=='__main__':unittest.main()
