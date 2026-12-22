"""09->05 external-library and material-folder regression tests."""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from test_binary_surface_thermodynamics import BinarySurfaceTests
from surface_workflow.interface.menu import MenuContext, resolve_menu_path
from surface_workflow.interface import surface_thermodynamics_menu as menu


class SurfaceReferencePathsTests(unittest.TestCase):
    setUp = BinarySurfaceTests.setUp
    write = BinarySurfaceTests.write

    def test_external_absolute_relative_and_home_paths(self):
        context = MenuContext(self.root / "project", self.root / "project")
        self.assertEqual(menu.resolve_reference_path(context, str(self.a)), self.a.resolve())
        self.assertEqual(menu.resolve_reference_path(context, "../library"), (self.root/"library").resolve())
        with patch("pathlib.Path.home", return_value=self.root), patch("pathlib.Path.expanduser", return_value=self.root/"library"):
            self.assertEqual(menu.resolve_reference_path(context, "~/library"), self.root/"library")
        with self.assertRaisesRegex(ValueError,"outside project"):
            resolve_menu_path(context, str(self.a))  # global menu policy must NOT change

    def test_user_material_names_and_shared_encut(self):
        au = self.write("external/Au_Fm-3m225_primitive/ENCUT_500", {"Au":1}, -4)
        self.write("external/Au_Fm-3m225_primitive/ENCUT_600", {"Au":1}, -4.1,600)
        self.write("external/Te_P3121152_primitive_conventional/ENCUT_500", {"Te":3}, -9)
        self.write("external/Te2Au_C2m12_primitive/ENCUT_500", {"Te":4,"Au":2}, -22)
        context = MenuContext(self.root/"project",self.root/"project")
        pools=[]
        for elements in (("Au",),("Te",),("Au","Te")):
            with patch.object(menu,"ask_text",return_value=str(self.root/"external")), contextlib.redirect_stdout(io.StringIO()) as out:
                pools.append(menu.discover_reference_records(context,"bulk",self.root,elements,material_library=True))
            self.assertIn("Matching material folders",out.getvalue())
        self.assertEqual(menu.common_encuts(pools),[500])
        self.assertIn(str(au),[r["workdir"] for r in pools[0]])
        self.assertEqual(pools[2][0]["composition"],{"Au":2,"Te":4})

    def test_unknown_names_fall_back_to_actual_structure(self):
        path = self.write("custom/unknown/job",{"Au":1},-4)
        context = MenuContext(self.root/"project",self.root)
        with patch.object(menu,"ask_text",return_value=str(self.root/"custom")),contextlib.redirect_stdout(io.StringIO()):
            records=menu.discover_reference_records(context,"Au",self.root,["Au"],material_library=True)
        self.assertEqual([r["workdir"] for r in records],[str(path)])

    def test_mislabeled_folder_never_overrides_composition(self):
        self.write("wrong/Au_Fm-3m225_primitive/ENCUT_500",{"Te":1},-3)
        with patch.object(menu,"ask_text",side_effect=[str(self.root/"wrong"),"0"]),contextlib.redirect_stdout(io.StringIO()) as out:
            records=menu.discover_reference_records(MenuContext(self.root,self.root),"Au",self.root,["Au"],material_library=True)
        self.assertEqual(records,[])
        self.assertIn("1 Au_Fm",out.getvalue())

    def test_empty_root_lists_folders_and_accepts_new_external_path(self):
        (self.root/"empty/custom_material").mkdir(parents=True)
        with patch.object(menu,"ask_text",side_effect=[str(self.root/"empty"),str(self.a)]),contextlib.redirect_stdout(io.StringIO()) as out:
            records=menu.discover_reference_records(MenuContext(self.root/"project",self.root),"Cu",self.root,["Cu"],material_library=True)
        self.assertEqual(records[0]["workdir"],str(self.a))
        self.assertIn("custom_material",out.getvalue())

    def test_folder_number_then_new_path_and_cancel(self):
        (self.root/"empty/child").mkdir(parents=True)
        with patch.object(menu,"ask_text",side_effect=[str(self.root/"empty"),"1",str(self.b)]),contextlib.redirect_stdout(io.StringIO()):
            records=menu.discover_reference_records(MenuContext(self.root,self.root),"Te",self.root,["Te"])
        self.assertEqual(records[0]["workdir"],str(self.b))
        with patch.object(menu,"ask_text",side_effect=[str(self.root/"missing"),"0"]),contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(menu.discover_reference_records(MenuContext(self.root,self.root),"Te",self.root,["Te"]),[])


if __name__ == "__main__":
    unittest.main()
