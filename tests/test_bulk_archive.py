import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp import Poscar
from surface_workflow.project import Project
from surface_workflow.config import WorkflowConfig
from surface_workflow.workflows.bulk_archive import calculation_encut, archive_bulk_calculation
from surface_workflow.workflows.bulk import export_optimized_bulk_to_inputs


class BulkArchiveTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name);self.scan=self.root/'scan';self.case=self.scan/'a_1.0'
        self.case.mkdir(parents=True);self.structure=Structure(Lattice.cubic(3.6),['Cu'],[[0,0,0]])
        Poscar(self.structure).write_file(self.case/'POSCAR')
        (self.case/'INCAR').write_text('ENCUT = 400 # comment\n')
        (self.case/'OUTCAR').write_text(' ENCUT = 520.0 eV\n')
        (self.case/'CONTCAR').write_bytes((self.case/'POSCAR').read_bytes())
        (self.case/'nested').mkdir();(self.case/'nested'/'WAVECAR').write_bytes(b'\x00binary\x01')
        for name in ('energy_vs_volume.png','energy_vs_volume.pdf'):(self.scan/name).write_bytes(name.encode())
        self.project=Project(self.root,WorkflowConfig())
        self.analysis=dict(source='cached',analyses=[dict(root=str(self.scan),results=[dict(
            status='CONVERGED',energy=-3.,workdir=str(self.case),metrics={'volume':self.structure.volume})])])

    def test_encut_outcar_priority_incar_fallback_comments(self):
        record=calculation_encut(self.case)
        self.assertEqual(record['value_eV'],520);self.assertTrue(record['warnings'])
        (self.case/'OUTCAR').write_text('no cutoff\n')
        (self.case/'INCAR').write_text('# ENCUT=1\nENCUT=4.0D2; PREC=Accurate ! ENCUT=2\nENCUT=450\n')
        self.assertEqual(calculation_encut(self.case)['value_eV'],450)

    def test_whole_tree_default_home_label_plots_and_no_overwrite(self):
        with patch('pathlib.Path.home',return_value=self.root/'home'):
            first=archive_bulk_calculation(self.case,self.scan,self.structure)
            second=archive_bulk_calculation(self.case,self.scan,self.structure)
        directory=Path(first['archive_dir'])
        self.assertEqual(directory.name,'ENCUT_520')
        self.assertEqual(directory.parent.name,'Cu_Pm-3m221_primitive_conventional')
        self.assertEqual(directory.parent.parent,self.root/'home/surfacekit_data/opt_bulk')
        self.assertEqual(Path(second['archive_dir']).name,'ENCUT_520_run2')
        for path in self.case.rglob('*'):
            if path.is_file():self.assertEqual(path.read_bytes(),(directory/path.relative_to(self.case)).read_bytes())
        for name,target in first['plots'].items():
            self.assertEqual(Path(target).parent,directory.parent)
            self.assertEqual(Path(target).read_bytes(),(self.scan/name).read_bytes())

    def test_conflicting_plots_kept(self):
        first=archive_bulk_calculation(self.case,self.scan,self.structure,archive_root=self.root/'lib')
        (self.scan/'energy_vs_volume.png').write_bytes(b'changed plot')
        second=archive_bulk_calculation(self.case,self.scan,self.structure,archive_root=self.root/'lib')
        self.assertNotEqual(first['plots']['energy_vs_volume.png'],second['plots']['energy_vs_volume.png'])
        self.assertEqual(Path(first['plots']['energy_vs_volume.png']).read_bytes(),b'energy_vs_volume.png')

    def test_missing_encut_and_nested_destination(self):
        with self.assertRaisesRegex(ValueError,'inside its source'):
            archive_bulk_calculation(self.case,self.scan,self.structure,archive_root=self.case/'archive')
        (self.case/'INCAR').write_text('ENCUT=-1\n');(self.case/'OUTCAR').write_text('')
        with self.assertRaisesRegex(ValueError,'No positive ENCUT'):calculation_encut(self.case)

    def test_missing_plots_reported_not_invented(self):
        result=archive_bulk_calculation(self.case,self.root/'absent',self.structure,archive_root=self.root/'lib')
        self.assertEqual(len(result['missing_plots']),2)
        self.assertTrue(Path(result['archive_dir']).is_dir())

    def test_export_compatibility_archive_opt_in_and_manifest(self):
        with patch('surface_workflow.workflows.bulk.load_or_analyze_bulk_scan_results',return_value=self.analysis):
            with patch('surface_workflow.workflows.bulk_archive.archive_bulk_calculation') as archive:
                result=export_optimized_bulk_to_inputs(self.project,prefer='best_calculated')
                archive.assert_not_called()
            result=export_optimized_bulk_to_inputs(self.project,prefer='best_calculated',archive_to_library=True,
                                                  archive_root=self.root/'lib')
        row=result['outputs'][0];self.assertEqual(row['library_archive']['status'],'archived')
        manifest=json.loads(Path(row['manifest']).read_text())
        self.assertEqual(manifest['library_archive']['archive_dir'],row['library_archive']['archive_dir'])

    def test_archive_failure_does_not_break_inputs_export(self):
        with patch('surface_workflow.workflows.bulk.load_or_analyze_bulk_scan_results',return_value=self.analysis), \
             patch('surface_workflow.workflows.bulk_archive.archive_bulk_calculation',side_effect=PermissionError('archive denied')):
            result=export_optimized_bulk_to_inputs(self.project,prefer='best_calculated',archive_to_library=True)
        row=result['outputs'][0];self.assertTrue(Path(row['poscar']).exists())
        self.assertEqual(row['library_archive']['status'],'failed')

    def test_keep_existing_export_preserves_original_manifest_and_reports_actual_cell(self):
        first_structure = self.structure.copy()
        first_structure.scale_lattice(self.structure.volume * 1.1)
        fitted = (first_structure, {'a': 1.03}, 'eos_fitted', {})
        with patch('surface_workflow.workflows.bulk.load_or_analyze_bulk_scan_results', return_value=self.analysis), \
             patch('surface_workflow.workflows.bulk._analysis_fitted_structure', return_value=fitted):
            first = export_optimized_bulk_to_inputs(self.project)['outputs'][0]
            manifest = Path(first['manifest']).read_bytes()
            retained = export_optimized_bulk_to_inputs(self.project, prefer='best_calculated', overwrite=False)['outputs'][0]
        self.assertEqual(retained['status'], 'skipped_existing')
        self.assertEqual(retained['method'], 'eos_fitted')
        self.assertAlmostEqual(retained['structure_info']['volume'], first_structure.volume)
        self.assertEqual(Path(retained['manifest']).read_bytes(), manifest)

    def test_fitted_prediction_not_written_into_calculated_archive(self):
        fitted=self.structure.copy();fitted.scale_lattice(fitted.volume*1.1)
        with patch('surface_workflow.workflows.bulk.load_or_analyze_bulk_scan_results',return_value=self.analysis), \
             patch('surface_workflow.workflows.bulk._analysis_fitted_structure',return_value=(fitted,{'a':1.03},'eos_fitted',{})):
            result=export_optimized_bulk_to_inputs(self.project,archive_to_library=True,archive_root=self.root/'lib')
        row=result['outputs'][0]
        self.assertAlmostEqual(Structure.from_file(row['poscar']).volume,fitted.volume)
        self.assertEqual((Path(row['library_archive']['archive_dir'])/'POSCAR').read_bytes(),(self.case/'POSCAR').read_bytes())
        self.assertTrue(any('fitted prediction' in w for w in row['library_archive']['warnings']))


if __name__=='__main__':unittest.main()
