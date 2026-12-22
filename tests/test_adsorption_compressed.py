"""05/04 adapter and the shared adsorption paths it changes, no job execution."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from ase.build import fcc111
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Poscar

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.adsorption import DomainAdsorptionRecipe as Recipe, _strict_c3_context
from surface_workflow.workflows.adsorption_compressed import (
    INFO, load_compressed_source, compressed_candidate_sources,
    generate_compressed_boundary_adsorption as generate, generate_compressed_adsorption_batch as batch,
)


class CompressedAdsorptionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from surface_workflow.workflows.surface_triangle_contraction import surface_c3_triangle_contraction_candidates
        cls.temp=tempfile.TemporaryDirectory(); cls.root=Path(cls.temp.name)
        slab=AseAtomsAdaptor.get_structure(fcc111('Au',size=(1,1,3),a=4.1567,vacuum=10))
        slab.make_supercell([[10,1,0],[-1,11,0],[0,0,1]])
        top=[i for i,s in enumerate(slab) if abs(s.coords[2]-max(slab.cart_coords[:,2]))<1e-6]
        center=min(top,key=lambda i:np.linalg.norm(slab[i].frac_coords[:2]-.5))+1
        ensemble=surface_c3_triangle_contraction_candidates(slab,center_atom=center,edge_atom_count=8,
                    compression_fractions=(.02,),translation_branch='auto')
        candidate=ensemble.accepted[0]
        cls.source=cls.root/'generated/surface_triangle_contraction/pair/candidate_0001'
        cls.source.mkdir(parents=True)
        cls.data=dict(status='accepted_geometry_seed',candidate=candidate.as_dict(),analysis=ensemble.analysis)
        (cls.source/INFO).write_text(json.dumps(cls.data),encoding='utf-8')
        flags=[[True,True,False] if i in {j-1 for d in candidate.metrics['domains'] for j in d['output_indices_1based']}
               else [False,False,False] for i in range(len(candidate.structure))]
        Poscar(candidate.structure,selective_dynamics=flags,sort_structure=False).write_file(cls.source/'POSCAR')
        for symbol in ('Au','Te'):
            path=cls.root/'pots'/symbol/'POTCAR';path.parent.mkdir(parents=True)
            path.write_text(f'{symbol} POTCAR\nENMAX = 300.0; ENMIN = 200.0\n')
        cls.project=Project(cls.root,WorkflowConfig(potcar_root=cls.root/'pots',dry_run=True))
        cls.options=dict(adsorbate_element='Te',adsorption_mode='coordinated_r3',kspacing=.25)
        cls.preview=generate(cls.project,cls.source,preview_only=True,return_prepared_plan=True,**cls.options)

    @classmethod
    def tearDownClass(cls): cls.temp.cleanup()

    def test_source_discovery_manual_and_default(self):
        for source in (None,self.source,self.source/INFO,self.source.parent):
            records=compressed_candidate_sources(self.project,source)
            self.assertEqual(len(records),1)
            self.assertEqual(Path(records[0]['workdir']),self.source)
        from surface_workflow.workflows.adsorption_boundary_batch import parse_candidate_selection
        self.assertEqual(parse_candidate_selection('1,3-5 3',5),[0,2,3,4])
        self.assertEqual(parse_candidate_selection('all',2),[0,1])

    def test_compressed_lattice_and_domain_phases(self):
        loaded=load_compressed_source(self.project,self.source); g=loaded['geometry']
        self.assertAlmostEqual(g.audit[0]['nearest_neighbor_A'],self.data['analysis']['d_nn_A']*.98)
        context=_strict_c3_context(loaded['structure'],loaded['provenance'],loaded['metadata'])
        for region in ('shifted_interior','unshifted_interior'):
            patterns=g.domain_patterns(context,region)
            self.assertTrue(patterns)
            for pattern in patterns:
                self.assertEqual(len({tuple(s['template_phase']) for s in pattern['targets']}),1)
                for site in pattern['targets']:
                    self.assertEqual(len(site['support_indices_1based']),3)
                    self.assertLess(site['template_lattice_residual_A'],1e-5)

    def test_regional_compressed_r3_and_boundary(self):
        # Classifying fcc/hcp still refers to the actual unchanged lower layers;
        # not every classification has an allowed C3-compatible r3 phase.
        results=[]
        for label in ('fcc_hollow','hcp_hollow'):
            try:
                result=generate(self.project,self.source,adsorbate_element='Te',
                    shifted_recipe=Recipe(label,'sqrt3xsqrt3_R30',3),preview_only=True)
                results.append(result)
            except ValueError: pass
        self.assertTrue(any(r['combination_count'] for r in results))
        r=generate(self.project,self.source,adsorbate_element='Te',boundary_adsorbate_count=3,
                   boundary_height_mode='outward',preview_only=True)
        self.assertGreater(r['combination_count'],0)

    def test_coordinated_full_search_and_c3(self):
        p=self.preview; self.assertGreater(p['combination_count'],0)
        audit=p['strict_c3_audit']
        self.assertIn('local_r3_disjoint_support',audit['candidate_family_counts'])
        for combo,score in zip(p['_prepared_plan']['combos'],audit['combination_scores']):
            self.assertLess(score['final_adsorbate_c3_residual_A'],1e-5)
            self.assertTrue(all(len(ids)==4 for ids in score['four_support_indices_1based']))
            if score['candidate_family']=='local_r3_disjoint_support':
                supports=[i for s in combo for i in s['support_indices_1based']]
                self.assertEqual(len(set(supports)),len(supports))

    def test_write_prepared_no_search_coordinates_sd_png_vasp(self):
        plan=copy.deepcopy(self.preview['_prepared_plan'])
        plan['combos']=plan['combos'][:1]
        plan['strict_audit']['combination_scores']=plan['strict_audit']['combination_scores'][:1]
        with patch('surface_workflow.workflows.adsorption_coordinated.coordinated_combinations',side_effect=AssertionError('searched twice')):
            result=generate(self.project,self.source,prepared_plan=plan,output_root=self.root/'written',**self.options)
        directory=Path(result['rows'][0]['workdir'])
        for name in ('POSCAR','INCAR','KPOINTS','POTCAR','top_view.png','periodic_top_view.png','case_info.json'):
            self.assertTrue((directory/name).is_file(),name)
        original=Poscar.from_file(self.source/'POSCAR',check_for_potcar=False)
        output=Poscar.from_file(directory/'POSCAR',check_for_potcar=False)
        np.testing.assert_allclose(output.structure.cart_coords[:len(original.structure)],original.structure.cart_coords,atol=1e-10)
        np.testing.assert_equal(output.selective_dynamics[:len(original.structure)],original.selective_dynamics)
        self.assertTrue(np.all(output.selective_dynamics[len(original.structure):]))
        self.assertFalse((directory/'vasp.lsf').exists())
        self.assertEqual((directory/'KPOINTS').read_text().splitlines()[3].split()[2],'1')
        info=json.loads((directory/'case_info.json').read_text())
        self.assertIn('compressed_domain_audit',info['strict_c3_audit'])

    def test_diagnostic_rejected_batch_keeps_other_sources(self):
        bad=self.root/'bad';bad.mkdir(exist_ok=True)
        data=copy.deepcopy(self.data);data['status']='DIAGNOSTIC_FAILED_NOT_VASP_READY'
        (bad/INFO).write_text(json.dumps(data))
        self.assertEqual(compressed_candidate_sources(self.project,bad),[])
        preview=batch(self.project,[bad,self.source,self.source],preview_only=True,**self.options)
        self.assertEqual(len(preview['sources']),2)
        self.assertIn('error',preview['sources'][0])
        self.assertEqual(preview['combination_count'],self.preview['combination_count'])

    def test_moved_poscar_and_non_audited_source_rejected(self):
        changed=self.root/'changed';changed.mkdir(exist_ok=True)
        (changed/INFO).write_text(json.dumps(self.data))
        slab=Poscar.from_file(self.source/'POSCAR',check_for_potcar=False).structure
        slab.translate_sites([self.data['candidate']['metrics']['domains'][0]['output_indices_1based'][0]-1],[.02,0,0],frac_coords=False)
        Poscar(slab).write_file(changed/'POSCAR')
        with self.assertRaisesRegex(ValueError,'no longer matches'):load_compressed_source(self.project,changed)
        with self.assertRaisesRegex(ValueError,'audited POSCAR'):generate(self.project,self.source,source_structure_policy='auto_relaxed')

    def test_menu_new_four_and_original_three(self):
        import inspect
        from surface_workflow.interface.menu import adsorption_menu
        code=inspect.getsource(adsorption_menu)
        self.assertIn('MenuItem("04", "Boundary-aware adsorption on compressed triangles"',code)
        self.assertIn('MenuItem("03", "Boundary-aware adsorption on registry-slip slab", boundary_aware_adsorption)',code)

    def test_menu_four_shared_settings_and_cancel(self):
        from surface_workflow.interface import menu
        captured=[]
        with patch.object(menu,'run_loop',side_effect=lambda p,t,items,c:captured.extend(items)):
            menu.adsorption_menu(self.project,None)
        action=next(i.action for i in captured if i.code=='04')
        choices=iter(['manual','coordinated_r3','radius_scan','recommended','all'])
        texts=iter([str(self.source.parent),'all','Te','auto',str(self.root/'cancelled'),'all'])
        with patch.object(menu,'ask_choice',side_effect=lambda *a,**k:next(choices)), \
             patch.object(menu,'ask_text',side_effect=lambda *a,**k:next(texts)), \
             patch.object(menu,'ask_yes_no',return_value=False), \
             patch.object(menu,'ask_int',return_value=100), \
             patch.object(menu,'ask_surface_kspacing',return_value=.25),patch('builtins.print'):
            action()
        self.assertFalse((self.root/'cancelled').exists())

    def test_batch_prepared_dispatch_and_threshold(self):
        preview=batch(self.project,[self.source],preview_only=True,large_output_threshold=1,**self.options)
        self.assertTrue(preview['large_output_confirmation_required'])
        with self.assertRaisesRegex(ValueError,'allow_large_output'):
            batch(self.project,[],prepared_batch=preview['_prepared_batch'])
        # Verify wrapper dispatch on write without producing a second full VASP
        # batch; real package writing is independently tested above.
        with patch('surface_workflow.workflows.adsorption_compressed.generate_compressed_boundary_adsorption',
                   return_value={'rows':[], 'summary_csv':'test.csv'}) as writer:
            batch(self.project,[],prepared_batch=preview['_prepared_batch'],allow_large_output=True)
        self.assertEqual(writer.call_count,1)
        self.assertIs(writer.call_args.kwargs['prepared_plan'],preview['_prepared_batch']['entries'][0]['prepared_plan'])

    def test_filtered_batch_writes_only_selected_without_search(self):
        from surface_workflow.workflows.adsorption_compressed_filter import output_filter_inventory, filter_compressed_preview
        preview=batch(self.project,[self.source],preview_only=True,**self.options)
        count=min(output_filter_inventory(preview)['counts'])
        selected=filter_compressed_preview(preview,str(count),'all')
        expected=selected['combination_count']
        with patch('surface_workflow.workflows.adsorption_coordinated.coordinated_combinations',side_effect=AssertionError('searched twice')):
            result=batch(self.project,[],prepared_batch=selected['_prepared_batch'],allow_large_output=True)
        cases=list(Path(result['output_dir']).rglob('case_info.json'))
        self.assertEqual(len(cases),expected)
        for path in cases:
            info=json.loads(path.read_text())
            self.assertEqual(info['adsorbate_count'],count)
            self.assertEqual(info['adsorption_geometry_score']['output_filter_audit']['selected_adsorbate_counts'],[count])

    def test_regional_absent_sd_preserved(self):
        no_sd=self.root/'no_sd';no_sd.mkdir()
        slab=Poscar.from_file(self.source/'POSCAR',check_for_potcar=False).structure
        slab.remove_site_property('selective_dynamics')
        Poscar(slab).write_file(no_sd/'POSCAR'); (no_sd/INFO).write_text(json.dumps(self.data))
        options=dict(adsorbate_element='Te',shifted_recipe=Recipe('top','one_c3_orbit',3),kspacing=.25)
        p=generate(self.project,no_sd,preview_only=True,return_prepared_plan=True,**options)
        plan=p['_prepared_plan'];plan['combos']=plan['combos'][:1]
        plan['strict_audit']['combination_scores']=plan['strict_audit']['combination_scores'][:1]
        result=generate(self.project,no_sd,prepared_plan=plan,output_root=self.root/'no_sd_out',**options)
        out=Poscar.from_file(Path(result['rows'][0]['workdir'])/'POSCAR',check_for_potcar=False)
        self.assertIsNone(out.selective_dynamics)


if __name__=='__main__': unittest.main()
