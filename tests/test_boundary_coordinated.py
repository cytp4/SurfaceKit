"""Scoped 05/03 regressions; no external user data or VASP execution."""
import json
import math
from itertools import combinations
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.adsorption import generate_boundary_aware_adsorption
from surface_workflow.workflows.adsorption_boundary_batch import (
    parse_candidate_selection, boundary_candidate_sources, generate_boundary_adsorption_batch,
)
from surface_workflow.workflows.adsorption_coordinated import (
    maximal_feasible_subsets, _distances, _vectors, domain_patterns, edge_layouts,
)


class CoordinatedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from ase.build import fcc111
        from pymatgen.io.ase import AseAtomsAdaptor
        from pymatgen.io.vasp import Poscar
        from surface_workflow.workflows.surface_slip import surface_c3_triangle_boundary_candidates
        cls.temp=tempfile.TemporaryDirectory()
        cls.root=Path(cls.temp.name)
        slab=AseAtomsAdaptor.get_structure(fcc111('Au',size=(1,1,3),a=4.1567,vacuum=10))
        slab.make_supercell([[10,1,0],[-1,11,0],[0,0,1]])
        top=[i for i,s in enumerate(slab) if abs(s.coords[2]-max(slab.cart_coords[:,2]))<1e-6]
        center=min(top,key=lambda i:np.linalg.norm(slab[i].frac_coords[:2]-.5))+1
        cls.slab,cls.center=slab,center
        ensemble=surface_c3_triangle_boundary_candidates(slab,center_atom=center,size=8,
            orientation='down',delta_n_range=(-12,0),height_mode='planar')
        candidate=next(c for c in ensemble.candidates if c.delta_n==-9)
        cls.source=cls.root/'sources'/'candidate'
        cls.source.mkdir(parents=True)
        Poscar(candidate.structure,selective_dynamics=[[True,True,False]]*len(candidate.structure),
               sort_structure=False).write_file(cls.source/'POSCAR')
        (cls.source/'surface_slip_info.json').write_text(json.dumps(dict(candidate=candidate.as_dict(),
            output_layout='flat_constrained',registry_domain_analysis=ensemble.analysis)),encoding='utf-8')
        for symbol in ('Au','Te'):
            path=cls.root/'pots'/symbol/'POTCAR';path.parent.mkdir(parents=True)
            path.write_text(f'{symbol} POTCAR\nENMAX = 300.0; ENMIN = 200.0\n')
        cls.project=Project(cls.root,WorkflowConfig(potcar_root=cls.root/'pots',dry_run=True))
        cls.options=dict(adsorbate_element='Te',adsorption_mode='coordinated_r3',kspacing=.25)
        cls.preview=generate_boundary_aware_adsorption(cls.project,cls.source,preview_only=True,
            return_prepared_plan=True,**cls.options)

    @classmethod
    def tearDownClass(cls):cls.temp.cleanup()

    def test_selection_and_discovery(self):
        for text,want in [('1',[0]),('1,3-5 3',[0,2,3,4]),('2:4',[1,2,3]),('all',list(range(5)))]:
            self.assertEqual(parse_candidate_selection(text,5),want)
        for text in ('','0','6','3-1','all 1','x'):
            with self.assertRaises(ValueError):parse_candidate_selection(text,5)
        for path in (self.source,self.source/'surface_slip_info.json',self.source.parent):
            self.assertEqual(len(boundary_candidate_sources(self.project,path)),1)

    def test_all_inclusion_maximal_matches_bruteforce(self):
        from surface_workflow.workflows.adsorption_coordinated import _fingerprint
        slab=self.preview['_prepared_plan']['loaded']['structure']
        point=np.array([0.,0.,5.])
        a=[dict(cart_coord=point)]
        b=[dict(cart_coord=point+slab.lattice.matrix[0]-slab.lattice.matrix[1])]
        self.assertEqual(_fingerprint(slab,a),_fingerprint(slab,b))
        for n in range(1,9):
            compatible=lambda a,b:(a+b)%4!=0
            # Non-monotone validity: a pair may support each other.
            valid=lambda s:not s or len(s)>=2
            sets=[frozenset(s) for k in range(n+1) for s in combinations(range(n),k)
                  if all(compatible(a,b) for a,b in combinations(s,2)) and valid(s)]
            expected={s for s in sets if not any(s<t for t in sets)}
            self.assertEqual({frozenset(s) for s in maximal_feasible_subsets(n,compatible,valid)},expected)

    def test_geometry_phases_and_complete_domains(self):
        from surface_workflow.workflows.adsorption import _strict_c3_context
        plan=self.preview['_prepared_plan'];loaded=plan['loaded'];slab=loaded['structure']
        context=_strict_c3_context(slab,loaded['provenance'],loaded['metadata'])
        patterns={r:domain_patterns(slab,loaded['provenance'],context,r)
                  for r in ('shifted_interior','unshifted_interior')}
        self.assertGreater(self.preview['combination_count'],0)
        signatures=set()
        for combo in plan['combos']:
            key=tuple(sorted(tuple(np.round(s['cart_coord'],6)) for s in combo))
            self.assertNotIn(key,signatures);signatures.add(key)
            for r in patterns:
                subset=[s for s in combo if s['region']==r]
                if subset and subset[0]['domain_coverage']=='local_c3_related_r3':
                    self.assertEqual(len({tuple(s['local_sector_template_phase']) for s in subset}),1)
                    for sector in range(3):
                        sector_sites=[s for s in subset if s['local_sector_index']==sector]
                        self.assertLessEqual(len({tuple(s['template_phase']) for s in sector_sites}),1)
                    continue
                phases={tuple(s['template_phase']) for s in subset}
                self.assertEqual(len(phases),1)
                pattern=next(p for p in patterns[r] if tuple(p['phase']) in phases)
                self.assertEqual(len(subset),len(pattern['targets']))
                ds=_distances(slab,subset);np.fill_diagonal(ds,np.inf)
                self.assertGreaterEqual(ds.min(),math.sqrt(3)*context['d_nn_A']-1e-6)
            for s in combo:
                support=[i-1 for i in s['support_indices_1based']]
                if s['site_label']=='four_support':
                    self.assertEqual(len(support),4)
                    self.assertEqual(sum('shifted' in loaded['provenance'][i] and
                        'unshifted' not in loaded['provenance'][i] for i in support),2)
                self.assertLessEqual(s['bond_target_rms_error_A'],.15*s['target_bond_A'])
        layouts,_,_=edge_layouts(slab,loaded['provenance'],context)
        for layout in layouts:
            # Raw layout is C3-expanded and each edge advances three substrate sites.
            reps=layout['sites'][::3]
            if len(reps)>1:
                ds=np.linalg.norm(_vectors(slab,reps[0]['cart_coord'],[reps[1]['cart_coord']])[0])
                self.assertAlmostEqual(ds,3*context['d_nn_A'],places=6)

    def test_preview_reuse_batch_skip_full_packages(self):
        from pymatgen.io.vasp import Poscar
        sources=[self.root/'missing',self.source,self.source]
        preview=generate_boundary_adsorption_batch(self.project,sources,preview_only=True,large_output_threshold=1,**self.options)
        self.assertEqual(len(preview['sources']),2)
        self.assertEqual(preview['combination_count'],self.preview['combination_count'])
        self.assertFalse(Path(preview['output_dir']).exists())
        with patch('surface_workflow.workflows.adsorption_coordinated.coordinated_combinations',side_effect=AssertionError('searched twice')):
            result=generate_boundary_adsorption_batch(self.project,sources,prepared_batch=preview['_prepared_batch'],allow_large_output=True)
        self.assertEqual([r['status'] for r in result['results']],['skipped','created'])
        cases=list(Path(result['output_dir']).rglob('case_info.json'))
        self.assertEqual(len(cases),self.preview['combination_count'])
        source=Poscar.from_file(self.source/'POSCAR',check_for_potcar=False)
        for case in cases:
            directory=case.parent
            for name in ('POSCAR','INCAR','KPOINTS','POTCAR','adsorption.cif','adsorption.xyz','adsorption_top_view.png','top_view.png','periodic_top_view.png'):
                self.assertTrue((directory/name).exists(),name)
            output=Poscar.from_file(directory/'POSCAR',check_for_potcar=False)
            np.testing.assert_allclose(output.structure.cart_coords[:len(source.structure)],source.structure.cart_coords,atol=1e-8)
            np.testing.assert_array_equal(output.selective_dynamics[:len(source.structure)],source.selective_dynamics)
            self.assertTrue(np.all(output.selective_dynamics[len(source.structure):]))
            self.assertEqual(int((directory/'KPOINTS').read_text().splitlines()[3].split()[2]),1)
            self.assertIn('ISYM = 2',(directory/'INCAR').read_text())
        self.assertFalse(list(Path(result['output_dir']).rglob('vasp.lsf')))

    def test_threshold_and_all_failure_manifest(self):
        preview=generate_boundary_adsorption_batch(self.project,[self.source],preview_only=True,
            large_output_threshold=1,**self.options)
        self.assertTrue(preview['large_output_confirmation_required'])
        with self.assertRaisesRegex(ValueError,'allow_large_output'):
            generate_boundary_adsorption_batch(self.project,[],prepared_batch=preview['_prepared_batch'])
        self.assertFalse(Path(preview['output_dir']).exists())
        failed=generate_boundary_adsorption_batch(self.project,[self.root/'missing'],**self.options)
        self.assertTrue((Path(failed['output_dir'])/'batch_summary.csv').exists())
        self.assertFalse(list(Path(failed['output_dir']).rglob('POSCAR')))

    def test_height_scan_and_hard_collision_rejection(self):
        scan=generate_boundary_aware_adsorption(self.project,self.source,preview_only=True,
            height_sampling_policy='scan',return_prepared_plan=True,**self.options)
        self.assertGreater(scan['combination_count'],self.preview['combination_count'])
        self.assertEqual({s['height_variant'] for c in scan['_prepared_plan']['combos'] for s in c},
                         {'radius_scan_0.95','radius_scan_1.00','radius_scan_1.05'})
        for kwargs in (dict(min_adsorbate_distance_A=100),dict(bond_length_mode='manual_bond',manual_bond_A=.1)):
            result=generate_boundary_aware_adsorption(self.project,self.source,preview_only=True,**kwargs,**self.options)
            self.assertEqual(result['combination_count'],0)
            self.assertTrue(result['strict_c3_audit']['rejection_counts'])

    def test_manual_reference_fits_and_absent_sd(self):
        from pymatgen.io.vasp import Poscar
        from surface_workflow.workflows.adsorption_coordinated import fit_site
        plan=self.preview['_prepared_plan'];slab=plan['loaded']['structure']
        raw=next(s for s in plan['combos'][0] if s['site_label']=='four_support').copy()
        normal=np.cross(*slab.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
        point=np.array(raw['cart_coord']);point+=normal*(max(slab.cart_coords@normal)-point@normal)
        raw['cart_coord']=point.tolist()
        manual=fit_site(slab,raw,'Te','manual_bond',None,2.75,2)
        reference=fit_site(slab,raw,'Te','reference_bond',{'bond_mean_A':2.75},None,2)
        self.assertIsNotNone(manual);self.assertIsNotNone(reference)
        np.testing.assert_allclose(manual['cart_coord'],reference['cart_coord'])
        self.assertIsNotNone(fit_site(slab,raw,'Te','manual_height',None,None,1.6))
        directory=self.root/'nosd';directory.mkdir()
        Poscar(slab,sort_structure=False).write_file(directory/'POSCAR')
        (directory/'surface_slip_info.json').write_bytes((self.source/'surface_slip_info.json').read_bytes())
        # Poscar inherits a site property unless it is explicitly removed.
        clean=slab.copy()
        if 'selective_dynamics' in clean.site_properties:clean.remove_site_property('selective_dynamics')
        Poscar(clean,sort_structure=False).write_file(directory/'POSCAR')
        preview=generate_boundary_aware_adsorption(self.project,directory,preview_only=True,
            return_prepared_plan=True,**self.options)
        result=generate_boundary_aware_adsorption(self.project,directory,
            prepared_plan=preview['_prepared_plan'],output_root=self.root/'nosd_output',**self.options)
        for row in result['rows']:
            self.assertIsNone(Poscar.from_file(Path(row['workdir'])/'POSCAR',check_for_potcar=False).selective_dynamics)

    def test_sizes_orientations_report_valid_or_explicit_incompatible(self):
        from pymatgen.io.vasp import Poscar
        from surface_workflow.workflows.surface_slip import surface_c3_triangle_boundary_candidates
        for size in (6,7,8,9):
            for orientation in ('up','down'):
                with self.subTest(size=size,orientation=orientation):
                    ensemble=surface_c3_triangle_boundary_candidates(self.slab,center_atom=self.center,
                        size=size,orientation=orientation,delta_n_range=(-18,0),height_mode='planar')
                    candidate=ensemble.candidates[0]
                    directory=self.root/f'n{size}_{orientation}';directory.mkdir()
                    Poscar(candidate.structure,sort_structure=False).write_file(directory/'POSCAR')
                    (directory/'surface_slip_info.json').write_text(json.dumps(dict(candidate=candidate.as_dict(),
                        registry_domain_analysis=ensemble.analysis,output_layout='flat_constrained')),encoding='utf-8')
                    result=generate_boundary_aware_adsorption(self.project,directory,preview_only=True,**self.options)
                    audit=result['strict_c3_audit']
                    if result['combination_count']:
                        self.assertTrue(all(s['final_adsorbate_c3_residual_A']<1e-5 for s in audit['combination_scores']))
                    else:self.assertTrue(audit['rejection_counts'])

    def test_coordinated_menu_shared_settings_and_cancel(self):
        from surface_workflow.interface import menu
        captured=[]
        with patch.object(menu,'run_loop',side_effect=lambda p,t,items,c:captured.extend(items)):
            menu.adsorption_menu(self.project,None)
        action=next(i.action for i in captured if i.code=='03')
        choices=iter(['manual','coordinated_r3','radius_scan','recommended'])
        texts=iter([str(self.source.parent),'all','Te','auto',str(self.root/'menu_output')])
        with patch.object(menu,'ask_choice',side_effect=lambda *a,**k:next(choices)), \
             patch.object(menu,'ask_text',side_effect=lambda *a,**k:next(texts)), \
             patch.object(menu,'ask_yes_no',return_value=False), \
             patch.object(menu,'ask_int',return_value=100), \
             patch.object(menu,'ask_surface_kspacing',return_value=.25), \
             patch('builtins.print'):
            action()
        self.assertFalse((self.root/'menu_output').exists())

    def test_local_r3_disjoint_support_family_and_retained_global(self):
        plan=self.preview['_prepared_plan'];slab=plan['loaded']['structure']
        audit=self.preview['strict_c3_audit']
        self.assertEqual(audit['candidate_family_counts']['global_single_phase'],6)
        self.assertGreater(audit['candidate_family_counts']['local_r3_disjoint_support'],0)
        for targets,score in zip(plan['combos'],audit['combination_scores']):
            if score['candidate_family']!='local_r3_disjoint_support':continue
            supports=[i for s in targets for i in s['support_indices_1based']]
            self.assertEqual(len(supports),len(set(supports)))
            for left,right in score['skipped_support_pairs_1based']:
                for index,region in ((left,'shifted_interior'),(right,'unshifted_interior')):
                    self.assertTrue(any(index in s['support_indices_1based'] and s['region']==region for s in targets))
            self.assertLess(score['final_adsorbate_c3_residual_A'],1e-5)
            self.assertFalse(score['support_sharing_allowed'])
            top=[i for i,l in enumerate(plan['loaded']['provenance']) if l!='deeper_layer']
            for site in targets:
                distances=np.linalg.norm(_vectors(slab,site['cart_coord'],slab.cart_coords[top]),axis=1)
                effective={top[k]+1 for k,d in enumerate(distances) if d<=1.2*site['target_bond_A']}
                self.assertEqual(effective,set(site['support_indices_1based']))

    def test_original_global_occupancies_unchanged(self):
        import types,zipfile
        archive=Path(__file__).resolve().parents[1]/'releases/surfacekit-linux-deploy-20260925-simatkit-v0.1.58.zip'
        if not archive.exists():self.skipTest('Historical release not present')
        old=types.ModuleType('surface_workflow.workflows.baseline_coordinated')
        old.__package__='surface_workflow.workflows'
        with zipfile.ZipFile(archive) as z:exec(z.read('surfacekit/surface_workflow/workflows/adsorption_coordinated.py'),old.__dict__)
        loaded=self.preview['_prepared_plan']['loaded']
        combos,_=old.coordinated_combinations(loaded['structure'],loaded['provenance'],loaded['metadata'],
            'Te','radius_scan',None,None,2,None,'recommended')
        from surface_workflow.workflows.adsorption_coordinated import _fingerprint
        old_keys={_fingerprint(loaded['structure'],c) for c in combos}
        new_keys={_fingerprint(loaded['structure'],c) for c,s in zip(self.preview['_prepared_plan']['combos'],
            self.preview['strict_c3_audit']['combination_scores']) if s['candidate_family']=='global_single_phase'}
        self.assertEqual(old_keys,new_keys)

    def test_user_0925_five_sources_read_only(self):
        root=Path('D:/work/2026/xyz/0925')
        if not root.exists():self.skipTest('User regression directory not available')
        counts=[]
        for n,number in ((8,1),(8,6),(9,1),(9,2),(9,10)):
            directory=next(root.glob(f'triangle_n{n}*/candidate_{number:03d}_*'))
            before=(directory/'POSCAR').read_bytes()
            result=generate_boundary_aware_adsorption(self.project,directory,preview_only=True,**self.options)
            self.assertEqual(before,(directory/'POSCAR').read_bytes())
            self.assertGreater(result['strict_c3_audit']['candidate_family_counts'].get('local_r3_disjoint_support',0),0)
            counts.append(result['combination_count'])
        self.assertEqual(counts,[24,20,4,4,3])


if __name__=='__main__':unittest.main()
