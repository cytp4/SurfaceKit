"""Regression tests restricted to Surface 04/06."""
import contextlib
import copy
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from pymatgen.io.vasp import Poscar

from surface_workflow.config import WorkflowConfig
from surface_workflow.project import Project
from surface_workflow.workflows.surface_triangle_contraction import (
    surface_c3_triangle_contraction_candidates as search,
    generate_surface_c3_triangle_contraction as generate,
)
from surface_workflow.workflows.surface_triangle_channels import triangle_grid
from surface_workflow.workflows.surface_triangle_flexible import (
    row_patterns, vertex_orbits, rotate_index, decorated_grid, connected,
    geometry_key, audit_flexible,
)


class FlexibleTriangleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture=Path(__file__).resolve().parents[1]/'0921-test/POSCAR'
        cls.source=Poscar.from_file(cls.fixture).structure
        cls.options=dict(center_atom=111,edge_atom_count=8,construction_mode='flexible_triangle_channels',
            compression_fractions=(.02,),translation_branch=1,outer_edge_atom_count=8,
            max_decoration_trials=400,max_output_structures=50)
        cls.ensemble=search(cls.source,**cls.options)

    def audit(self, candidate, structure=None, decoration=None, limits=None):
        e=self.ensemble; m=candidate.metrics;a=e.analysis
        grids=[]
        for d,sign in zip(m['domains'],(1,-1)):
            base=triangle_grid(d['edge_atom_count'],np.array(d['center_cart_A']),np.array(a['basis_u_cart_A']),
                np.array(a['basis_v_cart_A']),sign,d['common_scale'])
            extra={tuple(p) for p in d['integer_grid_indices']}-set(base['indices'])
            grids.append(decorated_grid(base,extra,np.array(a['basis_u_cart_A']),np.array(a['basis_v_cart_A'])))
        ids=[i-1 for d in m['domains'] for i in d['output_indices_1based']]
        return audit_flexible(self.source,structure or candidate.structure,candidate.original_to_output_index_1based,
            ids,[i-1 for i in a['top_indices_1based']],[i-1 for i in a['second_indices_1based']],grids,
            np.array(m['domains'][0]['center_cart_A']),a['d_nn_A'],(.9,1.1),
            decoration if decoration is not None else m['decoration'],limits or e.parameters)

    def test_row_lengths_offsets_and_c3(self):
        patterns=row_patterns(8,'1,3,9')
        self.assertEqual(patterns[0][1]['length'],0)
        self.assertEqual({d['length'] for _,d in patterns},{0,1,3,9})
        self.assertEqual({d['offset'] for _,d in patterns if d['length']==3},set(range(7)))
        for sites,d in patterns:
            self.assertEqual({rotate_index(p,8) for p in sites},set(sites))
            self.assertEqual(len(sites),3*d['length'])
        with self.assertRaises(ValueError): row_patterns(8,'-1')

    def test_predeclared_vertex_pool_and_connection(self):
        pool=vertex_orbits(8)
        self.assertTrue(pool)
        for o in pool:
            self.assertEqual(len(o),3)
            self.assertEqual({rotate_index(p,8) for p in o},set(o))
        core={(i,j) for i in range(8) for j in range(8-i)}
        self.assertTrue(any(connected(o,core) for o in pool))
        self.assertFalse(connected({(50,50)},core))

    def test_multiple_real_arrangements_and_independent_audit(self):
        e=self.ensemble
        self.assertGreater(len(e.accepted),1)
        self.assertTrue(any(c.metrics['decoration']['edge_row']['length']>0 for c in e.accepted))
        self.assertTrue(any(c.metrics['decoration']['corner_orbits'] for c in e.accepted))
        keys=[]
        from ase.geometry import get_distances
        for c in e.accepted:
            self.assertTrue(self.audit(c)['valid'])
            m=c.metrics
            ids=[i-1 for d in m['domains'] for i in d['output_indices_1based']]
            keys.append(geometry_key(c.structure,ids))
            _,dd=get_distances(c.structure.cart_coords[ids],cell=c.structure.lattice.matrix,pbc=[True,True,False])
            np.fill_diagonal(dd,np.inf)
            self.assertAlmostEqual(float(dd.min()),m['minimum_top_top_A'],places=7)
            self.assertLess(m['final_C3_residual_A'],1e-6)
            self.assertEqual((len(c.structure)-len(self.source))%3,0)
            for d in m['domains']:
                self.assertEqual(d['core_atom_count'],d['edge_atom_count']*(d['edge_atom_count']+1)//2)
                self.assertTrue(d['occupied_elementary_cells_target_indices'])
            for ch in m['channels']:
                self.assertEqual(ch['occupancy'],0)
                self.assertGreaterEqual(len(ch['inner_target_indices']),2)
                self.assertTrue(.9-1e-8<=ch['width_ratio_g0']<=1.1+1e-8)
        self.assertEqual(len(keys),len(set(keys)))

    def test_n9_added_triples_and_n10_count_incompatibility(self):
        e=search(self.source,**dict(self.options,edge_atom_count=9,outer_edge_atom_count=9,
            compression_fractions=(.10,),translation_branch='auto',max_corner_atoms=0))
        added=[c for c in e.accepted if c.delta_n>0]
        self.assertTrue(added)
        for c in added:
            self.assertLessEqual(c.delta_n,9)
            self.assertEqual(c.delta_n%3,0)
            self.assertTrue(all(len(o)==3 for o in c.added_orbits_output_1based))
            self.assertLess(c.metrics['final_C3_residual_A'],1e-6)
        e=search(self.source,**dict(self.options,edge_atom_count=10,outer_edge_atom_count='max'))
        self.assertFalse(e.accepted)
        self.assertTrue(e.parameters['count_incompatible_outer_sizes'])
        self.assertTrue(e.parameters['trial_counts']['search_complete'])
        self.assertTrue(any('not divisible by 3' in x for x in e.warnings))

    def test_short_row_cannot_hide_wide_half_phase_opposing_core(self):
        # A few aligned end sites must not hide the still-facing, half-step
        # shifted underlying core row over the rest of the interface.
        e=search(self.source,**dict(self.options,edge_row_lengths='3',max_corner_atoms=0))
        self.assertFalse(e.accepted)
        self.assertGreater(e.parameters['component_prescreen_rejections'].get('row_only_channel_failure',0),0)

    def test_fixed_lower_layers_and_atom_attributes(self):
        top=set(self.ensemble.analysis['top_indices_1based'])
        for c in self.ensemble.accepted:
            np.testing.assert_array_equal(c.structure.lattice.matrix,self.source.lattice.matrix)
            for i,j in c.original_to_output_index_1based.items():
                if int(i) not in top:
                    self.assertIsNotNone(j)
                    np.testing.assert_array_equal(c.structure[j-1].frac_coords,self.source[int(i)-1].frac_coords)
                if j is not None:
                    self.assertEqual(c.structure[j-1].species,self.source[int(i)-1].species)
                    self.assertEqual(repr(c.structure[j-1].properties),repr(self.source[int(i)-1].properties))

    def test_final_coordinate_tampering_and_wrong_decoration_rejected(self):
        c=self.ensemble.accepted[0];changed=c.structure.copy()
        i=c.metrics['domains'][0]['output_indices_1based'][0]-1
        changed.translate_sites([i],[.2,0,0],frac_coords=False)
        self.assertFalse(self.audit(c,changed)['valid'])
        wrong=copy.deepcopy(c.metrics['decoration']);wrong['edge_row']['offset']=100
        self.assertFalse(self.audit(c,decoration=wrong)['valid'])
        changed=c.structure.copy();fixed=next(int(i)-1 for i in c.original_to_output_index_1based
                                             if int(i) not in self.ensemble.analysis['top_indices_1based'])
        j=c.original_to_output_index_1based[str(fixed+1)]-1
        changed.translate_sites([j],[.01,0,0],frac_coords=False)
        self.assertIn('fixed_lower_layer_moved',self.audit(c,changed)['validation_errors'])

    def test_budget_and_stable_ranking_replay(self):
        options=dict(self.options,max_decoration_trials=30,max_corner_atoms=0,max_output_structures=2)
        e=search(self.source,**options);again=search(self.source,**options)
        self.assertLessEqual(e.parameters['trial_counts']['completed'],30)
        self.assertLessEqual(len(e.accepted),2)
        self.assertEqual(e.attempts,again.attempts)
        for a,b in zip(e.accepted,again.accepted): np.testing.assert_array_equal(a.structure.frac_coords,b.structure.frac_coords)
        for args in (dict(max_corner_atoms=1),dict(max_net_added_atoms=-3),dict(max_decoration_trials=0),dict(max_output_structures=0)):
            with self.assertRaises(ValueError): search(self.source,**dict(self.options,**args))

    def test_geometry_key_periodic_wrap_order_not_distinct_arrangement(self):
        c=self.ensemble.accepted[0];s=c.structure.copy()
        ids=[i-1 for d in c.metrics['domains'] for i in d['output_indices_1based']]
        key=geometry_key(s,ids)
        s.translate_sites(ids,[1,-1,0],frac_coords=True,to_unit_cell=False)
        self.assertEqual(key,geometry_key(s,list(reversed(ids))))
        s.translate_sites([ids[0]],[.01,0,0],frac_coords=False)
        self.assertNotEqual(key,geometry_key(s,ids))

    def test_preview_reuse_and_write_contains_decoration(self):
        e=copy.copy(self.ensemble);e.accepted=e.accepted[:1]
        with tempfile.TemporaryDirectory() as tmp:
            p=Project(Path(tmp),config=WorkflowConfig(encut_mode='fixed',encut=400))
            with patch('surface_workflow.workflows.surface_triangle_contraction.surface_c3_triangle_contraction_candidates',side_effect=AssertionError('repeat search')):
                preview=generate(p,self.fixture,prepared_ensemble=e,preview_only=True)
                result=generate(p,self.fixture,prepared_ensemble=e,prepare_potcar=False)
            self.assertEqual(preview['accepted_count'],1)
            folder=next(Path(result['output_dir']).glob('candidate_*'))
            for name in ('POSCAR','INCAR','KPOINTS','channel_geometry.json','edge_pairs.csv','top_view.png','periodic_top_view.png'):
                self.assertTrue((folder/name).is_file(),name)
            self.assertFalse((folder/'vasp.lsf').exists())
            data=json.loads((folder/'channel_geometry.json').read_text())
            self.assertIn('decoration',data)
            written=Poscar.from_file(folder/'POSCAR').structure
            np.testing.assert_allclose(written.frac_coords,e.accepted[0].structure.frac_coords,atol=1e-12)

    def test_zero_result_report_only_and_cli_help(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Project(Path(tmp),config=WorkflowConfig(encut_mode='fixed',encut=400))
            result=generate(p,self.fixture,**dict(self.options,compression_fractions=(.30,)),
                            write_provisional=True,prepare_potcar=False)
            self.assertEqual(result['constrained_vasp_count'],0)
            self.assertTrue(Path(result['summary_csv']).exists())
            self.assertFalse(list(Path(result['output_dir']).rglob('INCAR')))
        help_=subprocess.run([sys.executable,'-B','-m','surface_workflow','surface','triangle-contraction-slip','--help'],capture_output=True,text=True,check=True).stdout
        for option in ('flexible_triangle_channels','--edge-row-lengths','--max-corner-atoms','--max-net-added-atoms','--max-decoration-trials','--max-output-structures'):
            self.assertIn(option,help_)


if __name__=='__main__': unittest.main()
