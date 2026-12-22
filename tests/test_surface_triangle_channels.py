"""Surface 06 only: exact paired triangles and intentional periodic channels."""
from __future__ import annotations

import copy
import json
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
from surface_workflow.workflows.surface_triangle_channels import (
    triangle_grid, audit_channels, _empty_partition, _inside, _ccw,
)


class PairedTriangleChannelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = Path(__file__).resolve().parents[1] / '0921-test/POSCAR'
        cls.source = Poscar.from_file(cls.fixture).structure
        cls.events = []
        cls.ensemble = search(cls.source, center_atom=111, edge_atom_count=8,
            compression_fractions=(.02,), translation_branch=1, progress_callback=cls.events.append)
        cls.candidate = cls.ensemble.accepted[0]

    def audit(self, structure=None, partition=None):
        c=self.candidate; e=self.ensemble; m=c.metrics; a=e.analysis
        u=np.asarray(a['basis_u_cart_A']);v=np.asarray(a['basis_v_cart_A'])
        grids=[triangle_grid(d['edge_atom_count'],np.array(d['center_cart_A']),u,v,sign,d['common_scale'])
               for d,sign in zip(m['domains'],(1,-1))]
        assignments=[dict(enumerate(i-1 for i in d['source_indices_1based'])) for d in m['domains']]
        return audit_channels(self.source, structure if structure is not None else c.structure,
            c.original_to_output_index_1based, [i-1 for i in a['top_indices_1based']],
            [i-1 for i in a['second_indices_1based']], *grids, *assignments, m['channels'],
            partition or m['empty_partition'], np.array(m['domains'][0]['center_cart_A']),a['d_nn_A'],(.9,1.1))

    def test_exact_two_solid_triangles_common_scale_and_maximum_certificate(self):
        from scipy.spatial.distance import pdist
        e=self.ensemble;c=self.candidate;m=c.metrics;d=e.analysis['d_nn_A']
        self.assertEqual([x['edge_atom_count'] for x in m['domains']],[8,11])
        self.assertEqual([x['atom_count'] for x in m['domains']],[36,66])
        self.assertEqual(len(c.structure),324)
        for domain in m['domains']:
            n=domain['edge_atom_count']; ij=domain['integer_grid_indices']
            self.assertEqual(sorted(ij),[[i,j] for i in range(n) for j in range(n-i)])
            self.assertEqual(domain['common_scale'],.98)
            self.assertLess(domain['grid_residual_A'],1e-6)
            np.testing.assert_allclose(pdist(domain['vertices_cart_A']),(n-1)*.98*d,atol=1e-6)
            self.assertAlmostEqual(domain['minimum_internal_neighbor_A'],.98*d,places=7)
            self.assertAlmostEqual(domain['maximum_internal_neighbor_A'],.98*d,places=7)
        proof=e.parameters['maximum_size_certificate']
        self.assertEqual(proof['accepted_maximum'],proof['theoretical_upper_bound'])
        self.assertEqual(proof['next_larger_size'],12)
        self.assertEqual(proof['next_larger_required_atoms'],114)
        self.assertEqual(proof['available_top_atoms'],111)
        self.assertGreater(np.linalg.norm(c.translation_cart_A),1)
        self.assertLess(np.linalg.norm(c.translation_cart_A),d)

    def test_periodic_empty_channels_pairing_and_junction_certificate(self):
        c=self.candidate;m=c.metrics;d=self.ensemble.analysis['d_nn_A']
        self.assertTrue(self.audit()['valid'])
        self.assertEqual(len(m['channels']),3)
        self.assertTrue(any(any(x for x in ch['outer_image']) for ch in m['channels']))
        for ch in m['channels']:
            self.assertAlmostEqual(ch['width_A'],3.6824164965,places=7)
            self.assertAlmostEqual(ch['width_ratio_g0'],1.085,places=7)
            self.assertEqual(ch['occupancy'],0)
            self.assertEqual(len(ch['inner_output_indices_1based']),8)
            self.assertEqual(len(set(ch['outer_output_indices_1based'])),8)
            self.assertLess(ch['normal_width_spread_A'],1e-6)
            # Near rectangles are reported honestly, not advertised as exact.
            self.assertGreater(ch['tangential_rms_A'],.001)
            self.assertLess(ch['tangential_rms_A'],.04)
            self.assertGreater(ch['rectangle_cosine_max'],0)
        partition=m['empty_partition']
        self.assertLess(partition['domain_overlap_area_A2'],1e-6)
        self.assertLessEqual(partition['maximum_junction_vertex_distance_A'],partition['junction_vertex_radius_limit_A'])
        self.assertEqual(m['junction_occupancy'],0)
        self.assertGreaterEqual(m['minimum_top_top_A'],.75*d)

    def test_full_c3_orbit_deletions_protected_domains_and_fixed_lower_layers(self):
        c=self.candidate;m=c.metrics;e=self.ensemble
        deleted={i for orbit in c.deleted_orbits_1based for i in orbit}
        self.assertEqual(len(deleted),9)
        self.assertEqual(c.delta_n,-9)
        self.assertEqual(m['total_edited_atoms'],9)
        self.assertTrue(all(len(o)==3 for o in c.deleted_orbits_1based))
        self.assertFalse(c.added_orbits_output_1based)
        top=set(e.analysis['top_indices_1based'])
        for domain in m['domains']:
            self.assertFalse(deleted & set(domain['source_indices_1based']))
        for index in range(1,len(self.source)+1):
            new=c.original_to_output_index_1based[str(index)]
            if index in deleted:
                self.assertIsNone(new)
            elif index not in top:
                np.testing.assert_array_equal(c.structure[new-1].frac_coords,self.source[index-1].frac_coords)
        np.testing.assert_array_equal(c.structure.lattice.matrix,self.source.lattice.matrix)
        self.assertLess(m['final_C3_residual_A'],1e-6)
        self.assertEqual(m['symmetry_class'],'strict_C3')

    def test_both_orientations_default_scan_and_deterministic_replay(self):
        for orientation in ('up','down'):
            e=search(self.source,center_atom=111,edge_atom_count=8,orientation=orientation)
            self.assertEqual(len(e.accepted),1)
            self.assertEqual(e.accepted[0].outer_edge_atom_count,11)
            self.assertEqual(e.accepted[0].compression_fraction,.02)
            self.assertEqual(e.accepted[0].metrics['validation_errors'],[])
        replay=search(self.source,center_atom=111,edge_atom_count=8,compression_fractions=(.02,),translation_branch=1)
        np.testing.assert_array_equal(replay.accepted[0].structure.frac_coords,self.candidate.structure.frac_coords)
        self.assertEqual(replay.attempts,self.ensemble.attempts)

    def test_channel_width_bounds_inclusive_and_outside_rejected(self):
        for bounds,expected in (((1.085,1.085),True),((.9,1.084),False),((1.086,1.1),False)):
            e=search(self.source,center_atom=111,edge_atom_count=8,compression_fractions=(.02,),
                translation_branch=1,outer_edge_atom_count=11,channel_width_ratio_bounds=bounds)
            self.assertEqual(bool(e.accepted),expected)
            if not expected:
                self.assertTrue(any('width_out_of_range' in str(a['validation_errors']) for a in e.attempts))
        e=search(self.source,center_atom=111,edge_atom_count=8,compression_fractions=(.30,),outer_edge_atom_count=11)
        self.assertFalse(e.accepted)
        self.assertTrue(all('not clamped' in str(a['validation_errors']) for a in e.attempts))

    def test_channel_occupancy_and_deformed_lattice_are_rejected(self):
        c=self.candidate;ch=c.metrics['channels'][0]
        row=set(i for channel in c.metrics['channels'] for i in channel['inner_output_indices_1based'])
        internal=next(i for i in c.metrics['domains'][0]['output_indices_1based'] if i not in row)-1
        point=.5*(np.array(ch['inner_points_cart_A'][3])+np.array(ch['paired_points_cart_A'][3]))
        moved=c.structure.copy();moved.replace(internal,moved[internal].species,point,coords_are_cartesian=True)
        audit=self.audit(moved)
        self.assertFalse(audit['valid'])
        self.assertTrue(any('not_empty' in x for x in audit['validation_errors']))
        self.assertTrue(any('regular_grid_deformed' in x for x in audit['validation_errors']))
        self.assertTrue(any('C3' in x for x in audit['validation_errors']))

    def test_second_layer_contact_fixed_layers_and_extra_atoms(self):
        c=self.candidate;e=self.ensemble
        top=c.metrics['domains'][0]['output_indices_1based'][0]-1
        second=c.original_to_output_index_1based[str(e.analysis['second_indices_1based'][0])]-1
        moved=c.structure.copy();moved.replace(top,moved[top].species,moved[second].frac_coords)
        self.assertIn('top_second_short_contact',self.audit(moved)['validation_errors'])
        moved=c.structure.copy();moved.translate_sites([second],[.01,0,0],frac_coords=False)
        self.assertIn('fixed_lower_layer_moved',self.audit(moved)['validation_errors'])
        moved=c.structure.copy();moved.append('Au',moved[top].frac_coords)
        self.assertIn('unexpected_atoms_outside_the_two_domains',self.audit(moved)['validation_errors'])
        partition=copy.deepcopy(c.metrics['empty_partition'])
        partition['maximum_junction_vertex_distance_A']=100
        self.assertIn('unexplained_empty_region_outside_channel_vertex_zones',self.audit(partition=partition)['validation_errors'])

    def test_3d_contacts_and_source_site_attributes(self):
        from ase.geometry import get_distances
        c=self.candidate;m=c.metrics
        ids=[i-1 for dom in m['domains'] for i in dom['output_indices_1based']]
        _,distance=get_distances(c.structure.cart_coords[ids],cell=c.structure.lattice.matrix,pbc=[True,True,False])
        np.fill_diagonal(distance,np.inf)
        self.assertAlmostEqual(float(distance.min()),m['minimum_top_top_A'],places=8)
        s=self.source.copy();top=set(self.ensemble.analysis['top_indices_1based'])
        s.add_site_property('selective_dynamics',[[i+1 in top]*3 for i in range(len(s))])
        e=search(s,center_atom=111,edge_atom_count=8,compression_fractions=(.02,),translation_branch=1)
        self.assertTrue(e.accepted)
        out=e.accepted[0]
        for i,j in out.original_to_output_index_1based.items():
            if j is not None: np.testing.assert_array_equal(s[int(i)-1].properties['selective_dynamics'],out.structure[j-1].properties['selective_dynamics'])

    def test_progress_preview_reuse_and_export(self):
        self.assertEqual(self.events[0]['stage'],'preflight')
        self.assertLess(self.events[0]['elapsed_seconds'],.1)
        counts=[e['completed'] for e in self.events]
        self.assertEqual(counts,sorted(counts))
        self.assertEqual(counts[-1],self.events[-1]['total_upper_bound'])
        with tempfile.TemporaryDirectory() as tmp:
            p=Project(Path(tmp),config=WorkflowConfig(encut_mode='fixed',encut=400))
            with patch('surface_workflow.workflows.surface_triangle_contraction.surface_c3_triangle_contraction_candidates',side_effect=AssertionError('search repeated')):
                preview=generate(p,self.fixture,prepared_ensemble=self.ensemble,preview_only=True)
                self.assertFalse(list(Path(tmp).rglob('POSCAR')))
                out=generate(p,self.fixture,prepared_ensemble=self.ensemble,prepare_potcar=False)
            folder=next(Path(out['output_dir']).glob('candidate_*'))
            for name in ('POSCAR','INCAR','KPOINTS','structure.cif','structure.xyz','channel_geometry.json','edge_pairs.csv','top_view.png','periodic_top_view.png'):
                self.assertTrue((folder/name).is_file(),name)
            self.assertFalse((folder/'vasp.lsf').exists())
            s=Poscar.from_file(folder/'POSCAR').structure
            np.testing.assert_allclose(s.frac_coords,self.candidate.structure.frac_coords,atol=1e-12)
            with self.assertRaisesRegex(ValueError,'parameter conflict'):
                generate(p,self.fixture,prepared_ensemble=self.ensemble,channel_width_ratio_bounds=(.8,1.2))

    def test_failed_geometry_writes_report_without_vasp_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Project(Path(tmp),config=WorkflowConfig(encut_mode='fixed',encut=400))
            out=generate(p,self.fixture,center_atom=111,edge_atom_count=8,compression_fractions=(.04,),
                outer_edge_atom_count=11,write_provisional=True,prepare_potcar=False)
            self.assertEqual(out['accepted_count'],0)
            self.assertEqual(out['constrained_vasp_count'],0)
            self.assertTrue(Path(out['summary_csv']).exists())
            self.assertFalse(list(Path(out['output_dir']).rglob('INCAR')))
            self.assertFalse(list(Path(out['output_dir']).rglob('KPOINTS')))

    def test_cli_new_defaults_and_historical_modes(self):
        import subprocess,sys
        result=subprocess.run([sys.executable,'-B','-m','surface_workflow','surface','triangle-contraction-slip','--help'],capture_output=True,text=True,check=True)
        for option in ('paired_triangle_channels','boundary_redistributed','legacy_rigid','--outer-edge-atom-count','--channel-width-min-ratio','--channel-width-max-ratio'):
            self.assertIn(option,result.stdout)

    def test_compatible_hcp_lower_stacking_and_incompatible_cell(self):
        from surface_workflow.workflows.surface_slip import analyze_close_packed_surface
        from pymatgen.core import Lattice
        s=self.source.copy();a=analyze_close_packed_surface(s)
        top=[i-1 for i in a['top_indices_1based']]
        second=set(i-1 for i in a['second_indices_1based'])
        third=sorted(set(range(len(s)))-set(top)-second)
        # A-B-A: align the bottom layer laterally with the top, keeping heights.
        for i,j in zip(third,top):
            p=s[j].coords.copy();p[2]=s[i].coords[2]
            s.replace(i,s[i].species,p,coords_are_cartesian=True,properties=s[i].properties)
        e=search(s,center_atom=111,edge_atom_count=8,compression_fractions=(.02,),translation_branch=1)
        self.assertTrue(e.accepted)
        self.assertLess(e.accepted[0].metrics['final_C3_residual_A'],1e-6)
        for i in third:
            j=e.accepted[0].original_to_output_index_1based[str(i+1)]-1
            np.testing.assert_array_equal(s[i].frac_coords,e.accepted[0].structure[j].frac_coords)
        broken=self.source.copy();matrix=broken.lattice.matrix.copy();matrix[0]*=1.07
        broken.lattice=Lattice(matrix)
        with self.assertRaises(ValueError):
            search(broken,center_atom=111,edge_atom_count=8,compression_fractions=(.02,))

    def test_menu06_defaults_are_wired_to_new_mode(self):
        import contextlib,io
        from surface_workflow.interface.menu import MenuContext,surface_menu
        prefix='surface_workflow.interface.menu.'
        with tempfile.TemporaryDirectory() as tmp:
            p=Project(Path(tmp),config=WorkflowConfig())
            with patch(prefix+'run_loop') as loop:
                surface_menu(p,MenuContext(Path(tmp),Path(tmp)))
            entry=next(item for item in loop.call_args.args[2] if item.code=='05')
            with patch(prefix+'choose_surface_slip_poscar',return_value=self.fixture), \
                 patch(prefix+'ask_int',side_effect=[111,8]), \
                 patch(prefix+'ask_choice',side_effect=['up','default','auto']), \
                 patch(prefix+'ask_yes_no',return_value=False), \
                 patch(prefix+'generate_surface_c3_triangle_contraction',return_value={'preview':'ok','accepted_count':1}) as run, \
                 contextlib.redirect_stdout(io.StringIO()):
                entry.action()
            self.assertEqual(run.call_args.kwargs['construction_mode'],'flexible_triangle_channels')
            self.assertEqual(run.call_args.kwargs['channel_width_ratio_bounds'],(.9,1.1))
            self.assertEqual(run.call_args.kwargs['outer_edge_atom_count'],'max')


if __name__=='__main__':
    unittest.main()
