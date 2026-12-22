import unittest
from types import SimpleNamespace
from surface_workflow.workflows.adsorption_compressed_filter import (
    parse_adsorbate_counts, support_classification, output_filter_inventory,
    filter_compressed_preview, prompt_compressed_output_filter,
)
from pymatgen.core import Lattice, Structure


def site(ids,region,kind):
    return dict(support_indices_1based=ids,region=region,site_label=kind,raw_site_type=kind,
                cart_coord=[float(sum(ids)),float(len(ids)),2.])


class OutputFilterTests(unittest.TestCase):
    def setUp(self):
        self.loaded=dict(provenance=['boundary_shifted_side']*3+['boundary_unshifted_side']*3+['shifted_interior']*2,
            geometry=SimpleNamespace(metrics={'channels':[dict(inner_output_indices_1based=[1,2,3],outer_output_indices_1based=[4,5,6])]}),
            structure=Structure(Lattice.cubic(30),['Au'],[[0,0,0]]))
        band=site([1,2,4,5],'boundary','four_support')
        free=site([3,7,8],'shifted_interior','hollow')
        shared=site([1,7,8],'shifted_interior','hollow')
        self.combos=[[band,free],[band,shared],[band,free,shared],[free]]
        audit=dict(combination_scores=[{'candidate_family':'same_label','test_id':i} for i in range(4)])
        plan=dict(loaded=self.loaded,combos=self.combos,sites=[],strict_audit=audit)
        item=dict(combination_count=4,estimated_output_disk_MiB=4,strict_c3_audit=audit)
        self.preview=dict(combination_count=4,_prepared_batch=dict(settings={'large_output_threshold':2},
            entries=[dict(source='a',preview=item,prepared_plan=plan),dict(source='failed',error='bad source')]))

    def test_numbers_ranges_and_invalid(self):
        for text,want in [('all',[18,21,24]),('21',[21]),('21,24 21',[21,24]),('18-24',[18,21,24]),('20:23',[21])]:
            self.assertEqual(parse_adsorbate_counts(text,[18,21,24]),want)
        for text in ('','0','99','24-18','bad','18 99'):
            with self.assertRaises(ValueError):parse_adsorbate_counts(text,[18,21,24])

    def test_actual_support_not_family_and_mixed(self):
        self.assertEqual([support_classification(c,self.loaded)['edge_support_class'] for c in self.combos],
                         ['nonshared','shared','mixed','not_applicable'])
        self.assertEqual(output_filter_inventory(self.preview)['counts'],{1:1,2:2,3:1})

    def test_filter_preserves_geometry_scores_and_input(self):
        filtered=filter_compressed_preview(self.preview,'2','shared')
        entry=filtered['_prepared_batch']['entries'][0]; plan=entry['prepared_plan']
        self.assertEqual(filtered['combination_count'],1)
        self.assertIs(plan['combos'][0],self.combos[1])
        self.assertEqual(plan['strict_audit']['combination_scores'][0]['test_id'],1)
        self.assertEqual(plan['strict_audit']['combination_scores'][0]['output_filter_audit']['original_combination_index'],2)
        self.assertEqual(filtered['estimated_output_disk_MiB'],1)
        self.assertFalse(filtered['large_output_confirmation_required'])
        self.assertEqual(len(self.preview['_prepared_batch']['entries'][0]['prepared_plan']['combos']),4)
        self.assertNotIn('output_filter_audit',self.preview['_prepared_batch']['entries'][0]['prepared_plan']['strict_audit']['combination_scores'][1])

    def test_all_default_and_empty_selection_result(self):
        self.assertEqual(filter_compressed_preview(self.preview)['combination_count'],4)
        filtered=filter_compressed_preview(self.preview,'1','shared')
        self.assertEqual(filtered['combination_count'],0)
        self.assertIn('output count/support',filtered['_prepared_batch']['entries'][0]['error'])

    def test_prompt_retries_and_default(self):
        from unittest.mock import Mock,patch
        text=Mock(side_effect=['99','1']); choice=Mock(side_effect=['shared','all'])
        with patch('builtins.print'):
            result=prompt_compressed_output_filter(self.preview,text,choice)
        self.assertEqual(result['combination_count'],1)
        self.assertEqual(text.call_count,2);self.assertEqual(choice.call_count,2)


if __name__=='__main__':unittest.main()
