import io
from pathlib import Path
import sys
import unittest

import numpy as np
from ase.io import read

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from surface_workflow.web.editor_backend.poscar import PoscarDocument
from surface_workflow.web.editor_backend.model import EditorSession, sample_document
from surface_workflow.web.editor_backend.api import EditorAPI


def fixture(mode='Direct', scale='1.000000', eol='\r\n', tail='', selective=True):
    lines=['my original slab comment', scale, '  4.000  0.000  0.000', '  1.000  5.000  0.000', '  0.000  0.000  18.000', ' Cu    O  ! species note', '  2    1  ! counts note']
    if selective:
        lines.append('Selective dynamics  # preserve this line')
    lines.append(mode+'  # original mode')
    flags=['  F  f  T  # first atom','  T  T  T  # second atom','  t  t  f  # oxygen'] if selective else [' # first atom',' # second atom',' # oxygen']
    for coord, flag in zip([' -0.1250000000000000   0.0000000000000000  0.5000000000000000','  0.2500000000000000   0.3000000000000000  0.5000000000000000','  0.7500000000000000   0.7000000000000000  0.5500000000000000'],flags):
        lines.append(coord+flag)
    return ('\ufeff'+eol.join(lines)+tail).encode('utf-8')


class PoscarPreservation(unittest.TestCase):
    def make(self, **kwargs):
        doc=PoscarDocument(fixture(**kwargs),'POSCAR')
        return doc,EditorSession(doc)

    def check_ase(self, doc):
        output,report=doc.export()
        atoms=read(io.StringIO(output.decode('utf-8-sig')),format='vasp')
        ordered=[r for g in doc.groups for r in doc.ordered() if r.group==g['id']]
        np.testing.assert_allclose(atoms.positions,[r.pos for r in ordered],atol=1e-10)
        np.testing.assert_allclose(atoms.cell,doc.cell,atol=1e-12)
        self.assertTrue(report['unchangedCoordinateText'])
        self.assertTrue(report['latticeTextPreserved'])
        self.assertTrue(report['coordinateModePreserved'])
        return output,report

    def test_roundtrip_exact_bytes_and_unwrapped_coordinate(self):
        for mode in ('Direct','Cartesian'):
            for eol in ('\n','\r\n'):
                for tail in ('',eol,eol+eol):
                    doc,_=self.make(mode=mode,eol=eol,tail=tail)
                    self.assertEqual(doc.export()[0],doc.original)
                    self.assertLess(doc.records['a0000001'].pos[0],0)

    def test_replace_reorders_only_for_species_and_preserves_all_raw_records(self):
        doc,s=self.make()
        raw=[v['line'] for v in doc.originals.values()]
        s.operate('replace',{'element':'Ni'},['a0000001'],0)
        out,report=self.check_ase(doc)
        self.assertEqual(report['speciesOrder'],['Cu','O','Ni'])
        self.assertEqual(report['counts'],[1,1,1])
        self.assertTrue(all(line in out.decode('utf-8-sig') for line in raw))
        self.assertEqual(doc.records['a0000001'].pos,doc.originals['a0000001']['pos'])
        s.operate('undo',{},[],1)
        self.assertEqual(doc.export()[0],doc.original)
        s.operate('redo',{},[],2)
        self.check_ase(doc)

    def test_delete_and_undo_exact(self):
        doc,s=self.make()
        s.operate('delete',{},['a0000002'],0)
        out,report=self.check_ase(doc)
        self.assertEqual(report['counts'],[1,1])
        self.assertNotIn(doc.originals['a0000002']['line'],out.decode('utf-8-sig'))
        self.assertIn(doc.originals['a0000001']['line'],out.decode('utf-8-sig'))
        s.operate('undo',{},[],1)
        self.assertEqual(doc.export()[0],doc.original)

    def test_move_only_selected_direct_and_cartesian_scaled(self):
        for mode,scale in [('Direct','2'),('Cartesian','2'),('Cartesian','2 3 4'),('Direct','-360')]:
            doc,s=self.make(mode=mode,scale=scale)
            original=doc.records['a0000001'].pos.copy()
            s.operate('translate',{'vector':[.1,-.2,.3],'mode':'cartesian'},['a0000001'],0)
            np.testing.assert_allclose(doc.records['a0000001'].pos,np.array(original)+[.1,-.2,.3])
            out,_=self.check_ase(doc)
            for uid in ['a0000002','a0000003']:
                self.assertIn(doc.originals[uid]['line'],out.decode('utf-8-sig'))
            s.operate('undo',{},[],1)
            self.assertEqual(doc.export()[0],doc.original)

    def test_selective_flags_only_leave_coordinate_tokens_exact(self):
        doc,s=self.make()
        s.operate('flags',{'flags':[False,False,False]},['a0000002'],0)
        out,_=self.check_ase(doc)
        line=doc.coordinate_line(doc.records['a0000002'])
        self.assertEqual(line.split()[:3],doc.originals['a0000002']['line'].split()[:3])
        self.assertEqual(line.split()[3:6],['F','F','F'])

    def test_nonselective_framework_is_not_extended(self):
        doc,s=self.make(selective=False)
        with self.assertRaisesRegex(ValueError,'Selective dynamics'):
            s.operate('flags',{'flags':[False]*3},['a0000001'],0)
        self.assertEqual(doc.export()[0],doc.original)

    def test_add_preserves_original_lines(self):
        doc,s=self.make()
        s.operate('add',{'element':'H','position':[1,1,13],'minimum':.6},[],0)
        out,report=self.check_ase(doc)
        self.assertEqual(report['counts'],[2,1,1])
        self.assertTrue(all(v['line'] in out.decode('utf-8-sig') for v in doc.originals.values()))
        s.operate('undo',{},[],1)
        self.assertEqual(doc.export()[0],doc.original)

    def test_velocity_rows_follow_atom_ids_after_delete_and_regroup(self):
        tail='\r\n\r\nCartesian\r\n  0.1  0.2  0.3\r\n  1.1  1.2  1.3\r\n  2.1  2.2  2.3\r\n'
        doc,s=self.make(tail=tail)
        self.assertEqual(doc.tail_kind,'velocities')
        s.operate('replace',{'element':'Ni'},['a0000001'],0)
        out,_=doc.export()
        self.assertTrue(out.decode('utf-8-sig').endswith('  1.1  1.2  1.3\r\n  2.1  2.2  2.3\r\n  0.1  0.2  0.3\r\n'))
        s.operate('delete',{},['a0000003'],1)
        self.assertNotIn('  2.1  2.2  2.3',doc.export()[0].decode('utf-8-sig'))

    def test_unknown_tail_blocks_edit_without_partial_mutation(self):
        doc,s=self.make(tail='\r\nPREDICTOR-CORRECTOR\r\nunknown data\r\n')
        self.assertEqual(doc.tail_kind,'unsupported')
        with self.assertRaisesRegex(ValueError,'扩展块'):
            s.operate('delete',{},['a0000001'],0)
        self.assertEqual(doc.export()[0],doc.original)
        self.assertEqual(s.revision,0)

    def test_passivation_preview_is_transactional(self):
        doc=sample_document('cu111',3)
        s=EditorSession(doc)
        before=doc.export()[0]
        p=s.passivation_preview({'source':'top','species':'H','direction':'outward','length':1.5,'minimum':.65},[],0)
        self.assertEqual(doc.export()[0],before)
        self.assertGreater(len(p['atoms']),0)
        old={uid:r.pos.copy() for uid,r in doc.records.items()}
        s.operate('apply-preview',{'token':p['token']},[],0)
        for uid,pos in old.items():
            self.assertEqual(doc.records[uid].pos,pos)
        self.check_ase(doc)
        s.operate('undo',{},[],1)
        self.assertEqual(doc.export()[0],before)

    def test_tetrahedral_preview_and_project_roundtrip(self):
        doc=sample_document('si111',3)
        s=EditorSession(doc)
        p=s.passivation_preview({'source':'top','species':'H','direction':'tetrahedral','length':1.48,'minimum':.65},[],0)
        self.assertGreater(len(p['atoms']),0)
        api=EditorAPI();api.register(s)
        s.operate('apply-preview',{'token':p['token']},[],0)
        project=api.handle('/api/project',{'session':s.id})['project']
        restored=api.restore_project(project)
        new=api.sessions[restored['state']['session']]
        self.assertEqual(new.doc.export()[0],s.doc.export()[0])

    def test_rotate_and_set_position_do_not_move_unselected_atoms(self):
        doc,s=self.make()
        original=doc.records['a0000003'].pos.copy()
        distance=np.linalg.norm(np.array(doc.records['a0000001'].pos)-doc.records['a0000002'].pos)
        s.operate('rotate',{'axis':[0,0,1],'angle':35},['a0000001','a0000002'],0)
        self.assertEqual(doc.records['a0000003'].pos,original)
        self.assertAlmostEqual(np.linalg.norm(np.array(doc.records['a0000001'].pos)-doc.records['a0000002'].pos),distance)
        self.check_ase(doc)
        s.operate('set-position',{'mode':'direct','position':[.2,.3,.4]},['a0000001'],1)
        np.testing.assert_allclose(doc.records['a0000001'].pos,np.array([.2,.3,.4])@doc.cell)
        self.assertEqual(doc.records['a0000003'].pos,original)
        self.check_ase(doc)

    def test_empty_original_species_group_is_preserved(self):
        doc,s=self.make()
        s.operate('delete',{},['a0000003'],0)
        _,report=self.check_ase(doc)
        self.assertEqual(report['speciesOrder'],['Cu','O'])
        self.assertEqual(report['counts'],[2,0])

    def test_invalid_bond_options_roll_back_and_fallback_keeps_state(self):
        from unittest.mock import patch
        doc=sample_document('cu111',3)
        s=EditorSession(doc)
        api=EditorAPI();api.register(s)
        previous=s.bond_options
        with self.assertRaises(ValueError):
            api.handle('/api/scene',{'session':s.id,'options':{**previous,'factor':-1}})
        self.assertEqual(s.bond_options,previous)
        fallback={'atoms':[],'edges':[],'cell':doc.cell.tolist(),'baseCount':len(doc.records)}
        with patch.object(s,'scene',side_effect=[ValueError('too many bonds'),fallback]):
            response=api.response(s)
        self.assertEqual(response['state']['atoms'][0]['pos'],doc.ordered()[0].pos)
        self.assertFalse(response['state']['bondOptions']['show'])


if __name__=='__main__':
    unittest.main(verbosity=2)
