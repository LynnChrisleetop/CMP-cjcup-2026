#!/usr/bin/env python3
import tempfile,unittest,shutil,subprocess,json
from pathlib import Path
from check_sequence_compliance import screen,read_fasta
from run_bounded_bindcraft import bounded_source
from validate_inputs import validate
ROOT=Path(__file__).resolve().parents[1]
class CPUChecks(unittest.TestCase):
    def test_lengths_invalid_duplicate(self):
        r=screen([('a','A'*39),('b','A'*40),('c','G'*100),('d','G'*101),('e','X'*40),('f','A'*40)])
        self.assertEqual([x['basic_checks_pass'] for x in r],[False,True,True,False,False,False])
    def test_empty_fasta(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/'empty.fa'; f.write_text('')
            with self.assertRaises(ValueError): read_fasta(f)
    def test_hard_cap_counts_failed_attempts(self):
        source="attempts=[]\nwhile True:\n    ### Initialise design\n    attempts.append('failed')\n"
        ns={'_cpu_prep_attempts':0}; exec(bounded_source(source,2),ns)
        self.assertEqual(len(ns['attempts']),2)
    def test_changed_upstream_rejected(self):
        with self.assertRaises(ValueError): bounded_source('while True: pass',2)
    def test_corrupt_input_is_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            for folder in ['configs','targets']: shutil.copytree(ROOT/folder,root/folder)
            f=root/'targets/TL1A/official_human.fasta'
            text=f.read_text(); lines=text.splitlines(); lines[1]='A'+lines[1][1:]; f.write_text('\n'.join(lines)+'\n')
            report=validate(root)
            self.assertEqual(report['status'],'fail')
            self.assertTrue(any('hash mismatch' in x for x in report['errors']))
            self.assertTrue(any('UniProt slice mismatch' in x for x in report['errors']))
if __name__=='__main__': unittest.main()
