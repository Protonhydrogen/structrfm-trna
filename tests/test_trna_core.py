"""Standard-library tests for the ported parsing and comparison logic.

Run with:  python -m unittest discover -s tests -v
"""
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'core'))

from trna_core import (  # noqa: E402
    MAX_LENGTH, align_sequences, compare_records, compare_structures,
    normalize_record, pairs_from_dbn, parse_records, region_for, structure_metrics,
)

EXAMPLES = ROOT / 'examples'


def load_example(name):
    return json.loads((EXAMPLES / name).read_text(encoding='utf8'))


class ParsingTests(unittest.TestCase):
    def test_fasta_records_keep_order_and_metadata(self):
        records = parse_records('>seq_a\nACGUACGUAC\n>seq_b\nGGGGCCCCUU\n', 'fasta')
        self.assertEqual([r['id'] for r in records], ['seq_a', 'seq_b'])
        self.assertEqual(records[0]['length_nt'], 10)
        self.assertEqual(records[0]['base_counts'], {'A': 3, 'C': 3, 'G': 2, 'U': 2})
        self.assertAlmostEqual(records[0]['gc_fraction'], 0.5)
        self.assertEqual(records[1]['sequence_sha256'].__len__(), 64)

    def test_dna_input_is_converted_and_flagged(self):
        record = normalize_record({'id': 'dna', 'sequence': 'acgtacgt'})
        self.assertEqual(record['sequence'], 'ACGUACGU')
        self.assertTrue(record['normalization']['t_to_u'])
        self.assertTrue(record['normalization']['uppercase_applied'])

    def test_whitespace_is_stripped(self):
        record = normalize_record({'id': 'spaced', 'sequence': 'ACGU ACGU\nACGU'})
        self.assertEqual(record['sequence'], 'ACGUACGUACGU')
        self.assertTrue(record['normalization']['whitespace_removed'])

    def test_mature_mode_strips_and_redisplays_cca(self):
        record = normalize_record({'id': 'mature', 'sequence': 'ACGUACGUACGUCCA', 'cca_mode': 'mature'})
        self.assertEqual(record['sequence'], 'ACGUACGUACGU')
        self.assertEqual(record['display_sequence'], 'ACGUACGUACGUCCA')
        self.assertTrue(record['cca_added_display'])

    def test_mature_mode_requires_terminal_cca(self):
        with self.assertRaises(ValueError):
            normalize_record({'id': 'x', 'sequence': 'ACGUACGUACGU', 'cca_mode': 'mature'})

    def test_unknown_cca_mode_is_rejected(self):
        with self.assertRaises(ValueError):
            normalize_record({'id': 'x', 'sequence': 'ACGUACGU', 'cca_mode': 'guess'})

    def test_length_bounds_match_the_documented_limits(self):
        with self.assertRaises(ValueError):
            normalize_record({'id': 'short', 'sequence': 'ACGUAC'})
        with self.assertRaises(ValueError):
            normalize_record({'id': 'long', 'sequence': 'A' * (MAX_LENGTH + 1)})

    def test_invalid_bases_and_ids_are_rejected(self):
        with self.assertRaises(ValueError):
            normalize_record({'id': 'bad', 'sequence': 'ACGUACGN'})
        for bad_id in ('../escape', 'a/b', ''):
            with self.assertRaises(ValueError):
                normalize_record({'id': bad_id, 'sequence': 'ACGUACGU'})

    def test_duplicate_ids_are_rejected(self):
        with self.assertRaises(ValueError):
            parse_records('>same\nACGUACGU\n>same\nACGUACGA\n', 'fasta')

    def test_csv_and_plain_sequence_formats(self):
        records = parse_records('id,sequence\nx,ACGUACGU\n', 'csv')
        self.assertEqual(records[0]['id'], 'x')
        single = parse_records('ACGUACGU', 'sequence', {'id': 'one'})
        self.assertEqual(single[0]['id'], 'one')
        with self.assertRaises(ValueError):
            parse_records('a,b\n1,2\n', 'csv')

    def test_region_mapping(self):
        self.assertEqual(region_for('34'), 'anticodon_loop')
        self.assertEqual(region_for('36'), 'anticodon_loop')
        self.assertEqual(region_for('73'), 'discriminator')
        self.assertEqual(region_for('76'), 'cca')
        self.assertEqual(region_for('20a'), 'd_loop')
        self.assertEqual(region_for(None), 'unassigned')

    def test_position_labels_are_validated(self):
        labels = [str(i) for i in range(1, 9)]
        record = normalize_record({'id': 'lab', 'sequence': 'ACGUACGU', 'position_labels': labels})
        self.assertEqual(record['position_map'][0],
                         {'sequence_index': 1, 'position_label': '1', 'region': 'acceptor_stem'})
        with self.assertRaises(ValueError):
            normalize_record({'id': 'lab2', 'sequence': 'ACGUACGU', 'position_labels': ['1', '2', '3']})
        with self.assertRaises(ValueError):
            normalize_record({'id': 'lab3', 'sequence': 'ACGUACGU',
                              'position_labels': ['34', '1', '36', '35', '2', '3', '4', '5']})

    def test_fasta_without_header_is_rejected(self):
        with self.assertRaises(ValueError):
            parse_records('ACGUACGU\n>late\nACGUACGU\n', 'fasta')


class StructureTests(unittest.TestCase):
    def test_dot_bracket_pairs(self):
        self.assertEqual(pairs_from_dbn('((..))'), [[1, 6], [2, 5]])
        with self.assertRaises(ValueError):
            pairs_from_dbn('((.)')
        with self.assertRaises(ValueError):
            pairs_from_dbn('((..))x')

    def test_structure_metrics_classifies_pairs(self):
        metrics = structure_metrics('CCAAUG', '((..))')
        self.assertEqual(metrics['pair_count'], 2)
        self.assertEqual(metrics['canonical_pair_count'], 1)
        self.assertEqual(metrics['gu_pair_count'], 0)
        self.assertEqual(metrics['other_pair_count'], 1)
        self.assertAlmostEqual(metrics['paired_fraction'], 4 / 6)

    def test_structure_metrics_rejects_length_mismatch(self):
        with self.assertRaises(ValueError):
            structure_metrics('ACGU', '(.)')

    def test_compare_structures_counts_distance(self):
        result = compare_structures('((..))', '(....)')
        self.assertEqual(result['pairs_lost'], [[2, 5]])
        self.assertEqual(result['pairs_gained'], [])
        self.assertEqual(result['base_pair_distance'], 1)


class ComparisonTests(unittest.TestCase):
    def test_alignment_of_identical_sequences(self):
        a, b, ambiguous = align_sequences('ACGUACGU', 'ACGUACGU')
        self.assertEqual((a, b, ambiguous), ('ACGUACGU', 'ACGUACGU', False))

    def test_alignment_inserts_gaps_for_indels(self):
        a, b, _ = align_sequences('ACGUACGU', 'ACGACGU')
        self.assertEqual(len(a), len(b))
        self.assertIn('-', a + b)

    def test_public_demo_pair_differs_at_one_position(self):
        wild_type = load_example('wt-tRNA-Lys-UUU.json')
        suppressor = load_example('ochre-suppressor-UUA.json')
        self.assertEqual(len(wild_type['sequence']), 76)
        self.assertEqual(len(suppressor['sequence']), 76)
        differences = [i + 1 for i, (x, y) in enumerate(zip(wild_type['sequence'], suppressor['sequence'])) if x != y]
        self.assertEqual(differences, [36])
        self.assertEqual(wild_type['sequence'][33:36], 'UUU')
        self.assertEqual(suppressor['sequence'][33:36], 'UUA')

    def test_position_comparison_reports_one_substitution(self):
        labels = [str(i) for i in range(1, 77)]
        reference = normalize_record({**load_example('wt-tRNA-Lys-UUU.json'), 'position_labels': labels})
        variant = normalize_record({**load_example('ochre-suppressor-UUA.json'), 'position_labels': labels})
        result = compare_records(reference, variant, 'position')
        self.assertEqual(result['mutation_count'], 1)
        mutation = result['mutations'][0]
        self.assertEqual((mutation['type'], mutation['reference_index'], mutation['variant_index']),
                         ('substitution', 36, 36))
        self.assertEqual((mutation['reference_base'], mutation['variant_base']), ('U', 'A'))
        self.assertEqual(mutation['position_label'], '36')
        self.assertFalse(result['alignment_ambiguous'])

    def test_position_comparison_rejects_length_change(self):
        reference = normalize_record({'id': 'r', 'sequence': 'ACGUACGU'})
        variant = normalize_record({'id': 'v', 'sequence': 'ACGUACGUA'})
        with self.assertRaises(ValueError):
            compare_records(reference, variant, 'position')

    def test_alignment_comparison_is_stable_for_substitutions(self):
        reference = normalize_record({'id': 'r', 'sequence': 'ACGUACGU'})
        variant = normalize_record({'id': 'v', 'sequence': 'ACGUACGA'})
        result = compare_records(reference, variant)
        self.assertEqual(result['mutation_count'], 1)
        self.assertEqual(result['variant_to_reference'], {i: i for i in range(1, 9)})


if __name__ == '__main__':
    unittest.main()
