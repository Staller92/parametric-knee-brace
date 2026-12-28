import json
import math
import unittest

from kneebrace import economics
from kneebrace.config import CUFFS, DATA, Design

# Round numbers of the size of a real brace, so that the test does not need a build.
QUANTITIES = dict(titanium_cuts=[dict(length=900, pieces=8)] * 2 + [dict(length=110, pieces=3)] * 4,
                  cup_cut=dict(length=190, pieces=3), sheet_kg={1: .37, 2: .32, 10: .27, 50: .26}, titanium_kg=.104,
                  hinge_cm2=16., carbon_cm2=530., mould_cm3=1060., cover_kg=.017, linings_per_sheet=9)


class PricesTest(unittest.TestCase):
    def test_ranges_are_ordered(self):
        data = json.loads((DATA / 'prices.json').read_text(encoding='utf-8'))
        for name, item in data['prices'].items():
            low, typical, high = item['range']
            self.assertTrue(0 < low <= typical <= high, name)
        for name, item in data['hours_per_brace'].items():
            if name != 'note':
                self.assertGreater(item['1'][1], item['50'][1], name)


class BillTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.prices = economics.Prices()

    def total(self, batch, measures=economics.MEASURES):
        return economics.middle(sum(economics.bill(self.prices, QUANTITIES, batch, measures).values()))

    def test_bigger_batches_are_cheaper(self):
        self.assertGreater(self.total(1), self.total(10))
        self.assertGreater(self.total(10), self.total(50))

    def test_all_measures_together_save_money(self):
        for batch in economics.BATCHES:
            self.assertLess(self.total(batch), self.total(batch, ()))

    def test_break_even(self):
        result = economics.workshop(self.prices, cost=300, hours=20)
        for price, row in result['by_price'].items():
            orders = row['break_even_orders']
            self.assertGreaterEqual(orders * row['left_per_brace'], result['fixed_costs'] - 5, price)
            self.assertLess((orders - 1) * row['left_per_brace'], result['fixed_costs'], price)


class SavedReportTest(unittest.TestCase):
    """The numbers quoted in the documentation agree with each other."""

    @classmethod
    def setUpClass(cls):
        source = Design().source
        cls.economics = json.loads((source / 'economics.json').read_text())
        cls.report = json.loads((source / 'report.json').read_text())
        cls.strength = json.loads((source / 'strength.json').read_text())

    def test_items_add_up(self):
        for row in self.economics['per_brace'].values():
            median, low, high = row['cash']
            self.assertTrue(low < median < high)
            self.assertTrue(math.isclose(sum(row['items'].values()), median, rel_tol=.06))

    def test_brace_is_buildable(self):
        report = self.report
        self.assertGreater(report['hinge']['link_sine_min'], .5)
        self.assertGreater(min(gap for gap, _ in report['clearance_mm'].values()), 0)
        self.assertLess(report['across_hinges_mm'], 165)
        for name in CUFFS:
            self.assertAlmostEqual(report['blanks'][name]['volume_to_bent'], 1, delta=.01)

    def test_frame_yields_first(self):
        """The frame bends before a rivet or a bolt breaks."""
        by_part = self.strength['yield_moment_nm_by_part']
        self.assertEqual(min(by_part, key=by_part.get), 'frame')


if __name__ == '__main__':
    unittest.main()
