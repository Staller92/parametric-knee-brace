import math
import unittest

import ezdxf
import numpy as np
from shapely.geometry import Point, Polygon, box

from kneebrace.curves import arc_loop, edge_report, signed_distance
from kneebrace.profiles import as_circle, dxf_ring, plate, polyline_measure, to_arcs


class ArcLoopTest(unittest.TestCase):
    def test_rough_outline_becomes_smooth(self):
        rough = np.asarray(box(-60, -40, 60, 40).buffer(12, 8).exterior.coords)[:-1]
        rough = rough + np.random.default_rng(2).normal(0, .3, rough.shape)
        smooth = arc_loop(rough, tolerance=1.5, min_radius=15.)
        off = np.abs(signed_distance(Polygon(rough).buffer(0), smooth))
        self.assertLess(off.max(), 2.)
        self.assertGreater(edge_report(smooth)['min_radius_mm'], 13.)


class DxfTest(unittest.TestCase):
    """The cutting machine must get the same shape as the model."""

    def setUp(self):
        self.space = ezdxf.new().modelspace()

    def test_arcs_bulge_the_right_way(self):
        """A regression test: arcs once came out mirrored and every rounded corner was cut inwards."""
        convex = box(0, 0, 40, 20).buffer(5, 32)
        concave = convex.difference(Point(20, 25).buffer(9, 64))
        for shape in (convex, concave):
            line = dxf_ring(self.space, shape.exterior)
            _, area = polyline_measure([(p[0], p[1], p[4]) for p in line.get_points()])
            self.assertAlmostEqual(area / shape.area, 1, delta=.002)

    def test_round_hole_is_a_circle(self):
        item = dxf_ring(self.space, Point(3, 4).buffer(4.05, 64).exterior)
        self.assertEqual(item.dxftype(), 'CIRCLE')
        self.assertAlmostEqual(item.dxf.radius, 4.05, places=2)
        self.assertIsNone(as_circle(box(0, 0, 5, 5).exterior))

    def test_few_arcs_instead_of_many_segments(self):
        slot = box(-10, -.001, 10, .001).buffer(6, 64)
        self.assertGreater(len(slot.exterior.coords), 200)
        self.assertLessEqual(len(to_arcs(slot.exterior.coords)), 8)

    def test_length_of_a_circle(self):
        half = math.tan(math.pi / 4)                          # two half circles of radius 5
        length, area = polyline_measure([(-5, 0, half), (5, 0, half)])
        self.assertAlmostEqual(length, 10 * math.pi)
        self.assertAlmostEqual(area, 25 * math.pi)

    def test_plate_volume(self):
        shape = box(0, 0, 30, 20).buffer(4, 32).difference(Point(15, 10).buffer(3, 64))
        self.assertAlmostEqual(plate(shape, 0, 2).Volume() / (2 * shape.area), 1, delta=.003)


if __name__ == '__main__':
    unittest.main()
