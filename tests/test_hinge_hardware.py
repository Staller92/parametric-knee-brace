import math
import unittest

from kneebrace import hardware
from kneebrace.config import Design


class HardwareTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.design = Design()
        cls.size = hardware.Dimensions.of(cls.design)

    def test_layers_do_not_overlap(self):
        size = self.size
        self.assertLess(size.cup[1], size.ear[0])
        self.assertLess(size.ear[1], size.shelf[0])
        self.assertGreater(size.to_cover, size.cap[1])        # the rivet head stays under the cover

    def test_rivet_blank_has_the_volume_of_the_rivet(self):
        """The rod is cut longer than the pack; the excess has to fill both countersinks."""
        length = hardware.cut_lengths(self.design)['rivet']
        rod = math.pi * self.size.rod_r ** 2 * length
        self.assertAlmostEqual(rod / hardware.rivet(self.size).Volume(), 1, delta=.02)

    def test_bolt_ends_inside_the_cup(self):
        """A bolt that comes out of the cup would press into the leg."""
        body = hardware.bolt(self.design, self.size).BoundingBox()
        self.assertGreaterEqual(round(body.zmin, 3), round(self.size.cup[0], 3))

    def test_joint_can_turn(self):
        """There is some play between the link and its washers, but not much."""
        size = self.size
        thickness = size.link[1] - size.link[0]
        play = size.cap[0] - 2 * (size.washer[1] - size.washer[0]) - thickness
        self.assertGreater(play, 0)
        self.assertLess(play, .3)


if __name__ == '__main__':
    unittest.main()
